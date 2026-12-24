/*
 * [jopmas/Claude] Zarr output for Mandyoc, in the layout of mandyocjll (src/output.jl).
 *
 * This whole file was added by jopmas with Claude (Anthropic). It does not
 * replace any of the original output routines: it is only used when
 * `zarr_output = True` is set in param.txt. Otherwise Mandyoc writes its
 * original ASCII (*.txt) or PETSc binary (*.bin) files exactly as before.
 *
 * param.txt options:
 *   zarr_output      = True/False      (default False)
 *   zarr_compression = 0..9            zlib level, 0 = no compression (default 1)
 *
 * One Zarr v2 store per variable, appended at each printed step, with the names, dimensions, units and types of the
 * .nc files that tapIOca writes from the text outputs (meshes2netcdf.jl, particles2netcdf.jl), as mandyocjll does:
 *
 *   density.zarr, viscosity.zarr, pressure.zarr, strain.zarr, strain_rate.zarr, temperature.zarr, heat.zarr,
 *   thermal_diffusivity.zarr, X_depletion.zarr, Phi.zarr, dPhi.zarr  <variable> (time, z, x) [or (time, z, y, x)]
 *   velocity.zarr                 vx, vz (time, z, x) [and vy in 3D]
 *   lithology.zarr                lithology (time, z, x) int8 on a mesh 5 times finer (export_lithology), filled
 *                                 as meshes2netcdf.jl fills it from the litho_* files
 *   particles_trajectories.zarr   x, z, lithology, strain (time, id) of the particles printed in step_* files
 *                                 (itag > 9999); id: the itags of step 0; missing particles: -999 (lithology: -1)
 *   surface.zarr                  surface (time, x): height of the surface swarm (sp_surface_tracking)
 *
 * Each store has the coordinates time (Myr), step, x and z (m, z from -lz to 0), one chunk per output, and the
 * consolidated metadata (.zmetadata). Files are written to a temporary name and renamed, so the stores can be read
 * while the run goes on. Read with xr.open_zarr("temperature.zarr").
 *
 * Each variable is gathered on one rank (rotating among the ranks), which compresses and writes it.
 * The outputs of step -1 (initial fields) and bc_velocity are not written, as in the .nc files.
 */

#include <petscdmda.h>
#include <petscdmswarm.h>
#include <zlib.h>
#include <sys/stat.h>
#include <errno.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <algorithm>
#include <map>
#include <string>
#include <vector>
#include "mesh.h"

extern double tempo;
extern double dx_const, dz_const;
extern double Lx, Ly, depth;
extern long Nx, Nz;
extern PetscInt zarr_compression;
extern PetscInt geometry_annulus;
extern PetscReal outer_radius;
extern PetscReal h0_scaled;
extern PetscReal visc0_scaled;
extern PetscReal rho0_scaled;
extern PetscReal kappa0_scaled;
extern PetscReal veloc0_scaled;
extern PetscReal pressure0_scaled;
extern PetscReal strain_rate0_scaled;

/* nondimensionalization = True: factor from the units of the solution to those of the attributes (SI) of the .zarr and
 * .nc outputs, 1 in SI units. The ASCII outputs keep the nondimensional values. */
double output_si_scale(const std::string &name)
{
	if (name == "density") return rho0_scaled;
	if (name == "viscosity") return visc0_scaled;
	if (name == "pressure") return pressure0_scaled;
	if (name == "strain_rate") return strain_rate0_scaled;
	if (name == "velocity") return veloc0_scaled;
	if (name == "thermal_diffusivity") return kappa0_scaled;
	return 1.0;
}
extern PetscInt zarr_output, netcdf_output;
/* [jopmas/Claude] src/netcdf_output.cpp: the same gathered data written to .nc when netcdf_output = True */
PetscMPIInt netcdf_root(const char *name);
PetscErrorCode nc_write_lithology(int cont, const int8_t *mesh, PetscInt nx, PetscInt nz);
PetscErrorCode nc_write_surface(int cont, const double *height, PetscInt n);
PetscErrorCode nc_write_particles(int cont, const int32_t *ids, const double *x, const double *z, const double *lith,
                                  const double *strain, PetscInt ne);

#define ZARR_TIME_CHUNK 1024

/* ------------------------------------------------------------------------------------------------
 * outputs (time, step) shared by all the stores
 * ------------------------------------------------------------------------------------------------ */
static std::vector<double> out_times; /* Myr */
static std::vector<int> out_steps;
static int store_counter = 0;         /* rotates the rank that writes each store */

/* index of the output `cont` (registered the first time it is seen) */
static PetscInt zarr_output_index(int cont)
{
	for (size_t i = 0; i < out_steps.size(); i++) if (out_steps[i] == cont) return (PetscInt)i;
	out_steps.push_back(cont);
	out_times.push_back(tempo / 1.0e6);
	return (PetscInt)out_steps.size() - 1;
}

static PetscMPIInt zarr_next_root(void)
{
	PetscMPIInt size;
	MPI_Comm_size(PETSC_COMM_WORLD, &size);
	return (PetscMPIInt)(store_counter++ % size);
}

/* ------------------------------------------------------------------------------------------------
 * minimal Zarr v2 writer (used by the rank that writes the store)
 * ------------------------------------------------------------------------------------------------ */
struct ZArray {
	std::string name;
	std::string dtype;                /* "<f4", "<f8", "|i1", "<i4" */
	std::vector<std::string> dims;    /* C order, time first */
	std::vector<PetscInt> shape;
	std::vector<PetscInt> chunks;
	std::string attrs;                /* JSON members, without braces */
};

static std::string json_str(const std::string &s) { return "\"" + s + "\""; }

static std::string json_ints(const std::vector<PetscInt> &v)
{
	std::string s = "[";
	for (size_t i = 0; i < v.size(); i++) s += (i ? ", " : "") + std::to_string((long long)v[i]);
	return s + "]";
}

static std::string json_strs(const std::vector<std::string> &v)
{
	std::string s = "[";
	for (size_t i = 0; i < v.size(); i++) s += (i ? ", " : "") + json_str(v[i]);
	return s + "]";
}

/* attributes of the geometry in the .zattrs of every store, as mandyocjll: in the annulus x is the arc length at the
 * outer radius and z = r - outer_radius (empty in a box) */
static std::string zarr_geometry_attrs(void)
{
	char b[512];
	if (!geometry_annulus) return "";
	snprintf(b, sizeof b, "\"geometry\": \"annulus\", \"outer_radius\": %.17g, \"inner_radius\": %.17g, \"lx\": %.17g, "
	         "\"angular_span_degrees\": %.17g, \"velocity_components\": \"vx: tangential (increasing x, clockwise), vz: radial (outward)\"",
	         (double)outer_radius * h0_scaled, ((double)outer_radius - depth) * h0_scaled, Lx * h0_scaled, Lx / (double)outer_radius * 180.0 / PETSC_PI);
	return b;
}

/* group attributes: those given, then those of the geometry */
static std::string zarr_group_attrs(const std::string &attrs)
{
	std::string g = zarr_geometry_attrs();
	if (g.empty()) return attrs;
	return attrs.empty() ? g : attrs + ", " + g;
}

static PetscErrorCode zarr_mkdir(const std::string &path)
{
	PetscFunctionBeginUser;
	if (mkdir(path.c_str(), 0755) != 0 && errno != EEXIST)
		SETERRQ(PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Cannot create directory %s", path.c_str());
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* a reader never sees a partially written file during the simulation */
static PetscErrorCode zarr_write_atomic(const std::string &path, const void *data, size_t n)
{
	std::string tmp = path + ".tmp";
	FILE *fp;

	PetscFunctionBeginUser;
	fp = fopen(tmp.c_str(), "wb");
	if (!fp) SETERRQ(PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Cannot open file %s", tmp.c_str());
	if (n && fwrite(data, 1, n, fp) != n) {
		fclose(fp);
		SETERRQ(PETSC_COMM_SELF, PETSC_ERR_FILE_WRITE, "Cannot write %s", tmp.c_str());
	}
	fclose(fp);
	if (rename(tmp.c_str(), path.c_str()) != 0) SETERRQ(PETSC_COMM_SELF, PETSC_ERR_FILE_WRITE, "Cannot rename %s", tmp.c_str());
	PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode zarr_write_text(const std::string &path, const std::string &text)
{
	PetscFunctionBeginUser;
	PetscCall(zarr_write_atomic(path, text.data(), text.size()));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* chunk `index` (e.g. "12.0.0") of array `a`: raw little-endian bytes of the full chunk */
static PetscErrorCode zarr_write_chunk(const std::string &store, const ZArray &a, const std::string &index,
                                       const void *raw, size_t nbytes)
{
	int level = (int)zarr_compression;

	PetscFunctionBeginUser;
	PetscCall(zarr_mkdir(store + "/" + a.name));
	if (level > 0) {
		uLongf n = compressBound((uLong)nbytes);
		std::vector<char> packed(n);
		if (compress2((Bytef *)packed.data(), &n, (const Bytef *)raw, (uLong)nbytes, level) != Z_OK)
			SETERRQ(PETSC_COMM_SELF, PETSC_ERR_LIB, "zlib compress2 failed");
		PetscCall(zarr_write_atomic(store + "/" + a.name + "/" + index, packed.data(), n));
	} else {
		PetscCall(zarr_write_atomic(store + "/" + a.name + "/" + index, raw, nbytes));
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* .zgroup, .zattrs, <array>/.zarray, <array>/.zattrs and the consolidated .zmetadata */
static PetscErrorCode zarr_write_metadata(const std::string &store, const std::vector<ZArray> &arrays,
                                          const std::string &group_attrs)
{
	int level = (int)zarr_compression;
	std::string comp = level > 0 ? "{\"id\": \"zlib\", \"level\": " + std::to_string(level) + "}" : "null";
	std::map<std::string, std::string> meta;

	PetscFunctionBeginUser;
	meta[".zgroup"] = "{\"zarr_format\": 2}";
	meta[".zattrs"] = "{" + zarr_group_attrs(group_attrs) + "}";
	for (const ZArray &a : arrays) {
		/* fill_value null: xarray masks the values equal to a fill_value of zarr v2 */
		meta[a.name + "/.zarray"] = "{\"chunks\": " + json_ints(a.chunks) + ", \"compressor\": " + comp +
			", \"dtype\": " + json_str(a.dtype) + ", \"fill_value\": null, \"filters\": null, \"order\": \"C\", \"shape\": " +
			json_ints(a.shape) + ", \"zarr_format\": 2}";
		meta[a.name + "/.zattrs"] = "{\"_ARRAY_DIMENSIONS\": " + json_strs(a.dims) + (a.attrs.empty() ? "" : ", " + a.attrs) + "}";
		PetscCall(zarr_mkdir(store + "/" + a.name));
	}
	std::string consolidated = "{\"metadata\": {";
	bool first = true;
	for (auto &kv : meta) {
		PetscCall(zarr_write_text(store + "/" + kv.first, kv.second));
		consolidated += (first ? "" : ", ") + json_str(kv.first) + ": " + kv.second;
		first = false;
	}
	consolidated += "}, \"zarr_consolidated_format\": 1}";
	PetscCall(zarr_write_text(store + "/.zmetadata", consolidated));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* time and step (chunks of ZARR_TIME_CHUNK; only the last chunk changes at each output) */
static PetscErrorCode zarr_write_times(const std::string &store, std::vector<ZArray> &arrays)
{
	PetscInt nt = (PetscInt)out_steps.size(), c = (nt - 1) / ZARR_TIME_CHUNK;
	ZArray t = {"time", "<f4", {"time"}, {nt}, {ZARR_TIME_CHUNK}, "\"axis\": \"T\", \"long_name\": \"time\", \"units\": \"Myr\""};
	ZArray s = {"step", "<i4", {"time"}, {nt}, {ZARR_TIME_CHUNK}, "\"long_name\": \"step\", \"units\": \"\""};
	std::vector<float> tv(ZARR_TIME_CHUNK, 0.0f);
	std::vector<int32_t> sv(ZARR_TIME_CHUNK, 0);

	PetscFunctionBeginUser;
	for (PetscInt i = c * ZARR_TIME_CHUNK; i < nt; i++) {
		tv[i - c * ZARR_TIME_CHUNK] = (float)out_times[i];
		sv[i - c * ZARR_TIME_CHUNK] = (int32_t)out_steps[i];
	}
	PetscCall(zarr_write_chunk(store, t, std::to_string((long long)c), tv.data(), tv.size() * sizeof(float)));
	PetscCall(zarr_write_chunk(store, s, std::to_string((long long)c), sv.data(), sv.size() * sizeof(int32_t)));
	arrays.push_back(t);
	arrays.push_back(s);
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* axis coordinate (x, y or z): linspace(a, b, n), written with the first output */
static PetscErrorCode zarr_axis(const std::string &store, const char *name, PetscInt n, double a, double b, PetscInt it,
                                std::vector<ZArray> &arrays)
{
	std::string up(1, (char)toupper(name[0]));
	ZArray ax = {name, "<f4", {name}, {n}, {n}, "\"axis\": " + json_str(up) + ", \"long_name\": " + json_str(name) + ", \"units\": \"m\""};

	PetscFunctionBeginUser;
	if (it == 0) {
		std::vector<float> v(n);
		for (PetscInt i = 0; i < n; i++) v[i] = (float)((n > 1 ? a + (b - a) * (double)i / (double)(n - 1) : a) * h0_scaled);
		/* refined mesh: its nodes, or those of the lithology (5 per element) */
		if (name[0] == 'x' && x_nodes) for (PetscInt i = 0; i < n; i++) v[i] = (float)((n == Nx ? x_nodes[i] : mesh_fine_x(i)) * h0_scaled);
		if (name[0] == 'z' && z_nodes) for (PetscInt i = 0; i < n; i++) v[i] = (float)((n == Nz ? z_nodes[i] : mesh_fine_z(i)) * h0_scaled);
		PetscCall(zarr_write_chunk(store, ax, "0", v.data(), v.size() * sizeof(float)));
	}
	arrays.push_back(ax);
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* raw bytes of `n` values converted to dtype */
static void zarr_convert(const double *src, size_t n, const std::string &dtype, std::vector<char> &raw)
{
	if (dtype == "<f4") {
		raw.resize(n * 4);
		float *d = (float *)raw.data();
		for (size_t i = 0; i < n; i++) d[i] = (float)src[i];
	} else if (dtype == "<i4") {
		raw.resize(n * 4);
		int32_t *d = (int32_t *)raw.data();
		for (size_t i = 0; i < n; i++) d[i] = (int32_t)src[i];
	} else if (dtype == "|i1") {
		raw.resize(n);
		int8_t *d = (int8_t *)raw.data();
		for (size_t i = 0; i < n; i++) d[i] = (int8_t)src[i];
	} else {
		raw.resize(n * 8);
		memcpy(raw.data(), src, n * 8);
	}
}

/* every entry of the MPI Vec `v` on rank `root`, in the global order of v (empty on the other ranks) */
static PetscErrorCode zarr_gather(Vec v, PetscMPIInt root, std::vector<double> &out)
{
	PetscMPIInt rank;
	PetscInt N, lo, hi;
	Vec w;
	VecScatter sc;
	IS is;
	const PetscScalar *a;

	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	PetscCall(VecGetSize(v, &N));
	PetscCall(VecCreateMPI(PETSC_COMM_WORLD, rank == root ? N : 0, N, &w));
	PetscCall(VecGetOwnershipRange(w, &lo, &hi));
	PetscCall(ISCreateStride(PETSC_COMM_WORLD, hi - lo, lo, 1, &is));
	PetscCall(VecScatterCreate(v, is, w, is, &sc));
	PetscCall(VecScatterBegin(sc, v, w, INSERT_VALUES, SCATTER_FORWARD));
	PetscCall(VecScatterEnd(sc, v, w, INSERT_VALUES, SCATTER_FORWARD));
	PetscCall(VecScatterDestroy(&sc));
	PetscCall(ISDestroy(&is));
	out.clear();
	if (rank == root) {
		PetscCall(VecGetArrayRead(w, &a));
		out.resize(N);
		for (PetscInt i = 0; i < N; i++) out[i] = PetscRealPart(a[i]);
		PetscCall(VecRestoreArrayRead(w, &a));
	}
	PetscCall(VecDestroy(&w));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* name -> (dtype, units), as DTYPES and UNITS of meshes2netcdf.jl */
static void zarr_variable_info(const std::string &name, std::string &dtype, std::string &units)
{
	static const std::map<std::string, std::pair<std::string, std::string>> info = {
		{"density", {"<f4", "kg/m3"}}, {"viscosity", {"<f8", "Pa.s"}}, {"pressure", {"<f4", "Pa"}},
		{"strain", {"<f8", "dimensionless"}}, {"strain_rate", {"<f8", "1/s"}}, {"temperature", {"<f4", "deg C"}},
		{"velocity", {"<f8", "m/s"}}, {"heat", {"<f8", "W/kg"}}, {"thermal_diffusivity", {"<f8", "m2/s"}},
		{"Phi", {"<f8", "dimensionless"}}, {"dPhi", {"<f8", "1/s"}}, {"X_depletion", {"<f8", "dimensionless"}}};
	auto it = info.find(name);
	if (it != info.end()) { dtype = it->second.first; units = it->second.second; }
	else { dtype = "<f8"; units = "-"; }
}

/* the stores are appended to at each output (zarr_check_output_folder checks that they are new) */
static PetscErrorCode zarr_begin_store(const std::string &store)
{
	PetscFunctionBeginUser;
	PetscCall(zarr_mkdir(store));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* ------------------------------------------------------------------------------------------------
 * Public entry points
 * ------------------------------------------------------------------------------------------------ */

/* Called once after reading param.txt (all ranks): stops if the folder has the .zarr outputs of a previous run */
PetscErrorCode zarr_check_output_folder(void)
{
	const char *stores[] = {"density", "viscosity", "pressure", "strain", "strain_rate", "temperature", "velocity", "heat",
	                        "thermal_diffusivity", "X_depletion", "Phi", "dPhi", "lithology", "particles_trajectories", "surface"};
	struct stat st;

	PetscFunctionBeginUser;
	for (const char *s : stores) {
		std::string store = std::string(s) + ".zarr";
		if (stat(store.c_str(), &st) == 0)
			SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_FILE_UNEXPECTED, "There is already %s from a previous run: move or delete the .zarr outputs before running again", store.c_str());
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Grid field (any DMDA vector) -> <variable_name>.zarr (velocity.zarr: vx, vz [, vy]) */
PetscErrorCode write_all_zarr_(int cont, Vec u, const char *variable_name)
{
	DM da;
	Vec nat;
	PetscInt dim, M, N, P, dof, it;
	PetscMPIInt rank, root;
	std::vector<double> data;
	std::string name(variable_name), store = name + ".zarr", dtype, units;

	PetscFunctionBeginUser;
	if (cont < 0 || name == "bc_velocity") PetscFunctionReturn(PETSC_SUCCESS); /* not in the .nc files either */
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	it = zarr_output_index(cont);
	root = zarr_next_root();

	PetscCall(VecGetDM(u, &da));
	PetscCall(DMDAGetInfo(da, &dim, &M, &N, &P, NULL, NULL, NULL, &dof, NULL, NULL, NULL, NULL, NULL));
	/* natural ordering = C order of (z, [y,] x, dof) */
	PetscCall(DMDACreateNaturalVector(da, &nat));
	PetscCall(DMDAGlobalToNaturalBegin(da, u, INSERT_VALUES, nat));
	PetscCall(DMDAGlobalToNaturalEnd(da, u, INSERT_VALUES, nat));
	PetscCall(zarr_gather(nat, root, data));
	PetscCall(VecDestroy(&nat));

	if (rank == root) {
		std::vector<ZArray> arrays;
		std::vector<std::string> dims = dim == 3 ? std::vector<std::string>{"time", "z", "y", "x"} : std::vector<std::string>{"time", "z", "x"};
		std::vector<PetscInt> shape = dim == 3 ? std::vector<PetscInt>{it + 1, P, N, M} : std::vector<PetscInt>{it + 1, N, M};
		std::vector<PetscInt> chunks(shape);
		std::string index = std::to_string((long long)it) + (dim == 3 ? ".0.0.0" : ".0.0");
		size_t npoints = (size_t)M * N * (dim == 3 ? P : 1);
		std::vector<std::string> names;
		std::vector<double> component(npoints);
		std::vector<char> raw;

		chunks[0] = 1;
		if (dof == 1) names = {name};
		else if (dof == 2) names = {"vx", "vz"};
		else names = {"vx", "vy", "vz"};
		zarr_variable_info(name, dtype, units);
		PetscCall(zarr_begin_store(store));
		double si = output_si_scale(name);
		for (double &x : data) x = PetscAbsReal(x) < 1e-50 ? 0 : x * si;
		for (PetscInt c = 0; c < dof; c++) {
			for (size_t i = 0; i < npoints; i++) component[i] = data[i * dof + c];
			ZArray a = {names[c], dtype, dims, shape, chunks, "\"long_name\": " + json_str(names[c]) + ", \"units\": " + json_str(units)};
			zarr_convert(component.data(), npoints, dtype, raw);
			PetscCall(zarr_write_chunk(store, a, index, raw.data(), raw.size()));
			arrays.push_back(a);
		}
		PetscCall(zarr_write_times(store, arrays));
		PetscCall(zarr_axis(store, "x", M, 0.0, Lx, it, arrays));
		if (dim == 3) PetscCall(zarr_axis(store, "y", N, 0.0, Ly, it, arrays));
		PetscCall(zarr_axis(store, "z", dim == 3 ? P : N, -depth, 0.0, it, arrays));
		PetscCall(zarr_write_metadata(store, arrays, ""));
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* replace_negatives_with_neighbors! of meshes2netcdf.jl: the cells without particles (column-major order) take the
 * first non-negative of (i-1, j), (i+1, j), (i, j-1), (i, j+1), seen as they are updated; i: row (depth from the
 * top), j: column (x) */
static void zarr_fill_lithology(std::vector<int8_t> &mesh, PetscInt rows, PetscInt cols)
{
	const PetscInt di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};
	std::vector<std::pair<PetscInt, PetscInt>> negatives;

	for (PetscInt j = 0; j < cols; j++)
		for (PetscInt i = 0; i < rows; i++)
			if (mesh[(size_t)i * cols + j] < 0) negatives.push_back({i, j});
	for (auto &ij : negatives) {
		for (int k = 0; k < 4; k++) {
			PetscInt ni = ij.first + di[k], nj = ij.second + dj[k];
			if (ni >= 0 && ni < rows && nj >= 0 && nj < cols && mesh[(size_t)ni * cols + nj] >= 0) {
				mesh[(size_t)ij.first * cols + ij.second] = mesh[(size_t)ni * cols + nj];
				break;
			}
		}
	}
}

/* Lithology of the particles on a mesh 5 times finer -> lithology.zarr (2D), as meshes2netcdf.jl builds lithology.nc
 * from the litho_* files ((int)(x*5/dx), (int)(-z*5/dz)); a cell with particles of several layers takes the largest
 * layer (in the .txt files, the last particle written) */
PetscErrorCode ViewLithology_zarr(DM dms, int cont)
{
	PetscReal *coor;
	PetscInt *layer;
	PetscInt npoints, p, bs, it;
	PetscInt Nxl = (PetscInt)(Nx - 1) * 5 + 1, Nzl = (PetscInt)(Nz - 1) * 5 + 1;
	PetscMPIInt rank, root;
	std::vector<int8_t> local((size_t)Nxl * Nzl, -1), mesh;

	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	it = zarr_output_index(cont);
	root = zarr_output == 1 ? zarr_next_root() : netcdf_root("lithology");
	PetscCall(DMSwarmGetLocalSize(dms, &npoints));
	PetscCall(DMSwarmGetField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));
	PetscCall(DMSwarmGetField(dms, "layer", NULL, NULL, (void **)&layer));
	for (p = 0; p < npoints; p++) {
		PetscInt i = mesh_fine_i(coor[bs * p]), k = mesh_fine_k_from_top(coor[bs * p + 1]);
		if (i >= 0 && i < Nxl && k >= 0 && k < Nzl) {
			int8_t &cell = local[(size_t)k * Nxl + i];
			cell = (int8_t)std::max<PetscInt>(cell, layer[p]);
		}
	}
	PetscCall(DMSwarmRestoreField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(DMSwarmRestoreField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));
	if (rank == root) mesh.resize(local.size());
	PetscCallMPI(MPI_Reduce(local.data(), rank == root ? mesh.data() : NULL, (int)local.size(), MPI_SIGNED_CHAR, MPI_MAX, root, PETSC_COMM_WORLD));

	if (rank == root) {
		std::string store = "lithology.zarr";
		std::vector<ZArray> arrays;
		std::vector<int8_t> flipped(mesh.size());

		zarr_fill_lithology(mesh, Nzl, Nxl);
		for (PetscInt k = 0; k < Nzl; k++) /* rows from the base (z = -lz) to the top */
			memcpy(&flipped[(size_t)k * Nxl], &mesh[(size_t)(Nzl - 1 - k) * Nxl], Nxl);
		if (netcdf_output == 1) PetscCall(nc_write_lithology(cont, flipped.data(), Nxl, Nzl));
		if (zarr_output == 1) {
		PetscCall(zarr_begin_store(store));
		ZArray a = {"lithology", "|i1", {"time", "z", "x"}, {it + 1, Nzl, Nxl}, {1, Nzl, Nxl}, "\"long_name\": \"lithology\", \"units\": \"ID\""};
		PetscCall(zarr_write_chunk(store, a, std::to_string((long long)it) + ".0.0", flipped.data(), flipped.size()));
		arrays.push_back(a);
		PetscCall(zarr_write_times(store, arrays));
		PetscCall(zarr_axis(store, "x", Nxl, 0.0, Lx, it, arrays));
		PetscCall(zarr_axis(store, "z", Nzl, -depth, 0.0, it, arrays));
		PetscCall(zarr_write_metadata(store, arrays, ""));
		}
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Particles of the step_* files (itag > 9999) -> particles_trajectories.zarr (time, id), as particles2netcdf.jl with
 * the reference step 0: id are the itags printed in step 0 */
static std::vector<PetscInt> trajectory_ids;

PetscErrorCode SwarmViewGP_zarr(DM dms, int cont, PetscInt dim)
{
	PetscReal *coor, *strain_fac;
	PetscInt *itag, *layer;
	PetscInt npoints, p, bs, it;
	PetscMPIInt rank, size, root;
	std::vector<double> local, all;

	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &size));
	it = zarr_output_index(cont);
	root = zarr_output == 1 ? zarr_next_root() : netcdf_root("particles_trajectories");
	PetscCall(DMSwarmGetLocalSize(dms, &npoints));
	PetscCall(DMSwarmGetField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));
	PetscCall(DMSwarmGetField(dms, "itag", NULL, NULL, (void **)&itag));
	PetscCall(DMSwarmGetField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(DMSwarmGetField(dms, "strain_fac", NULL, NULL, (void **)&strain_fac));
	for (p = 0; p < npoints; p++) {
		if (itag[p] <= 9999) continue;
		local.push_back((double)itag[p]);
		local.push_back(coor[bs * p]);
		local.push_back(coor[bs * p + dim - 1]); /* z: the last coordinate */
		local.push_back((double)layer[p]);
		local.push_back(strain_fac[p]);
	}
	PetscCall(DMSwarmRestoreField(dms, "strain_fac", NULL, NULL, (void **)&strain_fac));
	PetscCall(DMSwarmRestoreField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(DMSwarmRestoreField(dms, "itag", NULL, NULL, (void **)&itag));
	PetscCall(DMSwarmRestoreField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));

	int n = (int)local.size();
	std::vector<int> counts(size), displs(size);
	if (it == 0 && trajectory_ids.empty()) { /* the reference ids, known by every rank (the writing rank rotates) */
		std::vector<int> tags, tcounts(size), tdispls(size);
		for (size_t q = 0; q < local.size(); q += 5) tags.push_back((int)local[q]);
		int nt = (int)tags.size(), total = 0;
		PetscCallMPI(MPI_Allgather(&nt, 1, MPI_INT, tcounts.data(), 1, MPI_INT, PETSC_COMM_WORLD));
		for (int r = 0; r < size; r++) { tdispls[r] = total; total += tcounts[r]; }
		std::vector<int> alltags(total);
		PetscCallMPI(MPI_Allgatherv(tags.data(), nt, MPI_INT, alltags.data(), tcounts.data(), tdispls.data(), MPI_INT, PETSC_COMM_WORLD));
		trajectory_ids.assign(alltags.begin(), alltags.end());
		std::sort(trajectory_ids.begin(), trajectory_ids.end());
		trajectory_ids.erase(std::unique(trajectory_ids.begin(), trajectory_ids.end()), trajectory_ids.end());
	}
	PetscCallMPI(MPI_Gather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, root, PETSC_COMM_WORLD));
	if (rank == root) {
		int total = 0;
		for (int r = 0; r < size; r++) { displs[r] = total; total += counts[r]; }
		all.resize(total);
	}
	PetscCallMPI(MPI_Gatherv(local.data(), n, MPI_DOUBLE, all.data(), counts.data(), displs.data(), MPI_DOUBLE, root, PETSC_COMM_WORLD));

	if (rank == root) {
		size_t np = all.size() / 5;
		std::string store = "particles_trajectories.zarr", index = std::to_string((long long)it) + ".0";
		std::vector<ZArray> arrays;
		std::vector<char> raw;

		PetscInt ne = (PetscInt)trajectory_ids.size();
		std::vector<double> x(ne, -999.0), z(ne, -999.0), l(ne, -1.0), s(ne, -999.0);
		for (size_t q = 0; q < np; q++) { /* later particles overwrite, as in particles2netcdf.jl */
			auto pos = std::lower_bound(trajectory_ids.begin(), trajectory_ids.end(), (PetscInt)all[5 * q]);
			if (pos == trajectory_ids.end() || *pos != (PetscInt)all[5 * q]) continue;
			size_t i = pos - trajectory_ids.begin();
			x[i] = all[5 * q + 1] * h0_scaled; z[i] = all[5 * q + 2] * h0_scaled; l[i] = all[5 * q + 3]; s[i] = all[5 * q + 4];
		}
		if (netcdf_output == 1) {
			std::vector<int32_t> ids32(trajectory_ids.begin(), trajectory_ids.end());
			PetscCall(nc_write_particles(cont, ids32.data(), x.data(), z.data(), l.data(), s.data(), ne));
		}
		if (zarr_output == 1) {
		PetscCall(zarr_begin_store(store));
		PetscInt cne = PetscMax(ne, 1);
		ZArray vars[4] = {
			{"x", "<f4", {"time", "id"}, {it + 1, ne}, {1, cne}, "\"axis\": \"X\", \"long_name\": \"x\", \"standard_name\": \"projection_x_coordinate\", \"units\": \"m\""},
			{"z", "<f4", {"time", "id"}, {it + 1, ne}, {1, cne}, "\"axis\": \"Z\", \"long_name\": \"z\", \"standard_name\": \"depth\", \"units\": \"m\""},
			{"lithology", "|i1", {"time", "id"}, {it + 1, ne}, {1, cne}, "\"coordinates\": \"time z x\", \"long_name\": \"lithology\""},
			{"strain", "<f4", {"time", "id"}, {it + 1, ne}, {1, cne}, "\"long_name\": \"strain\", \"units\": \"dimensionless\""}};
		const std::vector<double> *values[4] = {&x, &z, &l, &s};
		for (int k = 0; k < 4; k++) {
			zarr_convert(values[k]->data(), ne, vars[k].dtype, raw);
			PetscCall(zarr_write_chunk(store, vars[k], index, raw.data(), raw.size()));
			arrays.push_back(vars[k]);
		}
		ZArray aid = {"id", "<i4", {"id"}, {ne}, {cne}, "\"cf_role\": \"trajectory_id\", \"long_name\": \"particle_id\""};
		if (it == 0) {
			std::vector<double> ids(trajectory_ids.begin(), trajectory_ids.end());
			zarr_convert(ids.data(), ne, "<i4", raw);
			PetscCall(zarr_write_chunk(store, aid, "0", raw.data(), raw.size()));
		}
		arrays.push_back(aid);
		PetscCall(zarr_write_times(store, arrays));
		PetscCall(zarr_write_metadata(store, arrays, "\"Conventions\": \"CF-1.8\", \"description\": \"particle trajectories\", "
		                                             "\"featureType\": \"trajectory\", \"reference_timestep\": \"0\""));
		}
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Surface swarm (sp_surface_tracking) -> surface.zarr: the height of the points (time, x), x from 0 to Lx, as
 * surface.nc of meshes2netcdf.jl (same order of the points as surface_<step>.txt) */
PetscErrorCode sp_view_zarr(DM dms_s, int cont, PetscInt dim)
{
	Vec global_surface;
	PetscInt it;
	PetscMPIInt rank, root;
	std::vector<double> coords;

	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	it = zarr_output_index(cont);
	root = zarr_output == 1 ? zarr_next_root() : netcdf_root("surface");
	PetscCall(DMSwarmCreateGlobalVectorFromField(dms_s, DMSwarmPICField_coor, &global_surface));
	PetscCall(zarr_gather(global_surface, root, coords));
	PetscCall(DMSwarmDestroyGlobalVectorFromField(dms_s, DMSwarmPICField_coor, &global_surface));
	if (rank == root) {
		PetscInt n = (PetscInt)coords.size() / dim;
		std::string store = "surface.zarr";
		std::vector<ZArray> arrays;
		std::vector<double> height(n);
		std::vector<char> raw;

		for (PetscInt i = 0; i < n; i++) height[i] = coords[(size_t)i * dim + dim - 1] * h0_scaled;
		if (netcdf_output == 1) PetscCall(nc_write_surface(cont, height.data(), n));
		if (zarr_output == 1) {
		PetscCall(zarr_begin_store(store));
		ZArray a = {"surface", "<f4", {"time", "x"}, {it + 1, n}, {1, n}, "\"long_name\": \"surface\", \"units\": \"m\""};
		zarr_convert(height.data(), n, "<f4", raw);
		PetscCall(zarr_write_chunk(store, a, std::to_string((long long)it) + ".0", raw.data(), raw.size()));
		arrays.push_back(a);
		PetscCall(zarr_write_times(store, arrays));
		PetscCall(zarr_axis(store, "x", n, 0.0, Lx, it, arrays));
		PetscCall(zarr_write_metadata(store, arrays, ""));
		}
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}
