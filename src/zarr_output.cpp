/*
 * [jopmas/Claude] Zarr v2 output for Mandyoc.
 *
 * This whole file was added by jopmas with Claude (Anthropic). It does not
 * replace any of the original output routines: it is only used when
 * `zarr_output = True` is set in param.txt. Otherwise Mandyoc writes its
 * original ASCII (*.txt) or PETSc binary (*.bin) files exactly as before.
 *
 * param.txt options:
 *   zarr_output      = True/False      (default False)
 *   zarr_compression = 0..9            zlib level, 0 = no compression (default 1)
 *   zarr_library     = native/z5       (default native)
 *       native: Zarr v2 written directly by this file (only needs zlib)
 *       z5    : uses the z5 C++ library (https://github.com/constantinpape/z5);
 *               only available if Mandyoc was built with `make Z5_DIR=<prefix>`
 *
 * Layout: one Zarr group (a directory) per printed step:
 *
 *   mandyoc_<step>.zarr/
 *     .zgroup, .zattrs {"time": <years>}
 *     temperature/, pressure/, viscosity/, ...   (z, x)       or (z, y, x)
 *     velocity/, bc_velocity/                    (z, x, comp) or (z, y, x, comp)
 *     particles/coordinates                      (particle, dim)
 *     particles/itag, particles/layer            (particle,)  int32
 *     particles/strain_fac                       (particle,)
 *     lithology/ix, lithology/iz, lithology/layer (particle,) int32: same values as litho_<step>_<rank>.txt
 *                                                (export_lithology = True), all particles
 *     surface/coordinates                        (point, dim): same as surface_<step>.txt (sp_surface_tracking)
 *
 * Read with: xr.open_zarr("mandyoc_10.zarr", consolidated=False) and, for the groups,
 *            xr.open_zarr("mandyoc_10.zarr", group="particles", consolidated=False) (or "lithology", "surface")
 *
 * Parallel strategy: arrays are chunked along their first axis (z rows / particles).
 * Data are redistributed (one VecScatter) so that every MPI rank owns whole chunks;
 * then each rank compresses and writes its own chunk files independently.
 */

#include <petscdmda.h>
#include <petscdmswarm.h>
#include <zlib.h>
#include <sys/stat.h>
#include <errno.h>
#include <set>
#include <string>
#include <vector>

#if defined(MANDYOC_WITH_Z5)
#include "z5/factory.hxx"
#include "z5/filesystem/handle.hxx"
#include "z5/attributes.hxx"
#include <fstream>
#include <limits>
#endif

extern double tempo;
extern PetscBool plot_sediment;
extern int n_interfaces;
extern double dx_const, dz_const;
extern PetscInt zarr_compression;
extern PetscInt zarr_library; /* 0 = native, 1 = z5 */

#define ZARR_TARGET_CHUNK_BYTES (4 * 1024 * 1024)

static std::set<int> zarr_steps_created;

/* --------------------------------------------------------------------------------
 * small helpers (native backend)
 * -------------------------------------------------------------------------------- */

static PetscErrorCode zarr_mkdir(const std::string &path)
{
	PetscFunctionBeginUser;
	if (mkdir(path.c_str(), 0755) != 0 && errno != EEXIST)
		SETERRQ(PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Cannot create directory %s", path.c_str());
	PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode zarr_write_text(const std::string &path, const std::string &text)
{
	FILE *fp;

	PetscFunctionBeginUser;
	fp = fopen(path.c_str(), "w");
	if (!fp) SETERRQ(PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Cannot open file %s", path.c_str());
	fputs(text.c_str(), fp);
	fclose(fp);
	PetscFunctionReturn(PETSC_SUCCESS);
}

static std::string json_int_list(const std::vector<PetscInt> &v)
{
	std::string s = "[";
	for (size_t i = 0; i < v.size(); i++) s += (i ? ", " : "") + std::to_string((long long)v[i]);
	return s + "]";
}

static std::string json_str_list(const std::vector<std::string> &v)
{
	std::string s = "[";
	for (size_t i = 0; i < v.size(); i++) s += (i ? ", \"" : "\"") + v[i] + "\"";
	return s + "]";
}

static PetscErrorCode zarr_step_path(int cont, std::string &path)
{
	PetscMPIInt rank;
	char name[PETSC_MAX_PATH_LEN];

	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	PetscCall(PetscSNPrintf(name, sizeof(name), "mandyoc_%d.zarr", cont));
	path = name;
	if (!zarr_steps_created.count(cont)) {
		zarr_steps_created.insert(cont);
		if (rank == 0) {
			char attrs[256];
			PetscCall(PetscSNPrintf(attrs, sizeof(attrs), "{\n  \"time\": %.17g\n}\n", tempo));
#if defined(MANDYOC_WITH_Z5)
			if (zarr_library == 1) {
				z5::filesystem::handle::File f(path);
				if (!f.exists()) z5::createFile(f, true);
			} else
#endif
			{
				PetscCall(zarr_mkdir(path));
				PetscCall(zarr_write_text(path + "/.zgroup", "{\n  \"zarr_format\": 2\n}\n"));
			}
			PetscCall(zarr_write_text(path + "/.zattrs", attrs));
		}
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* --------------------------------------------------------------------------------
 * Generic writer: global array of `shape` (C order) stored in the MPI Vec `v`
 * (any parallel layout, global ordering = C order of `shape`).
 * dtype_int: store as "<i4" (values in v are integers) instead of "<f8".
 * -------------------------------------------------------------------------------- */
static PetscErrorCode zarr_write_array(const std::string &group, const char *name,
                                       const std::vector<PetscInt> &shape,
                                       const std::vector<std::string> &dims,
                                       Vec v, PetscBool dtype_int)
{
	PetscMPIInt rank, size;
	PetscInt ndim = (PetscInt)shape.size(), row = 1, nrows = shape[0], crows, nchunks, c0, c1, nloc;
	std::vector<PetscInt> chunks(shape);
	std::string apath = group + "/" + name;
	Vec w;
	VecScatter sc;
	const PetscScalar *a;
	const size_t esize = dtype_int ? 4 : 8;
	int level = (int)zarr_compression;

	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &size));
	for (PetscInt d = 1; d < ndim; d++) row *= shape[d];

	/* chunk rows: ~4 MB per chunk, but at least one chunk per rank when possible */
	crows = PetscMax(1, ZARR_TARGET_CHUNK_BYTES / (PetscInt)(row * esize));
	crows = PetscMin(crows, PetscMax(1, (nrows + size - 1) / size));
	crows = PetscMin(crows, PetscMax(nrows, 1));
	chunks[0] = crows;
	nchunks = (nrows + crows - 1) / crows;

	/* rank r owns chunks [c0, c1) */
	c0 = (rank * nchunks) / size;
	c1 = ((rank + 1) * nchunks) / size;
	nloc = (PetscMin(c1 * crows, nrows) - PetscMin(c0 * crows, nrows)) * row;

	/* metadata (rank 0) */
	if (rank == 0) {
#if defined(MANDYOC_WITH_Z5)
		if (zarr_library == 1) {
			z5::filesystem::handle::File f(group);
			std::vector<std::size_t> zs(shape.begin(), shape.end()), zc(chunks.begin(), chunks.end());
			nlohmann::json opts;
			std::string comp = level > 0 ? "zlib" : "raw";
			if (level > 0) { opts["level"] = level; opts["useZlib"] = true; }
			/* fill value that never occurs in the data, so that z5 never skips a chunk ... */
			const double fill = dtype_int ? -2147483648.0 : std::numeric_limits<double>::quiet_NaN();
			auto ds = z5::createDataset(f, name, dtype_int ? "int32" : "float64", zs, zc, comp, opts, fill);
			z5::filesystem::handle::Dataset dsh(f, name);
			nlohmann::json at; at["_ARRAY_DIMENSIONS"] = dims;
			z5::writeAttributes(dsh, at);
			/* ... and then fill_value = null, otherwise xarray masks valid values equal to it */
			{
				std::string zpath = apath + "/.zarray";
				std::ifstream in(zpath);
				nlohmann::json meta = nlohmann::json::parse(in);
				in.close();
				meta["fill_value"] = nullptr;
				std::ofstream(zpath) << meta.dump(2) << std::endl;
			}
		} else
#endif
		{
			std::string comp = level > 0 ? "{\"id\": \"zlib\", \"level\": " + std::to_string(level) + "}" : "null";
			std::string zarray =
				"{\n  \"zarr_format\": 2,\n  \"shape\": " + json_int_list(shape) +
				",\n  \"chunks\": " + json_int_list(chunks) +
				",\n  \"dtype\": \"" + (dtype_int ? "<i4" : "<f8") + "\"" +
				",\n  \"compressor\": " + comp +
				",\n  \"fill_value\": null,\n  \"order\": \"C\",\n  \"filters\": null,\n  \"dimension_separator\": \".\"\n}\n";
			PetscCall(zarr_mkdir(apath));
			PetscCall(zarr_write_text(apath + "/.zarray", zarray));
			PetscCall(zarr_write_text(apath + "/.zattrs", "{\n  \"_ARRAY_DIMENSIONS\": " + json_str_list(dims) + "\n}\n"));
		}
	}
	PetscCallMPI(MPI_Barrier(PETSC_COMM_WORLD));

	/* redistribute so that each rank holds whole chunks */
	PetscCall(VecCreateMPI(PETSC_COMM_WORLD, nloc, PETSC_DETERMINE, &w));
	{
		PetscInt lo, hi;
		IS is;
		PetscCall(VecGetOwnershipRange(w, &lo, &hi));
		PetscCall(ISCreateStride(PETSC_COMM_WORLD, hi - lo, lo, 1, &is));
		PetscCall(VecScatterCreate(v, is, w, is, &sc));
		PetscCall(ISDestroy(&is));
	}
	PetscCall(VecScatterBegin(sc, v, w, INSERT_VALUES, SCATTER_FORWARD));
	PetscCall(VecScatterEnd(sc, v, w, INSERT_VALUES, SCATTER_FORWARD));
	PetscCall(VecScatterDestroy(&sc));

	PetscCall(VecGetArrayRead(w, &a));
	{
		const size_t chunk_n = (size_t)crows * row;   /* elements in a (full) chunk */
		std::vector<char> raw(chunk_n * esize), packed;
		std::string suffix;
		for (PetscInt d = 1; d < ndim; d++) suffix += ".0";

#if defined(MANDYOC_WITH_Z5)
		std::unique_ptr<z5::Dataset> ds;
		if (zarr_library == 1 && c1 > c0) {
			z5::filesystem::handle::File f(group);
			ds = z5::openDataset(f, name);
		}
#endif
		for (PetscInt c = c0; c < c1; c++) {
			const PetscInt r0 = c * crows, r1 = PetscMin(r0 + crows, nrows);
			const size_t n = (size_t)(r1 - r0) * row;
			const PetscScalar *src = a + (size_t)(r0 - c0 * crows) * row;

			/* Zarr v2 edge chunks are stored full size (padded with fill_value) */
			std::fill(raw.begin(), raw.end(), 0);
			if (dtype_int) {
				int32_t *dst = (int32_t *)raw.data();
				for (size_t i = 0; i < n; i++) dst[i] = (int32_t)PetscRealPart(src[i]);
			} else {
				double *dst = (double *)raw.data();
				for (size_t i = 0; i < n; i++) dst[i] = (double)PetscRealPart(src[i]);
			}

#if defined(MANDYOC_WITH_Z5)
			if (zarr_library == 1) {
				z5::types::ShapeType cid(ndim, 0); cid[0] = (std::size_t)c;
				ds->writeChunk(cid, raw.data());
				continue;
			}
#endif
			const char *out = raw.data();
			size_t outn = raw.size();
			if (level > 0) {
				uLongf dlen = compressBound((uLong)raw.size());
				packed.resize(dlen);
				if (compress2((Bytef *)packed.data(), &dlen, (const Bytef *)raw.data(), (uLong)raw.size(), level) != Z_OK)
					SETERRQ(PETSC_COMM_SELF, PETSC_ERR_LIB, "zlib compress2 failed");
				out = packed.data();
				outn = dlen;
			}
			std::string cpath = apath + "/" + std::to_string((long long)c) + suffix;
			FILE *fp = fopen(cpath.c_str(), "wb");
			if (!fp) SETERRQ(PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Cannot open file %s", cpath.c_str());
			fwrite(out, 1, outn, fp);
			fclose(fp);
		}
	}
	PetscCall(VecRestoreArrayRead(w, &a));
	PetscCall(VecDestroy(&w));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Sub-group mandyoc_<cont>.zarr/<sub> (created by rank 0) */
static PetscErrorCode zarr_subgroup(int cont, const char *sub, std::string &group)
{
	PetscMPIInt rank;

	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	PetscCall(zarr_step_path(cont, group));
	group += std::string("/") + sub;
	if (rank == 0) {
#if defined(MANDYOC_WITH_Z5)
		if (zarr_library == 1) {
			z5::filesystem::handle::Group g(group);
			if (!g.exists()) z5::filesystem::createGroup(g, true);
		} else
#endif
		{
			PetscCall(zarr_mkdir(group));
			PetscCall(zarr_write_text(group + "/.zgroup", "{\n  \"zarr_format\": 2\n}\n"));
		}
	}
	PetscCallMPI(MPI_Barrier(PETSC_COMM_WORLD));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* --------------------------------------------------------------------------------
 * Public entry points
 * -------------------------------------------------------------------------------- */

/* Grid field (any DMDA vector) -> mandyoc_<cont>.zarr/<variable_name> */
PetscErrorCode write_all_zarr_(int cont, Vec u, const char *variable_name)
{
	DM da;
	Vec nat;
	PetscInt dim, M, N, P, dof;
	std::vector<PetscInt> shape;
	std::vector<std::string> dims;
	std::string group;

	PetscFunctionBeginUser;
#if !defined(MANDYOC_WITH_Z5)
	if (zarr_library == 1) SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_SUP, "zarr_library = z5 requires building Mandyoc with: make Z5_DIR=<z5 install prefix>");
#endif
	PetscCall(VecGetDM(u, &da));
	PetscCall(DMDAGetInfo(da, &dim, &M, &N, &P, NULL, NULL, NULL, &dof, NULL, NULL, NULL, NULL, NULL));
	if (dim == 3) { shape = {P, N, M}; dims = {"z", "y", "x"}; }
	else          { shape = {N, M};    dims = {"z", "x"}; }
	if (dof > 1)  { shape.push_back(dof); dims.push_back("component"); }

	/* natural ordering = C order of (z, [y,] x, dof) */
	PetscCall(DMDACreateNaturalVector(da, &nat));
	PetscCall(DMDAGlobalToNaturalBegin(da, u, INSERT_VALUES, nat));
	PetscCall(DMDAGlobalToNaturalEnd(da, u, INSERT_VALUES, nat));

	PetscCall(zarr_step_path(cont, group));
	PetscCall(zarr_write_array(group, variable_name, shape, dims, nat, PETSC_FALSE));
	PetscCall(VecDestroy(&nat));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Same particle selection as SwarmViewGP_2d / SwarmViewGP_3d */
static inline PetscBool particle_is_printed(PetscInt dim, PetscInt itag, PetscInt layer)
{
	if (itag > 9999) return PETSC_TRUE;
	if (dim == 2 && plot_sediment == PETSC_TRUE && layer == n_interfaces - 1) return PETSC_TRUE;
	return PETSC_FALSE;
}

/* Particles -> mandyoc_<cont>.zarr/particles/ (replaces step_<cont>_<rank>.txt) */
PetscErrorCode SwarmViewGP_zarr(DM dms, int cont, PetscInt dim)
{
	PetscReal *coor, *strain_fac;
	PetscInt *itag, *layer;
	PetscInt npoints, p, n = 0, k = 0, bs, ntot;
	PetscScalar *a_coor, *a_sf, *a_it, *a_ly;
	Vec v_coor, v_sf, v_it, v_ly;
	std::string group;

	PetscFunctionBeginUser;
	PetscCall(DMSwarmGetLocalSize(dms, &npoints));
	PetscCall(DMSwarmGetField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));
	PetscCall(DMSwarmGetField(dms, "itag", NULL, NULL, (void **)&itag));
	PetscCall(DMSwarmGetField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(DMSwarmGetField(dms, "strain_fac", NULL, NULL, (void **)&strain_fac));

	for (p = 0; p < npoints; p++) if (particle_is_printed(dim, itag[p], layer[p])) n++;

	PetscCall(VecCreateMPI(PETSC_COMM_WORLD, n * dim, PETSC_DETERMINE, &v_coor));
	PetscCall(VecCreateMPI(PETSC_COMM_WORLD, n, PETSC_DETERMINE, &v_sf));
	PetscCall(VecDuplicate(v_sf, &v_it));
	PetscCall(VecDuplicate(v_sf, &v_ly));
	PetscCall(VecGetSize(v_sf, &ntot));
	PetscCall(VecGetArray(v_coor, &a_coor));
	PetscCall(VecGetArray(v_sf, &a_sf));
	PetscCall(VecGetArray(v_it, &a_it));
	PetscCall(VecGetArray(v_ly, &a_ly));
	for (p = 0; p < npoints; p++) {
		if (!particle_is_printed(dim, itag[p], layer[p])) continue;
		for (PetscInt d = 0; d < dim; d++) a_coor[k * dim + d] = coor[p * bs + d];
		a_sf[k] = strain_fac[p];
		a_it[k] = (PetscScalar)itag[p];   /* exact for |itag| < 2^53 */
		a_ly[k] = (PetscScalar)layer[p];
		k++;
	}
	PetscCall(VecRestoreArray(v_coor, &a_coor));
	PetscCall(VecRestoreArray(v_sf, &a_sf));
	PetscCall(VecRestoreArray(v_it, &a_it));
	PetscCall(VecRestoreArray(v_ly, &a_ly));
	PetscCall(DMSwarmRestoreField(dms, "strain_fac", NULL, NULL, (void **)&strain_fac));
	PetscCall(DMSwarmRestoreField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(DMSwarmRestoreField(dms, "itag", NULL, NULL, (void **)&itag));
	PetscCall(DMSwarmRestoreField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));

	PetscCall(zarr_subgroup(cont, "particles", group));

	PetscCall(zarr_write_array(group, "coordinates", {ntot, dim}, {"particle", "dim"}, v_coor, PETSC_FALSE));
	PetscCall(zarr_write_array(group, "strain_fac", {ntot}, {"particle"}, v_sf, PETSC_FALSE));
	PetscCall(zarr_write_array(group, "itag", {ntot}, {"particle"}, v_it, PETSC_TRUE));
	PetscCall(zarr_write_array(group, "layer", {ntot}, {"particle"}, v_ly, PETSC_TRUE));

	PetscCall(VecDestroy(&v_coor));
	PetscCall(VecDestroy(&v_sf));
	PetscCall(VecDestroy(&v_it));
	PetscCall(VecDestroy(&v_ly));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Lithology of all particles -> mandyoc_<cont>.zarr/lithology/ (replaces litho_<cont>_<rank>.txt of
 * ViewLithology_2d: the same integers, (int)(x*5/dx), (int)(-z*5/dz) and layer) */
PetscErrorCode ViewLithology_zarr(DM dms, int cont)
{
	PetscReal *coor;
	PetscInt *layer;
	PetscInt npoints, p, bs, ntot;
	PetscScalar *a_ix, *a_iz, *a_ly;
	Vec v_ix, v_iz, v_ly;
	std::string group;

	PetscFunctionBeginUser;
	PetscCall(DMSwarmGetLocalSize(dms, &npoints));
	PetscCall(VecCreateMPI(PETSC_COMM_WORLD, npoints, PETSC_DETERMINE, &v_ix));
	PetscCall(VecDuplicate(v_ix, &v_iz));
	PetscCall(VecDuplicate(v_ix, &v_ly));
	PetscCall(VecGetSize(v_ix, &ntot));
	PetscCall(DMSwarmGetField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));
	PetscCall(DMSwarmGetField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(VecGetArray(v_ix, &a_ix));
	PetscCall(VecGetArray(v_iz, &a_iz));
	PetscCall(VecGetArray(v_ly, &a_ly));
	for (p = 0; p < npoints; p++) {
		a_ix[p] = (PetscScalar)(int)(coor[bs * p] * 5 / dx_const);
		a_iz[p] = (PetscScalar)(int)(-coor[bs * p + 1] * 5 / dz_const);
		a_ly[p] = (PetscScalar)layer[p];
	}
	PetscCall(VecRestoreArray(v_ix, &a_ix));
	PetscCall(VecRestoreArray(v_iz, &a_iz));
	PetscCall(VecRestoreArray(v_ly, &a_ly));
	PetscCall(DMSwarmRestoreField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(DMSwarmRestoreField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));

	PetscCall(zarr_subgroup(cont, "lithology", group));
	PetscCall(zarr_write_array(group, "ix", {ntot}, {"particle"}, v_ix, PETSC_TRUE));
	PetscCall(zarr_write_array(group, "iz", {ntot}, {"particle"}, v_iz, PETSC_TRUE));
	PetscCall(zarr_write_array(group, "layer", {ntot}, {"particle"}, v_ly, PETSC_TRUE));

	PetscCall(VecDestroy(&v_ix));
	PetscCall(VecDestroy(&v_iz));
	PetscCall(VecDestroy(&v_ly));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Surface swarm (sp_surface_tracking) -> mandyoc_<cont>.zarr/surface/coordinates
 * (replaces surface_<cont>.txt of sp_view_2d; same order of the points) */
PetscErrorCode sp_view_zarr(DM dms_s, int cont, PetscInt dim)
{
	Vec global_surface;
	PetscInt n;
	std::string group;

	PetscFunctionBeginUser;
	PetscCall(DMSwarmCreateGlobalVectorFromField(dms_s, DMSwarmPICField_coor, &global_surface));
	PetscCall(VecGetSize(global_surface, &n));
	PetscCall(zarr_subgroup(cont, "surface", group));
	PetscCall(zarr_write_array(group, "coordinates", {n / dim, dim}, {"point", "dim"}, global_surface, PETSC_FALSE));
	PetscCall(DMSwarmDestroyGlobalVectorFromField(dms_s, DMSwarmPICField_coor, &global_surface));
	PetscFunctionReturn(PETSC_SUCCESS);
}
