/*
 * [jopmas/Claude] NetCDF-4 output of the grid fields of Mandyoc, written with the HDF5 C API.
 *
 * This whole file was added by jopmas with Claude (Anthropic). It does not replace any of the original
 * output routines: it is only used when `netcdf_output = True` is set in param.txt.
 *
 * Layout: one NetCDF-4 file per variable, appended at each printed step, as the .nc files of tapIOca
 * and the .zarr stores of src/zarr_output.cpp:
 *
 *   density.nc, viscosity.nc, pressure.nc, strain.nc, strain_rate.nc, temperature.nc, heat.nc, ...
 *     time (time) f8 Myr, unlimited; step (time) i4; x (x) f4 m; z (z) f4 m [y (y) f4 m]
 *     <variable> (time, z, x) [or (time, z, y, x)], one chunk per output
 *   velocity.nc: vx, vz [, vy]
 *
 * Compression: deflate level `netcdf_compression` (0..9, 0 = none) with the shuffle filter if
 * `netcdf_shuffle = True` (tapIOca writes its .nc files with deflate 7 and shuffle).
 * Each file is gathered and written by one rank (fixed per variable, the files are spread over the ranks).
 * Also lithology.nc (time, z, x), surface.nc (time, x) and particles_trajectories.nc (time, id), with the layout of the
 * .zarr stores of src/zarr_output.cpp (they gather their data there and call nc_write_* below). With
 * `netcdf_output = True` no original ASCII output is written any more.
 *
 * Read with xarray: xr.open_dataset("temperature.nc")
 */

#include <petscdmda.h>
#include <hdf5.h>
#include <hdf5_hl.h>
#include <sys/stat.h>
#include <map>
#include <set>
#include <string>
#include <vector>
#include "mesh.h"

extern double tempo;
extern double Lx, Ly, depth;
extern PetscInt geometry_annulus;
extern PetscReal outer_radius;
extern PetscReal h0_scaled;
double output_si_scale(const std::string &name); /* zarr_output.cpp */
extern PetscInt netcdf_compression;
extern PetscInt netcdf_shuffle;

static std::map<std::string, PetscMPIInt> nc_roots; /* variable -> rank that writes its file */
static std::set<std::string> nc_created;            /* files created in this run (on their root) */

#define NC_CHECK(x)                                                                                     \
	do {                                                                                                \
		if ((x) < 0) SETERRQ(PETSC_COMM_SELF, PETSC_ERR_LIB, "HDF5 call failed: %s", #x);             \
	} while (0)

/* name -> (float32?, units), as DTYPES and UNITS of meshes2netcdf.jl */
static void nc_variable_info(const std::string &name, bool &f4, std::string &units)
{
	static const std::map<std::string, std::pair<bool, std::string>> info = {
		{"density", {true, "kg/m3"}}, {"viscosity", {false, "Pa.s"}}, {"pressure", {true, "Pa"}},
		{"strain", {false, "dimensionless"}}, {"strain_rate", {false, "1/s"}}, {"temperature", {true, "deg C"}},
		{"velocity", {false, "m/s"}}, {"heat", {false, "W/kg"}}, {"thermal_diffusivity", {false, "m2/s"}},
		{"Phi", {false, "dimensionless"}}, {"dPhi", {false, "1/s"}}, {"X_depletion", {false, "dimensionless"}}};
	auto it = info.find(name);
	if (it != info.end()) { f4 = it->second.first; units = it->second.second; }
	else { f4 = false; units = "-"; }
}

static PetscErrorCode nc_gather(Vec v, PetscMPIInt root, std::vector<double> &out)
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

static PetscErrorCode nc_string_attr(hid_t obj, const char *name, const std::string &value)
{
	PetscFunctionBeginUser;
	NC_CHECK(H5LTset_attribute_string(obj, ".", name, value.c_str()));
	PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode nc_double_attr(hid_t obj, const char *name, double value)
{
	PetscFunctionBeginUser;
	NC_CHECK(H5LTset_attribute_double(obj, ".", name, &value, 1));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* attributes of the geometry in every file, as the .zarr stores and mandyocjll: in the annulus x is the arc length at
 * the outer radius and z = r - outer_radius (nothing in a box) */
static PetscErrorCode nc_geometry_attrs(hid_t file)
{
	PetscFunctionBeginUser;
	if (geometry_annulus) {
		PetscCall(nc_string_attr(file, "geometry", "annulus"));
		PetscCall(nc_double_attr(file, "outer_radius", (double)outer_radius * h0_scaled));
		PetscCall(nc_double_attr(file, "inner_radius", ((double)outer_radius - depth) * h0_scaled));
		PetscCall(nc_double_attr(file, "lx", Lx * h0_scaled));
		PetscCall(nc_double_attr(file, "angular_span_degrees", Lx / (double)outer_radius * 180.0 / PETSC_PI));
		PetscCall(nc_string_attr(file, "velocity_components", "vx: tangential (increasing x, clockwise), vz: radial (outward)"));
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* coordinate variable (dimension scale) `name` of size n (n < 0: unlimited, chunks of 1024) */
static PetscErrorCode nc_create_scale(hid_t file, const char *name, hid_t type, hsize_t n, const void *values,
                                      const char *units, const char *axis)
{
	hsize_t cur = n == (hsize_t)-1 ? 0 : n, max = n == (hsize_t)-1 ? H5S_UNLIMITED : n, chunk = 1024;
	hid_t space, dcpl = H5P_DEFAULT, ds;

	PetscFunctionBeginUser;
	space = H5Screate_simple(1, &cur, &max);
	if (n == (hsize_t)-1) {
		dcpl = H5Pcreate(H5P_DATASET_CREATE);
		NC_CHECK(H5Pset_chunk(dcpl, 1, &chunk));
	}
	ds = H5Dcreate2(file, name, type, space, H5P_DEFAULT, dcpl, H5P_DEFAULT);
	NC_CHECK(ds);
	if (values && cur) NC_CHECK(H5Dwrite(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values));
	NC_CHECK(H5DSset_scale(ds, name));
	PetscCall(nc_string_attr(ds, "long_name", name));
	if (units) PetscCall(nc_string_attr(ds, "units", units));
	if (axis) PetscCall(nc_string_attr(ds, "axis", axis));
	H5Dclose(ds);
	H5Sclose(space);
	if (dcpl != H5P_DEFAULT) H5Pclose(dcpl);
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* appends one value to the 1-D dataset `name` (time, step) */
static PetscErrorCode nc_append_1d(hid_t file, const char *name, hid_t memtype, const void *value, hsize_t it)
{
	hsize_t size = it + 1, one = 1;
	hid_t ds, fs, ms;

	PetscFunctionBeginUser;
	ds = H5Dopen2(file, name, H5P_DEFAULT);
	NC_CHECK(ds);
	NC_CHECK(H5Dset_extent(ds, &size));
	fs = H5Dget_space(ds);
	NC_CHECK(H5Sselect_hyperslab(fs, H5S_SELECT_SET, &it, NULL, &one, NULL));
	ms = H5Screate_simple(1, &one, NULL);
	NC_CHECK(H5Dwrite(ds, memtype, ms, fs, H5P_DEFAULT, value));
	H5Sclose(ms);
	H5Sclose(fs);
	H5Dclose(ds);
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Grid field (any DMDA vector) -> <variable_name>.nc (velocity.nc: vx, vz [, vy]) */
PetscErrorCode write_all_netcdf_(int cont, Vec u, const char *variable_name)
{
	DM da;
	Vec nat;
	PetscInt dim, M, N, P, dof;
	PetscMPIInt rank, size, root;
	std::vector<double> data;
	std::string name(variable_name), path = name + ".nc";

	PetscFunctionBeginUser;
	if (cont < 0 || name == "bc_velocity") PetscFunctionReturn(PETSC_SUCCESS); /* not in the .nc files of tapIOca */
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &size));
	if (!nc_roots.count(name)) nc_roots[name] = (PetscMPIInt)(nc_roots.size() % size); /* same order on all ranks */
	root = nc_roots[name];

	PetscCall(VecGetDM(u, &da));
	PetscCall(DMDAGetInfo(da, &dim, &M, &N, &P, NULL, NULL, NULL, &dof, NULL, NULL, NULL, NULL, NULL));
	PetscCall(DMDACreateNaturalVector(da, &nat)); /* natural ordering = C order of (z, [y,] x, dof) */
	PetscCall(DMDAGlobalToNaturalBegin(da, u, INSERT_VALUES, nat));
	PetscCall(DMDAGlobalToNaturalEnd(da, u, INSERT_VALUES, nat));
	PetscCall(nc_gather(nat, root, data));
	PetscCall(VecDestroy(&nat));
	if (rank != root) PetscFunctionReturn(PETSC_SUCCESS);

	{
		bool f4;
		std::string units;
		std::vector<std::string> names = dof == 1 ? std::vector<std::string>{name}
		                               : dof == 2 ? std::vector<std::string>{"vx", "vz"}
		                                          : std::vector<std::string>{"vx", "vy", "vz"};
		const char *dims3[] = {"time", "z", "y", "x"}, *dims2[] = {"time", "z", "x"};
		const char **dimnames = dim == 3 ? dims3 : dims2;
		int rank_nd = dim == 3 ? 4 : 3;
		hsize_t shape[4] = {0, (hsize_t)(dim == 3 ? P : N), (hsize_t)N, (hsize_t)M};
		size_t npoints = (size_t)M * N * (dim == 3 ? P : 1);
		hsize_t it;
		hid_t file;

		if (dim == 2) shape[2] = (hsize_t)M;
		nc_variable_info(name, f4, units);
		double si = output_si_scale(name);
		for (double &x : data) x = PetscAbsReal(x) < 1e-50 ? 0 : x * si;

		if (!nc_created.count(name)) {
			hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
			NC_CHECK(H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED));
			NC_CHECK(H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED));
			file = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, fcpl, H5P_DEFAULT);
			NC_CHECK(file);
			H5Pclose(fcpl);
			nc_created.insert(name);

			std::vector<float> xs(M), zs(dim == 3 ? P : N), ys(dim == 3 ? N : 0);
			for (PetscInt i = 0; i < M; i++) xs[i] = (float)((M > 1 ? Lx * i / (M - 1.0) : 0.0) * h0_scaled);
			for (size_t i = 0; i < zs.size(); i++) zs[i] = (float)((zs.size() > 1 ? -depth + depth * i / (zs.size() - 1.0) : -depth) * h0_scaled);
			if (x_nodes) for (PetscInt i = 0; i < M; i++) xs[i] = (float)(x_nodes[i] * h0_scaled);
			if (z_nodes) for (size_t i = 0; i < zs.size(); i++) zs[i] = (float)(z_nodes[i] * h0_scaled);
			for (size_t i = 0; i < ys.size(); i++) ys[i] = (float)((ys.size() > 1 ? Ly * i / (ys.size() - 1.0) : 0.0) * h0_scaled);
			PetscCall(nc_create_scale(file, "time", H5T_IEEE_F64LE, (hsize_t)-1, NULL, "Myr", "T"));
			PetscCall(nc_create_scale(file, "z", H5T_IEEE_F32LE, zs.size(), zs.data(), "m", "Z"));
			if (dim == 3) PetscCall(nc_create_scale(file, "y", H5T_IEEE_F32LE, ys.size(), ys.data(), "m", "Y"));
			PetscCall(nc_create_scale(file, "x", H5T_IEEE_F32LE, xs.size(), xs.data(), "m", "X"));

			hid_t tds = H5Dopen2(file, "time", H5P_DEFAULT);
			{ /* step (time) */
				hsize_t cur = 0, max = H5S_UNLIMITED, chunk = 1024;
				hid_t sp = H5Screate_simple(1, &cur, &max), dcpl = H5Pcreate(H5P_DATASET_CREATE), ds;
				NC_CHECK(H5Pset_chunk(dcpl, 1, &chunk));
				ds = H5Dcreate2(file, "step", H5T_STD_I32LE, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
				NC_CHECK(ds);
				NC_CHECK(H5DSattach_scale(ds, tds, 0));
				PetscCall(nc_string_attr(ds, "long_name", "step"));
				H5Dclose(ds); H5Pclose(dcpl); H5Sclose(sp);
			}
			for (const std::string &vn : names) {
				hsize_t maxs[4], chunks[4];
				for (int d = 0; d < rank_nd; d++) { maxs[d] = shape[d]; chunks[d] = shape[d]; }
				maxs[0] = H5S_UNLIMITED; chunks[0] = 1;
				hid_t sp = H5Screate_simple(rank_nd, shape, maxs), dcpl = H5Pcreate(H5P_DATASET_CREATE), ds;
				NC_CHECK(H5Pset_chunk(dcpl, rank_nd, chunks));
				NC_CHECK(H5Pset_fill_time(dcpl, H5D_FILL_TIME_NEVER));
				if (netcdf_compression > 0) {
					if (netcdf_shuffle) NC_CHECK(H5Pset_shuffle(dcpl));
					NC_CHECK(H5Pset_deflate(dcpl, (unsigned)netcdf_compression));
				}
				ds = H5Dcreate2(file, vn.c_str(), f4 ? H5T_IEEE_F32LE : H5T_IEEE_F64LE, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
				NC_CHECK(ds);
				for (int d = 0; d < rank_nd; d++) {
					hid_t sc = H5Dopen2(file, dimnames[d], H5P_DEFAULT);
					NC_CHECK(H5DSattach_scale(ds, sc, (unsigned)d));
					H5Dclose(sc);
				}
				PetscCall(nc_string_attr(ds, "long_name", vn));
				PetscCall(nc_string_attr(ds, "units", units));
				H5Dclose(ds); H5Pclose(dcpl); H5Sclose(sp);
			}
			H5Dclose(tds);
			PetscCall(nc_string_attr(file, "Conventions", "CF-1.8"));
			PetscCall(nc_geometry_attrs(file));
		} else {
			file = H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
			NC_CHECK(file);
		}

		{ /* index of this output = current length of time */
			hid_t ds = H5Dopen2(file, "time", H5P_DEFAULT), sp = H5Dget_space(ds);
			hsize_t n;
			H5Sget_simple_extent_dims(sp, &n, NULL);
			it = n;
			H5Sclose(sp); H5Dclose(ds);
		}
		double t = tempo / 1.0e6;
		int32_t s = (int32_t)cont;
		PetscCall(nc_append_1d(file, "time", H5T_NATIVE_DOUBLE, &t, it));
		PetscCall(nc_append_1d(file, "step", H5T_NATIVE_INT32, &s, it));

		std::vector<double> component(npoints);
		for (PetscInt c = 0; c < dof; c++) {
			for (size_t i = 0; i < npoints; i++) component[i] = data[i * dof + c];
			hsize_t start[4] = {it, 0, 0, 0}, count[4], newshape[4];
			for (int d = 0; d < rank_nd; d++) { count[d] = shape[d]; newshape[d] = shape[d]; }
			count[0] = 1; newshape[0] = it + 1;
			hid_t ds = H5Dopen2(file, names[c].c_str(), H5P_DEFAULT), fs, ms;
			NC_CHECK(ds);
			NC_CHECK(H5Dset_extent(ds, newshape));
			fs = H5Dget_space(ds);
			NC_CHECK(H5Sselect_hyperslab(fs, H5S_SELECT_SET, start, NULL, count, NULL));
			ms = H5Screate_simple(rank_nd, count, NULL);
			NC_CHECK(H5Dwrite(ds, H5T_NATIVE_DOUBLE, ms, fs, H5P_DEFAULT, component.data())); /* converted to f4/f8 */
			H5Sclose(ms); H5Sclose(fs); H5Dclose(ds);
		}
		H5Fclose(file);
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* ------------------------------------------------------------------------------------------------
 * Generic writer for lithology.nc, surface.nc and particles_trajectories.nc: one file per store, appended at each
 * output by the rank that gathered the data (the file is created if it does not exist yet)
 * ------------------------------------------------------------------------------------------------ */
typedef std::vector<std::pair<std::string, std::string>> NcAttrs;

struct NcScale {            /* coordinate variable (dimension scale) */
	std::string name;
	hid_t type;
	hsize_t n;
	const void *values;
	NcAttrs attrs;
};

struct NcVar {              /* variable (time, dims...) */
	std::string name;
	hid_t type, memtype;
	std::vector<std::string> dims;  /* without time */
	std::vector<hsize_t> shape;     /* without time */
	const void *data;
	NcAttrs attrs;
};

static PetscErrorCode nc_set_attrs(hid_t ds, const NcAttrs &attrs)
{
	PetscFunctionBeginUser;
	for (auto &kv : attrs) PetscCall(nc_string_attr(ds, kv.first.c_str(), kv.second));
	PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode nc_write_generic(const std::string &path, int cont, const std::vector<NcScale> &scales,
                                       const std::vector<NcVar> &vars, const NcAttrs &file_attrs)
{
	struct stat st;
	hid_t file;
	hsize_t it;

	PetscFunctionBeginUser;
	if (stat(path.c_str(), &st) != 0) {
		hid_t fcpl = H5Pcreate(H5P_FILE_CREATE), tds;
		NC_CHECK(H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED));
		NC_CHECK(H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED));
		file = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, fcpl, H5P_DEFAULT);
		NC_CHECK(file);
		H5Pclose(fcpl);
		PetscCall(nc_create_scale(file, "time", H5T_IEEE_F64LE, (hsize_t)-1, NULL, "Myr", "T"));
		for (const NcScale &sc : scales) {
			PetscCall(nc_create_scale(file, sc.name.c_str(), sc.type, sc.n, sc.values, NULL, NULL));
			hid_t ds = H5Dopen2(file, sc.name.c_str(), H5P_DEFAULT);
			PetscCall(nc_set_attrs(ds, sc.attrs));
			H5Dclose(ds);
		}
		tds = H5Dopen2(file, "time", H5P_DEFAULT);
		{ /* step (time) */
			hsize_t cur = 0, max = H5S_UNLIMITED, chunk = 1024;
			hid_t sp = H5Screate_simple(1, &cur, &max), dcpl = H5Pcreate(H5P_DATASET_CREATE), ds;
			NC_CHECK(H5Pset_chunk(dcpl, 1, &chunk));
			ds = H5Dcreate2(file, "step", H5T_STD_I32LE, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
			NC_CHECK(ds);
			NC_CHECK(H5DSattach_scale(ds, tds, 0));
			PetscCall(nc_string_attr(ds, "long_name", "step"));
			H5Dclose(ds); H5Pclose(dcpl); H5Sclose(sp);
		}
		for (const NcVar &v : vars) {
			int r = (int)v.shape.size() + 1;
			std::vector<hsize_t> cur(r), max(r), chunk(r);
			for (int d = 0; d < r; d++) { cur[d] = d ? v.shape[d - 1] : 0; max[d] = d ? cur[d] : H5S_UNLIMITED; chunk[d] = d ? cur[d] : 1; }
			hid_t sp = H5Screate_simple(r, cur.data(), max.data()), dcpl = H5Pcreate(H5P_DATASET_CREATE), ds;
			NC_CHECK(H5Pset_chunk(dcpl, r, chunk.data()));
			NC_CHECK(H5Pset_fill_time(dcpl, H5D_FILL_TIME_NEVER));
			if (netcdf_compression > 0) {
				if (netcdf_shuffle) NC_CHECK(H5Pset_shuffle(dcpl));
				NC_CHECK(H5Pset_deflate(dcpl, (unsigned)netcdf_compression));
			}
			ds = H5Dcreate2(file, v.name.c_str(), v.type, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
			NC_CHECK(ds);
			NC_CHECK(H5DSattach_scale(ds, tds, 0));
			for (int d = 1; d < r; d++) {
				hid_t sc = H5Dopen2(file, v.dims[d - 1].c_str(), H5P_DEFAULT);
				NC_CHECK(H5DSattach_scale(ds, sc, (unsigned)d));
				H5Dclose(sc);
			}
			PetscCall(nc_set_attrs(ds, v.attrs));
			H5Dclose(ds); H5Pclose(dcpl); H5Sclose(sp);
		}
		H5Dclose(tds);
		PetscCall(nc_set_attrs(file, file_attrs));
		PetscCall(nc_geometry_attrs(file));
	} else {
		file = H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
		NC_CHECK(file);
	}
	{
		hid_t ds = H5Dopen2(file, "time", H5P_DEFAULT), sp = H5Dget_space(ds);
		hsize_t n;
		H5Sget_simple_extent_dims(sp, &n, NULL);
		it = n;
		H5Sclose(sp); H5Dclose(ds);
	}
	double t = tempo / 1.0e6;
	int32_t stp = (int32_t)cont;
	PetscCall(nc_append_1d(file, "time", H5T_NATIVE_DOUBLE, &t, it));
	PetscCall(nc_append_1d(file, "step", H5T_NATIVE_INT32, &stp, it));
	for (const NcVar &v : vars) {
		int r = (int)v.shape.size() + 1;
		std::vector<hsize_t> start(r, 0), count(r), newshape(r);
		start[0] = it;
		for (int d = 0; d < r; d++) { count[d] = d ? v.shape[d - 1] : 1; newshape[d] = d ? v.shape[d - 1] : it + 1; }
		hid_t ds = H5Dopen2(file, v.name.c_str(), H5P_DEFAULT), fs, ms;
		NC_CHECK(ds);
		NC_CHECK(H5Dset_extent(ds, newshape.data()));
		fs = H5Dget_space(ds);
		NC_CHECK(H5Sselect_hyperslab(fs, H5S_SELECT_SET, start.data(), NULL, count.data(), NULL));
		ms = H5Screate_simple(r, count.data(), NULL);
		NC_CHECK(H5Dwrite(ds, v.memtype, ms, fs, H5P_DEFAULT, v.data));
		H5Sclose(ms); H5Sclose(fs); H5Dclose(ds);
	}
	H5Fclose(file);
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* rank that gathers and writes lithology.nc, surface.nc, particles_trajectories.nc when zarr_output is off */
PetscMPIInt netcdf_root(const char *name)
{
	PetscMPIInt size;
	MPI_Comm_size(PETSC_COMM_WORLD, &size);
	if (!nc_roots.count(name)) nc_roots[name] = (PetscMPIInt)(nc_roots.size() % size);
	return nc_roots[name];
}

/* lithology (time, z, x) i1: `mesh` has nz rows from the base (z = -depth) to the top, nx columns */
PetscErrorCode nc_write_lithology(int cont, const int8_t *mesh, PetscInt nx, PetscInt nz)
{
	std::vector<float> xs(nx), zs(nz);
	PetscFunctionBeginUser;
	for (PetscInt i = 0; i < nx; i++) xs[i] = (float)((nx > 1 ? Lx * i / (nx - 1.0) : 0.0) * h0_scaled);
	for (PetscInt i = 0; i < nz; i++) zs[i] = (float)((nz > 1 ? -depth + depth * i / (nz - 1.0) : -depth) * h0_scaled);
	if (x_nodes) for (PetscInt i = 0; i < nx; i++) xs[i] = (float)(mesh_fine_x(i) * h0_scaled);
	if (z_nodes) for (PetscInt i = 0; i < nz; i++) zs[i] = (float)(mesh_fine_z(i) * h0_scaled);
	std::vector<NcScale> scales = {{"z", H5T_IEEE_F32LE, (hsize_t)nz, zs.data(), {{"long_name", "z"}, {"units", "m"}, {"axis", "Z"}}},
	                               {"x", H5T_IEEE_F32LE, (hsize_t)nx, xs.data(), {{"long_name", "x"}, {"units", "m"}, {"axis", "X"}}}};
	std::vector<NcVar> vars = {{"lithology", H5T_STD_I8LE, H5T_NATIVE_INT8, {"z", "x"}, {(hsize_t)nz, (hsize_t)nx}, mesh,
	                            {{"long_name", "lithology"}, {"units", "ID"}}}};
	PetscCall(nc_write_generic("lithology.nc", cont, scales, vars, {{"Conventions", "CF-1.8"}}));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* surface (time, x) f4: the height of the n points of the surface swarm, x from 0 to Lx */
PetscErrorCode nc_write_surface(int cont, const double *height, PetscInt n)
{
	std::vector<float> xs(n);
	PetscFunctionBeginUser;
	for (PetscInt i = 0; i < n; i++) xs[i] = (float)((n > 1 ? Lx * i / (n - 1.0) : 0.0) * h0_scaled);
	std::vector<NcScale> scales = {{"x", H5T_IEEE_F32LE, (hsize_t)n, xs.data(), {{"long_name", "x"}, {"units", "m"}, {"axis", "X"}}}};
	std::vector<NcVar> vars = {{"surface", H5T_IEEE_F32LE, H5T_NATIVE_DOUBLE, {"x"}, {(hsize_t)n}, height,
	                            {{"long_name", "surface"}, {"units", "m"}}}};
	PetscCall(nc_write_generic("surface.nc", cont, scales, vars, {{"Conventions", "CF-1.8"}}));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* particles_trajectories (time, id): x, z (f4), lithology (i1), strain (f4); id (id) i4 */
PetscErrorCode nc_write_particles(int cont, const int32_t *ids, const double *x, const double *z, const double *lith,
                                  const double *strain, PetscInt ne)
{
	PetscFunctionBeginUser;
	if (ne <= 0) PetscFunctionReturn(PETSC_SUCCESS);
	std::vector<NcScale> scales = {{"id", H5T_STD_I32LE, (hsize_t)ne, ids, {{"cf_role", "trajectory_id"}, {"long_name", "particle_id"}}}};
	hsize_t sh = (hsize_t)ne;
	std::vector<NcVar> vars = {
		{"x", H5T_IEEE_F32LE, H5T_NATIVE_DOUBLE, {"id"}, {sh}, x, {{"axis", "X"}, {"long_name", "x"}, {"standard_name", "projection_x_coordinate"}, {"units", "m"}}},
		{"z", H5T_IEEE_F32LE, H5T_NATIVE_DOUBLE, {"id"}, {sh}, z, {{"axis", "Z"}, {"long_name", "z"}, {"standard_name", "depth"}, {"units", "m"}}},
		{"lithology", H5T_STD_I8LE, H5T_NATIVE_DOUBLE, {"id"}, {sh}, lith, {{"coordinates", "time z x"}, {"long_name", "lithology"}}},
		{"strain", H5T_IEEE_F32LE, H5T_NATIVE_DOUBLE, {"id"}, {sh}, strain, {{"long_name", "strain"}, {"units", "dimensionless"}}}};
	PetscCall(nc_write_generic("particles_trajectories.nc", cont, scales, vars,
	                           {{"Conventions", "CF-1.8"}, {"description", "particle trajectories"}, {"featureType", "trajectory"}, {"reference_timestep", "0"}}));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Called once after reading param.txt (all ranks): stops if the folder has the .nc outputs of a previous run */
PetscErrorCode netcdf_check_output_folder(void)
{
	const char *vars[] = {"density", "viscosity", "pressure", "strain", "strain_rate", "temperature", "velocity", "heat",
	                      "thermal_diffusivity", "X_depletion", "Phi", "dPhi", "lithology", "surface", "particles_trajectories"};
	struct stat st;

	PetscFunctionBeginUser;
	for (const char *v : vars) {
		std::string f = std::string(v) + ".nc";
		if (stat(f.c_str(), &st) == 0)
			SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_FILE_UNEXPECTED, "There is already %s from a previous run: move or delete the .nc outputs before running again", f.c_str());
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}
