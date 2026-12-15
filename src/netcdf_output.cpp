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
 * Only the grid fields: particles, lithology and surface keep their original files.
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

extern double tempo;
extern double Lx, Ly, depth;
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
		for (double &x : data) if (PetscAbsReal(x) < 1e-50) x = 0;

		if (!nc_created.count(name)) {
			hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
			NC_CHECK(H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED));
			NC_CHECK(H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED));
			file = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, fcpl, H5P_DEFAULT);
			NC_CHECK(file);
			H5Pclose(fcpl);
			nc_created.insert(name);

			std::vector<float> xs(M), zs(dim == 3 ? P : N), ys(dim == 3 ? N : 0);
			for (PetscInt i = 0; i < M; i++) xs[i] = (float)(M > 1 ? Lx * i / (M - 1.0) : 0.0);
			for (size_t i = 0; i < zs.size(); i++) zs[i] = (float)(zs.size() > 1 ? -depth + depth * i / (zs.size() - 1.0) : -depth);
			for (size_t i = 0; i < ys.size(); i++) ys[i] = (float)(ys.size() > 1 ? Ly * i / (ys.size() - 1.0) : 0.0);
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

/* Called once after reading param.txt (all ranks): stops if the folder has the .nc outputs of a previous run */
PetscErrorCode netcdf_check_output_folder(void)
{
	const char *vars[] = {"density", "viscosity", "pressure", "strain", "strain_rate", "temperature", "velocity", "heat",
	                      "thermal_diffusivity", "X_depletion", "Phi", "dPhi"};
	struct stat st;

	PetscFunctionBeginUser;
	for (const char *v : vars) {
		std::string f = std::string(v) + ".nc";
		if (stat(f.c_str(), &st) == 0)
			SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_FILE_UNEXPECTED, "There is already %s from a previous run: move or delete the .nc outputs before running again", f.c_str());
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}
