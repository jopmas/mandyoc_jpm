/*
 * [jopmas/Claude] HDF5 (NetCDF-4 compatible) output for Mandyoc.
 *
 * This whole file was added by jopmas with Claude (Anthropic). It does not
 * replace any of the original output routines: it is only used when
 * `hdf5_output = True` is set in param.txt. Otherwise Mandyoc writes its
 * original ASCII (*.txt) or PETSc binary (*.bin) files exactly as before.
 *
 * Layout: one file per printed step, written collectively in parallel
 * (MPI-IO) through PETSc's HDF5 viewer:
 *
 *   mandyoc_<step>.h5
 *     /temperature, /pressure, /viscosity, /density, /heat, /strain,
 *     /strain_rate, ...                 (Nz, Nx)       or (Nz, Ny, Nx)       [2D/3D]
 *     /velocity, /bc_velocity           (Nz, Nx, 2)    or (Nz, Ny, Nx, 3)
 *     /particles/coordinates            (Np, dim)
 *     /particles/itag, /particles/layer (Np,)  int
 *     /particles/strain_fac             (Np,)
 *     attribute "/time"                 (years; same value as time_<step>.txt)
 *
 * Read with h5py, or with xarray:
 *   xr.open_dataset("mandyoc_10.h5", engine="h5netcdf", phony_dims="sort")
 */

#include <petscdmda.h>
#include <petscdmswarm.h>
#include <petscviewerhdf5.h>
#include <set>

extern double tempo;
extern PetscBool plot_sediment;
extern int n_interfaces;

/* Steps whose HDF5 file was already (re)created in this run: the first write of a
 * step truncates any stale file from a previous run, the next ones append to it. */
static std::set<int> hdf5_steps_created;

static PetscErrorCode hdf5_open_step_file(int cont, PetscViewer *viewer)
{
	char name[PETSC_MAX_PATH_LEN];
	PetscFileMode mode;

	PetscFunctionBeginUser;
	PetscCall(PetscSNPrintf(name, sizeof(name), "mandyoc_%d.h5", cont));
	if (hdf5_steps_created.count(cont)) {
		mode = FILE_MODE_APPEND;
	} else {
		mode = FILE_MODE_WRITE;
		hdf5_steps_created.insert(cont);
	}
	PetscCall(PetscViewerHDF5Open(PETSC_COMM_WORLD, name, mode, viewer));
	if (mode == FILE_MODE_WRITE) {
		PetscReal t = (PetscReal)tempo;
		PetscCall(PetscViewerHDF5WriteAttribute(*viewer, "/", "time", PETSC_REAL, &t));
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Grid field (any DMDA vector) -> dataset "/<variable_name>" in mandyoc_<cont>.h5 */
PetscErrorCode write_all_hdf5_(int cont, Vec u, const char *variable_name)
{
	PetscViewer viewer;
	const char *old_name;
	char saved_name[256] = "";

	PetscFunctionBeginUser;
	/* VecView names the dataset after the Vec, so name it temporarily */
	PetscCall(PetscObjectGetName((PetscObject)u, &old_name));
	if (old_name) PetscCall(PetscStrncpy(saved_name, old_name, sizeof(saved_name)));
	PetscCall(PetscObjectSetName((PetscObject)u, variable_name));

	PetscCall(hdf5_open_step_file(cont, &viewer));
	PetscCall(VecView(u, viewer));
	PetscCall(PetscViewerDestroy(&viewer));

	PetscCall(PetscObjectSetName((PetscObject)u, saved_name));
	PetscFunctionReturn(PETSC_SUCCESS);
}

/* Same particle selection as SwarmViewGP_2d / SwarmViewGP_3d */
static inline PetscBool particle_is_printed(PetscInt dim, PetscInt itag, PetscInt layer)
{
	if (itag > 9999) return PETSC_TRUE;
	if (dim == 2 && plot_sediment == PETSC_TRUE && layer == n_interfaces - 1) return PETSC_TRUE;
	return PETSC_FALSE;
}

/* Particles -> group "/particles" in mandyoc_<cont>.h5 (replaces step_<cont>_<rank>.txt) */
PetscErrorCode SwarmViewGP_hdf5(DM dms, int cont, PetscInt dim)
{
	PetscReal *coor, *strain_fac;
	PetscInt *itag, *layer;
	PetscInt npoints, p, n = 0, k = 0, bs;
	PetscInt *sel_itag, *sel_layer;
	PetscScalar *a_coor, *a_sf;
	Vec v_coor, v_sf;
	IS is_itag, is_layer;
	PetscViewer viewer;

	PetscFunctionBeginUser;
	PetscCall(DMSwarmGetLocalSize(dms, &npoints));
	PetscCall(DMSwarmGetField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));
	PetscCall(DMSwarmGetField(dms, "itag", NULL, NULL, (void **)&itag));
	PetscCall(DMSwarmGetField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(DMSwarmGetField(dms, "strain_fac", NULL, NULL, (void **)&strain_fac));

	for (p = 0; p < npoints; p++) if (particle_is_printed(dim, itag[p], layer[p])) n++;

	PetscCall(VecCreateMPI(PETSC_COMM_WORLD, n * dim, PETSC_DETERMINE, &v_coor));
	PetscCall(VecSetBlockSize(v_coor, dim));
	PetscCall(VecCreateMPI(PETSC_COMM_WORLD, n, PETSC_DETERMINE, &v_sf));
	PetscCall(PetscMalloc1(n, &sel_itag));
	PetscCall(PetscMalloc1(n, &sel_layer));
	PetscCall(VecGetArray(v_coor, &a_coor));
	PetscCall(VecGetArray(v_sf, &a_sf));
	for (p = 0; p < npoints; p++) {
		if (!particle_is_printed(dim, itag[p], layer[p])) continue;
		for (PetscInt d = 0; d < dim; d++) a_coor[k * dim + d] = coor[p * bs + d];
		a_sf[k] = strain_fac[p];
		sel_itag[k] = itag[p];
		sel_layer[k] = layer[p];
		k++;
	}
	PetscCall(VecRestoreArray(v_coor, &a_coor));
	PetscCall(VecRestoreArray(v_sf, &a_sf));

	PetscCall(DMSwarmRestoreField(dms, "strain_fac", NULL, NULL, (void **)&strain_fac));
	PetscCall(DMSwarmRestoreField(dms, "layer", NULL, NULL, (void **)&layer));
	PetscCall(DMSwarmRestoreField(dms, "itag", NULL, NULL, (void **)&itag));
	PetscCall(DMSwarmRestoreField(dms, DMSwarmPICField_coor, &bs, NULL, (void **)&coor));

	PetscCall(ISCreateGeneral(PETSC_COMM_WORLD, n, sel_itag, PETSC_OWN_POINTER, &is_itag));
	PetscCall(ISCreateGeneral(PETSC_COMM_WORLD, n, sel_layer, PETSC_OWN_POINTER, &is_layer));
	PetscCall(PetscObjectSetName((PetscObject)v_coor, "coordinates"));
	PetscCall(PetscObjectSetName((PetscObject)v_sf, "strain_fac"));
	PetscCall(PetscObjectSetName((PetscObject)is_itag, "itag"));
	PetscCall(PetscObjectSetName((PetscObject)is_layer, "layer"));

	PetscCall(hdf5_open_step_file(cont, &viewer));
	PetscCall(PetscViewerHDF5PushGroup(viewer, "/particles"));
	PetscCall(VecView(v_coor, viewer));
	PetscCall(VecView(v_sf, viewer));
	PetscCall(ISView(is_itag, viewer));
	PetscCall(ISView(is_layer, viewer));
	PetscCall(PetscViewerHDF5PopGroup(viewer));
	PetscCall(PetscViewerDestroy(&viewer));

	/* sel_itag and sel_layer are owned (and freed) by the ISs */
	PetscCall(VecDestroy(&v_coor));
	PetscCall(VecDestroy(&v_sf));
	PetscCall(ISDestroy(&is_itag));
	PetscCall(ISDestroy(&is_layer));
	PetscFunctionReturn(PETSC_SUCCESS);
}
