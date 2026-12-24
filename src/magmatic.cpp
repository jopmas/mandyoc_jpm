#include <petscdmda.h>
#include <petscdmshell.h>
#include <petscdmswarm.h>
#include <petsc/private/dmimpl.h>
#include <petscmath.h>
#include <petscviewer.h>

#include <petscksp.h>

#include "mesh.h"

PetscErrorCode magmatic_extrusive(PetscReal magma_volume,PetscReal x_center);
PetscErrorCode sp_update_surface_swarm_particles_properties(PetscInt active_layer);


extern DM da_Thermal;
extern DM dms;
extern DM da_Veloc;

extern DM dms_s;
extern PetscInt dms_s_ppe;

extern Vec Phi;

extern PetscReal x_magma_high;
extern PetscReal z_magma_high;

extern PetscInt magmatic_layer;

extern PetscReal previous_magmatic_volume;
extern PetscReal h0_scaled;

extern PetscInt geometry_annulus;
PetscReal annulus_metric_x(PetscReal z);
PetscInt annulus_full();

PetscErrorCode calc_magmatic_extraction(){

    PetscErrorCode ierr;

    PetscReal total_magmatism;
    PetscReal magmatism_volume;

    if (geometry_annulus || mesh_refined()) {
        // annulus: the area of each node is scaled by r/R_outer (x is the arc length at the outer radius).
        // refined mesh: integral of Phi by the trapezoidal rule, as in mandyocjll; uniform mesh: sum of Phi on the
        // nodes times the area of an element, as in the original code
        PetscBool refined = mesh_refined() ? PETSC_TRUE : PETSC_FALSE;
        PetscScalar **pp;
        PetscInt sx, sz, mx, mz, i, k;
        PetscReal local_sum = 0.0;
        ierr = DMDAGetCorners(da_Thermal, &sx, &sz, NULL, &mx, &mz, NULL); CHKERRQ(ierr);
        ierr = DMDAVecGetArray(da_Thermal, Phi, &pp); CHKERRQ(ierr);
        for (k = sz; k < sz + mz; k++) for (i = sx; i < sx + mx; i++) {
            if (annulus_full() && i == Nx-1) continue; // full ring: the copy of the column i = 0
            PetscReal area = refined ? mesh_node_length_x(i, annulus_full())*mesh_node_length_z(k) : 1.0;
            local_sum += area*pp[k][i]/annulus_metric_x(mesh_node_z(k));
        }
        ierr = DMDAVecRestoreArray(da_Thermal, Phi, &pp); CHKERRQ(ierr);
        ierr = MPI_Allreduce(&local_sum, &total_magmatism, 1, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD); CHKERRQ(ierr);
    }
    else {
        VecSum(Phi,&total_magmatism);
    }
    if (!mesh_refined()) total_magmatism*=dx_const*dz_const;

    magmatism_volume = total_magmatism - previous_magmatic_volume;

    PetscPrintf(PETSC_COMM_WORLD,"Volume of magmatism created: %lg m2\n",magmatism_volume*h0_scaled*h0_scaled);

    // shallowest particle that melted since the last extraction, among all the processes. Depths closer than 1 cm are
    // a tie, won by the smallest x, so that the position does not depend on the number of processes
    PetscReal global_x_magma_high;
    PetscReal global_z_magma_high;
    ierr = MPI_Allreduce(&z_magma_high, &global_z_magma_high, 1, MPIU_REAL, MPIU_MAX, PETSC_COMM_WORLD); CHKERRQ(ierr);
    PetscBool melted = (global_z_magma_high > -PETSC_MAX_REAL) ? PETSC_TRUE : PETSC_FALSE;

    if (magmatism_volume>0.0 && !melted){
        // the volume on the mesh changes a little when the particles move: without new melt it waits for the next
        // extraction
        PetscPrintf(PETSC_COMM_WORLD,"No particle melted since the last extraction: nothing is extracted\n");
        return 0;
    }

    previous_magmatic_volume = total_magmatism;

    if (magmatism_volume>0.0){
        PetscReal candidate = (z_magma_high >= global_z_magma_high - 0.01/h0_scaled) ? x_magma_high : PETSC_MAX_REAL;
        ierr = MPI_Allreduce(&candidate, &global_x_magma_high, 1, MPIU_REAL, MPIU_MIN, PETSC_COMM_WORLD); CHKERRQ(ierr);

        PetscPrintf(PETSC_COMM_WORLD,"x_magma_high: %lf\n",global_x_magma_high*h0_scaled);
        PetscPrintf(PETSC_COMM_WORLD,"z_magma_high: %lf\n",global_z_magma_high*h0_scaled);

        ierr = magmatic_extrusive(magmatism_volume, global_x_magma_high); CHKERRQ(ierr);

        ierr = sp_update_surface_swarm_particles_properties(magmatic_layer); CHKERRQ(ierr);
    }

    // the next extraction looks only at the particles that melt from now on
    x_magma_high = 0.0;
    z_magma_high = -PETSC_MAX_REAL;

    // without this return, clang ends the function (declared PetscErrorCode) with a trap: SIGTRAP at the first
    // extraction
    return 0;
}


PetscErrorCode magmatic_extrusive(PetscReal magma_volume,PetscReal x_center)
{
    PetscErrorCode ierr;
    PetscMPIInt rank;

    PetscFunctionBeginUser;

    ierr = MPI_Comm_rank(PETSC_COMM_WORLD, &rank); CHKERRQ(ierr);

    PetscInt n;
    PetscInt j;
    PetscInt si;
    PetscInt bs;

    PetscInt nlocal;
    PetscInt seq_surface_size;

    Vec global_surface;
    Vec seq_surface;
    VecScatter ctx;
    PetscReal *seq_array = NULL;
    PetscReal *seq_array_copy = NULL;
    PetscReal *seq_array_aux = NULL;
    PetscReal *array = NULL;

    ierr = DMSwarmCreateGlobalVectorFromField(dms_s, DMSwarmPICField_coor, &global_surface); CHKERRQ(ierr);
    ierr = VecScatterCreateToZero(global_surface, &ctx, &seq_surface); CHKERRQ(ierr);
    ierr = VecScatterBegin(ctx, global_surface, seq_surface, INSERT_VALUES, SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterEnd(ctx, global_surface, seq_surface, INSERT_VALUES, SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterDestroy(&ctx); CHKERRQ(ierr);
    ierr = DMSwarmDestroyGlobalVectorFromField(dms_s, DMSwarmPICField_coor, &global_surface); CHKERRQ(ierr);

    ierr = VecGetSize(seq_surface, &seq_surface_size); CHKERRQ(ierr);
    ierr = VecGetArray(seq_surface, &seq_array); CHKERRQ(ierr);

    n = seq_surface_size/2;


    if (!rank) {

        PetscReal diff_h;
        PetscReal dx_sed = seq_array[2*1]-seq_array[2*0];
        
        PetscReal Delta_x;

        //magmatic

        PetscReal sigma = 10000.0/h0_scaled; // !!! make it free for the user

        //maximum thickness of the magmatism: Area/(sigma*sqrt(2*pi))
        PetscReal magma_amplitude = magma_volume/(sigma*sqrt(2*3.14159));

        for (j=0; j<n; j++){
            Delta_x = j*dx_sed - x_center;
            // full ring: the shortest way around (x = 0 and x = Lx are the same point)
            if (annulus_full()) Delta_x -= Lx*floor(Delta_x/Lx + 0.5);
            diff_h = magma_amplitude*exp(-Delta_x*Delta_x/(2*sigma*sigma));

            seq_array[2*j+1] += diff_h;
        }

        
    }

    ierr = MPI_Bcast(&seq_surface_size, 1, MPI_INT, 0, PETSC_COMM_WORLD); CHKERRQ(ierr);

    if (rank) {
        ierr = PetscCalloc1(seq_surface_size, &seq_array_copy); CHKERRQ(ierr);
        ierr = MPI_Bcast(seq_array_copy, seq_surface_size, MPIU_SCALAR, 0, PETSC_COMM_WORLD); CHKERRQ(ierr);
        seq_array_aux = seq_array_copy;
    } else {
        ierr = MPI_Bcast(seq_array, seq_surface_size, MPIU_SCALAR, 0, PETSC_COMM_WORLD);
        seq_array_aux = seq_array;
    }

    ierr = DMDAGetCorners(da_Veloc, &si, NULL, NULL, NULL, NULL, NULL); CHKERRQ(ierr);
    ierr = DMSwarmGetLocalSize(dms_s, &nlocal); CHKERRQ(ierr);
    ierr = DMSwarmGetField(dms_s, DMSwarmPICField_coor, &bs, NULL, (void**)&array); CHKERRQ(ierr);

    for (j = 0; j < nlocal; j++) {
        array[2*j] = seq_array_aux[mesh_surface_first(si, dms_s_ppe)*2+2*j];
        array[2*j+1] = seq_array_aux[mesh_surface_first(si, dms_s_ppe)*2+2*j+1];
    }

    ierr = DMSwarmRestoreField(dms_s, DMSwarmPICField_coor, &bs, NULL, (void **)&array); CHKERRQ(ierr);
    ierr = VecRestoreArray(seq_surface, &seq_array); CHKERRQ(ierr);
    ierr = VecDestroy(&seq_surface); CHKERRQ(ierr);
    if (rank) {
        ierr = PetscFree(seq_array_copy); CHKERRQ(ierr);
    }

    PetscFunctionReturn(0);
}