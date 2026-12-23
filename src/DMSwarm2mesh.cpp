#include <petscdm.h>
#include <petscdmda.h>
#include <petscdmswarm.h>

PetscErrorCode mean_value_periodic_boundary_2d(DM da,Vec F,Vec local_F, PetscScalar **ff,int esc);

extern DM dms;

extern DM da_Thermal;

extern Vec geoq,local_geoq;
extern Vec geoq_rho,local_geoq_rho;
extern Vec geoq_cont,local_geoq_cont;
extern Vec geoq_H,local_geoq_H;
extern PetscBool latent_heat;
extern Vec geoq_latent_z, local_geoq_latent_z, geoq_latent_T, local_geoq_latent_T;
extern Vec geoq_strain, local_geoq_strain;
extern Vec geoq_strain_rate, local_geoq_strain_rate;
extern Vec geoq_kappa, local_geoq_kappa;

extern Vec Temper,local_Temper;

extern long Nx,Ny,Nz;

extern double dx_const;
extern double dy_const;
extern double dz_const;

extern double Lx, Ly, depth;

extern PetscInt visc_harmonic_mean;
extern PetscInt visc_const_per_element;

extern PetscInt sticky_blanket_air;

extern PetscScalar *inter_rho;

// Metamorphic reactions (density_table.cpp)
extern PetscBool reactions_flag;
PetscBool layer_has_reactions(PetscInt layer);
PetscReal layer_density(PetscInt layer, PetscReal T, PetscReal P);
PetscBool layer_has_latent_heat(PetscInt layer);
void layer_entropy_derivatives(PetscInt layer, PetscReal T, PetscReal P, PetscReal *dS);
extern double alpha_exp_thermo, gravity;
extern PetscReal rho0_scaled, g0_scaled;
extern Vec Pressure_aux,local_P_aux;
extern PetscReal pressure0_scaled;
extern PetscScalar *inter_H;
extern PetscScalar *conductivity;

extern PetscInt periodic_boundary;

extern PetscInt WITH_SHEAR_H;
extern PetscReal Xi_shear;

extern double visc_MIN;

extern PetscReal air_threshold_density;

extern PetscReal rho0_scaled;
extern PetscReal visc0_scaled;
extern PetscReal strain_rate0_scaled;

extern PetscReal epsilon_x;

extern PetscBool magmatism_flag;

extern Vec X_depletion;
extern Vec local_X_depletion;

extern Vec dPhi;
extern Vec local_dPhi;

extern Vec Phi;
extern Vec local_Phi;

//Shear heating only in 2D!!! Must be implemented for 3D!!!
//Magmatism in 3D

PetscErrorCode Swarm2Mesh_2d(){

	PetscErrorCode ierr;
	PetscScalar             **qq,**qq_cont,**qq_rho,**TT,**qq_H,**qq_strain,**qq_kappa;
	PetscScalar				**qq_strain_rate;
	PetscScalar				**qq_X, **qq_Phi, **qq_dPhi;

	PetscFunctionBeginUser;

	ierr = VecSet(geoq,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_rho,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_cont,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_H,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_strain,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_strain_rate,0.0);CHKERRQ(ierr);

	if (magmatism_flag==PETSC_TRUE){
		ierr = VecSet(X_depletion,0.0);CHKERRQ(ierr);
		ierr = VecSet(dPhi,0.0);CHKERRQ(ierr);
		ierr = VecSet(Phi,0.0);CHKERRQ(ierr);
	}


	ierr = VecZeroEntries(local_geoq);CHKERRQ(ierr);
	ierr = VecZeroEntries(local_geoq_rho);CHKERRQ(ierr);
	ierr = VecZeroEntries(local_geoq_H);CHKERRQ(ierr);
	ierr = VecZeroEntries(local_geoq_strain);CHKERRQ(ierr);
	ierr = VecZeroEntries(local_geoq_strain_rate);CHKERRQ(ierr);

	if (magmatism_flag==PETSC_TRUE){
		ierr = VecZeroEntries(local_X_depletion);CHKERRQ(ierr);
		ierr = VecZeroEntries(local_dPhi);CHKERRQ(ierr);
		ierr = VecZeroEntries(local_Phi);CHKERRQ(ierr);
	}


	ierr = DMGlobalToLocalBegin(da_Thermal,geoq,INSERT_VALUES,local_geoq);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq,INSERT_VALUES,local_geoq);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_H,INSERT_VALUES,local_geoq_H);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_H,INSERT_VALUES,local_geoq_H);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_strain,INSERT_VALUES,local_geoq_strain);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_strain,INSERT_VALUES,local_geoq_strain);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_strain_rate,INSERT_VALUES,local_geoq_strain_rate);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_strain_rate,INSERT_VALUES,local_geoq_strain_rate);

	ierr = DMDAVecGetArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da_Thermal,local_geoq_H,&qq_H);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da_Thermal,local_geoq_strain,&qq_strain);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da_Thermal,local_geoq_strain_rate,&qq_strain_rate);CHKERRQ(ierr);

	if (magmatism_flag==PETSC_TRUE){

		ierr = DMGlobalToLocalBegin(da_Thermal,X_depletion,INSERT_VALUES,local_X_depletion);
		ierr = DMGlobalToLocalEnd(  da_Thermal,X_depletion,INSERT_VALUES,local_X_depletion);

		ierr = DMGlobalToLocalBegin(da_Thermal,Phi,INSERT_VALUES,local_Phi);
		ierr = DMGlobalToLocalEnd(  da_Thermal,Phi,INSERT_VALUES,local_Phi);

		ierr = DMGlobalToLocalBegin(da_Thermal,dPhi,INSERT_VALUES,local_dPhi);
		ierr = DMGlobalToLocalEnd(  da_Thermal,dPhi,INSERT_VALUES,local_dPhi);

		ierr = DMDAVecGetArray(da_Thermal,local_X_depletion,&qq_X);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Thermal,local_Phi,&qq_Phi);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Thermal,local_dPhi,&qq_dPhi);CHKERRQ(ierr);
	}


	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_cont,INSERT_VALUES,local_geoq_cont);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_cont,INSERT_VALUES,local_geoq_cont);

	ierr = DMDAVecGetArray(da_Thermal,local_geoq_cont,&qq_cont);CHKERRQ(ierr);



	PetscInt nlocal,bs,p;

	PetscReal *array;
	PetscReal *geoq_fac;
	PetscReal *strain_fac;
	PetscReal *strain_rate_fac;
	PetscInt *layer_array;

	PetscReal inter_H_aux;
	PetscReal rho_p;

	// entropy of the reactions, for the latent heat
	PetscScalar **qq_latent_z,**qq_latent_T;
	if (latent_heat==PETSC_TRUE){
		ierr = VecSet(geoq_latent_z,0.0);CHKERRQ(ierr);
		ierr = VecSet(geoq_latent_T,0.0);CHKERRQ(ierr);
		ierr = VecZeroEntries(local_geoq_latent_z);CHKERRQ(ierr);
		ierr = VecZeroEntries(local_geoq_latent_T);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Thermal,local_geoq_latent_z,&qq_latent_z);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Thermal,local_geoq_latent_T,&qq_latent_T);CHKERRQ(ierr);
	}

	// T and P at the nodes, for the metamorphic reactions
	PetscScalar **tt_rho,**pp_rho;
	if (reactions_flag==PETSC_TRUE){
		ierr = DMGlobalToLocalBegin(da_Thermal,Temper,INSERT_VALUES,local_Temper);CHKERRQ(ierr);
		ierr = DMGlobalToLocalEnd(  da_Thermal,Temper,INSERT_VALUES,local_Temper);CHKERRQ(ierr);
		ierr = DMGlobalToLocalBegin(da_Thermal,Pressure_aux,INSERT_VALUES,local_P_aux);CHKERRQ(ierr);
		ierr = DMGlobalToLocalEnd(  da_Thermal,Pressure_aux,INSERT_VALUES,local_P_aux);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Thermal,local_Temper,&tt_rho);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Thermal,local_P_aux,&pp_rho);CHKERRQ(ierr);
	}

	ierr = DMSwarmGetLocalSize(dms,&nlocal);CHKERRQ(ierr);

	ierr = DMSwarmGetField(dms,DMSwarmPICField_coor,&bs,NULL,(void**)&array);CHKERRQ(ierr);
	ierr = DMSwarmGetField(dms,"geoq_fac",NULL,NULL,(void**)&geoq_fac);CHKERRQ(ierr);
	ierr = DMSwarmGetField(dms,"layer",&bs,NULL,(void**)&layer_array);CHKERRQ(ierr);
	ierr = DMSwarmGetField(dms,"strain_fac",NULL,NULL,(void**)&strain_fac);CHKERRQ(ierr);
	ierr = DMSwarmGetField(dms,"strain_rate_fac",NULL,NULL,(void**)&strain_rate_fac);CHKERRQ(ierr);

	PetscReal *X_array;
	PetscReal *Phi_array;
	PetscReal *dPhi_array;

	if (magmatism_flag==PETSC_TRUE){
		ierr = DMSwarmGetField(dms,"X",NULL,NULL,(void**)&X_array);CHKERRQ(ierr);
		ierr = DMSwarmGetField(dms,"Phi",NULL,NULL,(void**)&Phi_array);CHKERRQ(ierr);
		ierr = DMSwarmGetField(dms,"dPhi",NULL,NULL,(void**)&dPhi_array);CHKERRQ(ierr);
	}

	for (p=0; p<nlocal; p++) {
		PetscReal cx,cz;
		PetscReal rx,rz,rfac;
		PetscInt i,k;

		cx = array[2*p];
		if (cx>=Lx) {
			printf("Swarm2Mesh - outside: cx=%lf>=%lf\n",cx,Lx);
			cx=Lx-epsilon_x;
		}
		if (cx<=0.0) {
			printf("Swarm2Mesh - outside: cx=%lf<=0.0\n",cx);
			cx=epsilon_x;
		}
		cz = array[2*p+1];
		if (cz>=0){
			printf("Swarm2Mesh - outside: cz=%lf>=0.0\n",cz);
			cz=-epsilon_x;
		}
		if (cz<=-depth){
			printf("Swarm2Mesh - outside: cz=%lf<=-%lf\n",cz,depth);
			cz=-depth+epsilon_x;
		}

		i = (int)(cx/dx_const);
		k = (int)((cz+depth)/dz_const);



		if (i<0 || i>=Nx-1) {printf("weird i=%d cx=%f , Swarm2Mesh\n",i,cx); exit(1);}
		if (k<0 || k>=Nz-1) {printf("weird k=%d cz=%f , Swarm2Mesh\n",k,cz); exit(1);}

		if (i==Nx-1) i=Nx-2;
		if (k==Nz-1) k=Nz-2;

		rx = (cx-i*dx_const)/dx_const;
		rz = (cz-(-depth+k*dz_const))/dz_const;

		if (rx<-1e-12 || rx>1.0+1e-12) {printf("weird rx=%f , Swarm2Mesh\n",rx); exit(1);} // tolerate round-off, as get_rx in DMSwarm_move.cpp
		rx = PetscMin(PetscMax(rx,0.0),1.0);
		if (rz<-1e-12 || rz>1.0+1e-12) {printf("weird rz=%f , Swarm2Mesh\n",rz); exit(1);} // tolerate round-off, as get_rx in DMSwarm_move.cpp
		rz = PetscMin(PetscMax(rz,0.0),1.0);

		rho_p = inter_rho[layer_array[p]];
		if (reactions_flag==PETSC_TRUE && (layer_has_reactions(layer_array[p]) || layer_has_latent_heat(layer_array[p]))){
			PetscReal T_p = (1.0-rz)*((1.0-rx)*tt_rho[k][i] + rx*tt_rho[k][i+1]) + rz*((1.0-rx)*tt_rho[k+1][i] + rx*tt_rho[k+1][i+1]);
			PetscReal P_p = (1.0-rz)*((1.0-rx)*pp_rho[k][i] + rx*pp_rho[k][i+1]) + rz*((1.0-rx)*pp_rho[k+1][i] + rx*pp_rho[k+1][i+1]);
			if (layer_has_reactions(layer_array[p])) rho_p = layer_density(layer_array[p], T_p, P_p*pressure0_scaled);
			if (layer_has_latent_heat(layer_array[p])){
				PetscReal dS[2];
				layer_entropy_derivatives(layer_array[p], T_p, P_p*pressure0_scaled, dS);
				dS[1] *= rho_p*rho0_scaled*(1.0-alpha_exp_thermo*T_p)*gravity*g0_scaled; // dS/dP * weight of the rock
				PetscReal N_p[4] = {(1.0-rx)*(1.0-rz), rx*(1.0-rz), (1.0-rx)*rz, rx*rz};
				for (PetscInt q=0; q<4; q++){
					qq_latent_T[k+q/2][i+q%2] += N_p[q]*dS[0];
					qq_latent_z[k+q/2][i+q%2] += N_p[q]*dS[1];
				}
			}
		}

		if (WITH_SHEAR_H == 1){
			inter_H_aux = inter_H[layer_array[p]] + Xi_shear*4*geoq_fac[p]*strain_rate_fac[p]*strain_rate_fac[p]/rho_p
				*(visc0_scaled*strain_rate0_scaled*strain_rate0_scaled/rho0_scaled); // W/kg
		}
		else {
			inter_H_aux = inter_H[layer_array[p]];
		}


		rfac = (1.0-rx)*(1.0-rz);
		qq_rho	[k][i] += rfac*rho_p;
		qq_H	[k][i] += rfac*inter_H_aux;
		qq_strain[k][i] += rfac*strain_fac[p];
		qq_strain_rate[k][i] += rfac*strain_rate_fac[p];
		qq_cont	[k][i] += rfac;

		rfac = (rx)*(1.0-rz);
		qq_rho	[k][i+1] += rfac*rho_p;
		qq_H	[k][i+1] += rfac*inter_H_aux;
		qq_strain[k][i+1] += rfac*strain_fac[p];
		qq_strain_rate[k][i+1] += rfac*strain_rate_fac[p];
		qq_cont	[k][i+1] += rfac;

		rfac = (1.0-rx)*(rz);
		qq_rho	[k+1][i] += rfac*rho_p;
		qq_H	[k+1][i] += rfac*inter_H_aux;
		qq_strain[k+1][i] += rfac*strain_fac[p];
		qq_strain_rate[k+1][i] += rfac*strain_rate_fac[p];
		qq_cont	[k+1][i] += rfac;

		rfac = (rx)*(rz);
		qq_rho	[k+1][i+1] += rfac*rho_p;
		qq_H	[k+1][i+1] += rfac*inter_H_aux;
		qq_strain[k+1][i+1] += rfac*strain_fac[p];
		qq_strain_rate[k+1][i+1] += rfac*strain_rate_fac[p];
		qq_cont	[k+1][i+1] += rfac;

		if (magmatism_flag==PETSC_TRUE){
			rfac = (1.0-rx)*(1.0-rz);
			qq_X[k][i] += rfac*X_array[p];
			qq_Phi[k][i] += rfac*Phi_array[p];
			qq_dPhi[k][i] += rfac*dPhi_array[p];

			rfac = (rx)*(1.0-rz);
			qq_X[k][i+1] += rfac*X_array[p];
			qq_Phi[k][i+1] += rfac*Phi_array[p];
			qq_dPhi[k][i+1] += rfac*dPhi_array[p];

			rfac = (1.0-rx)*(rz);
			qq_X[k+1][i] += rfac*X_array[p];
			qq_Phi[k+1][i] += rfac*Phi_array[p];
			qq_dPhi[k+1][i] += rfac*dPhi_array[p];

			rfac = (rx)*(rz);
			qq_X[k+1][i+1] += rfac*X_array[p];
			qq_Phi[k+1][i+1] += rfac*Phi_array[p];
			qq_dPhi[k+1][i+1] += rfac*dPhi_array[p];
		}
	}
	if (reactions_flag==PETSC_TRUE){
		ierr = DMDAVecRestoreArray(da_Thermal,local_Temper,&tt_rho);CHKERRQ(ierr);
		ierr = DMDAVecRestoreArray(da_Thermal,local_P_aux,&pp_rho);CHKERRQ(ierr);
	}


	if (visc_const_per_element==0){

		PetscPrintf(PETSC_COMM_WORLD,"\n\nThe option \nviscosity_per_element = variable \nis no longer available.\n");
		exit(-2);

		if (visc_harmonic_mean==1){
			for (p=0; p<nlocal; p++) {
				PetscReal cx,cz;
				PetscReal rx,rz,rfac;
				PetscInt i,k;

				cx = array[2*p];
				if (cx>=Lx) {
					printf("Swarm2Mesh visc_harmonic_mean 1 - outside: cx=%lf>=%lf\n",cx,Lx);
					cx=Lx-epsilon_x;
				}
				if (cx<=0.0) {
					printf("Swarm2Mesh visc_harmonic_mean 1 - outside: cx=%lf<=0.0\n",cx);
					cx=epsilon_x;
				}
				cz = array[2*p+1];
				if (cz>=0){
					printf("Swarm2Mesh visc_harmonic_mean 1 - outside: cz=%lf>=0.0\n",cz);
					cz=-epsilon_x;
				}
				if (cz<=-depth){
					printf("Swarm2Mesh visc_harmonic_mean 1 - outside: cz=%lf<=-%lf\n",cz,depth);
					cz=-depth+epsilon_x;
				}

				i = (int)(cx/dx_const);
				k = (int)((cz+depth)/dz_const);



				if (i<0 || i>=Nx-1) {printf("weird i=%d cx=%f\n",i,cx); exit(1);}
				if (k<0 || k>=Nz-1) {printf("weird k=%d cz=%f\n",k,cz); exit(1);}

				if (i==Nx-1) i=Nx-2;
				if (k==Nz-1) k=Nz-2;

				rx = (cx-i*dx_const)/dx_const;
				rz = (cz-(-depth+k*dz_const))/dz_const;

				if (rx<-1e-12 || rx>1.0+1e-12) {printf("weird rx=%f\n",rx); exit(1);} // tolerate round-off, as get_rx in DMSwarm_move.cpp
				rx = PetscMin(PetscMax(rx,0.0),1.0);
				if (rz<-1e-12 || rz>1.0+1e-12) {printf("weird rz=%f\n",rz); exit(1);} // tolerate round-off, as get_rx in DMSwarm_move.cpp
				rz = PetscMin(PetscMax(rz,0.0),1.0);

				rfac = (1.0-rx)*(1.0-rz);
				qq		[k][i] += rfac/geoq_fac[p]; //<--- harmonic

				rfac = (rx)*(1.0-rz);
				qq		[k][i+1] += rfac/geoq_fac[p]; //<--- harmonic

				rfac = (1.0-rx)*(rz);
				qq		[k+1][i] += rfac/geoq_fac[p]; //<--- harmonic

				rfac = (rx)*(rz);
				qq		[k+1][i+1] += rfac/geoq_fac[p]; //<--- harmonic
			}
		}
		else{
			for (p=0; p<nlocal; p++) {
				PetscReal cx,cz;
				PetscReal rx,rz,rfac;
				PetscInt i,k;

				cx = array[2*p];
				if (cx>=Lx) {
					printf("Swarm2Mesh visc_harmonic_mean 0 - outside: cx=%lf>=%lf\n",cx,Lx);
					cx=Lx-epsilon_x;
				}
				if (cx<=0.0) {
					printf("Swarm2Mesh visc_harmonic_mean 0 - outside: cx=%lf<=0.0\n",cx);
					cx=epsilon_x;
				}
				cz = array[2*p+1];
				if (cz>=0){
					printf("Swarm2Mesh visc_harmonic_mean 0 - outside: cz=%lf>=0.0\n",cz);
					cz=-epsilon_x;
				}
				if (cz<=-depth){
					printf("Swarm2Mesh visc_harmonic_mean 0 - outside: cz=%lf<=-%lf\n",cz,depth);
					cz=-depth+epsilon_x;
				}

				i = (int)(cx/dx_const);
				k = (int)((cz+depth)/dz_const);

				if (i<0 || i>=Nx-1) {printf("weird i=%d\n",i); exit(1);}
				if (k<0 || k>=Nz-1) {printf("weird k=%d\n",k); exit(1);}

				if (i==Nx-1) i=Nx-2;
				if (k==Nz-1) k=Nz-2;

				rx = (cx-i*dx_const)/dx_const;
				rz = (cz-(-depth+k*dz_const))/dz_const;

				if (rx<-1e-12 || rx>1.0+1e-12) {printf("weird rx=%f\n",rx); exit(1);} // tolerate round-off, as get_rx in DMSwarm_move.cpp
				rx = PetscMin(PetscMax(rx,0.0),1.0);
				if (rz<-1e-12 || rz>1.0+1e-12) {printf("weird rz=%f\n",rz); exit(1);} // tolerate round-off, as get_rx in DMSwarm_move.cpp
				rz = PetscMin(PetscMax(rz,0.0),1.0);


				rfac = (1.0-rx)*(1.0-rz);
				qq		[k][i] += rfac*geoq_fac[p];

				rfac = (rx)*(1.0-rz);
				qq		[k][i+1] += rfac*geoq_fac[p];

				rfac = (1.0-rx)*(rz);
				qq		[k+1][i] += rfac*geoq_fac[p];

				rfac = (rx)*(rz);
				qq		[k+1][i+1] += rfac*geoq_fac[p];

			}
		}
	}

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq,ADD_VALUES,geoq);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq,ADD_VALUES,geoq);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_rho,ADD_VALUES,geoq_rho);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_rho,ADD_VALUES,geoq_rho);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_H,&qq_H);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_H,ADD_VALUES,geoq_H);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_H,ADD_VALUES,geoq_H);CHKERRQ(ierr);

	if (latent_heat==PETSC_TRUE){
		ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_latent_z,&qq_latent_z);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_latent_z,ADD_VALUES,geoq_latent_z);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_latent_z,ADD_VALUES,geoq_latent_z);CHKERRQ(ierr);
		ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_latent_T,&qq_latent_T);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_latent_T,ADD_VALUES,geoq_latent_T);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_latent_T,ADD_VALUES,geoq_latent_T);CHKERRQ(ierr);
	}

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_strain,&qq_strain);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_strain,ADD_VALUES,geoq_strain);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_strain,ADD_VALUES,geoq_strain);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_strain_rate,&qq_strain_rate);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_strain_rate,ADD_VALUES,geoq_strain_rate);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_strain_rate,ADD_VALUES,geoq_strain_rate);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_cont,&qq_cont);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_cont,ADD_VALUES,geoq_cont);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_cont,ADD_VALUES,geoq_cont);CHKERRQ(ierr);

	if (magmatism_flag==PETSC_TRUE){
		ierr = DMDAVecRestoreArray(da_Thermal,local_X_depletion,&qq_X);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_X_depletion,ADD_VALUES,X_depletion);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_X_depletion,ADD_VALUES,X_depletion);CHKERRQ(ierr);

		ierr = DMDAVecRestoreArray(da_Thermal,local_Phi,&qq_Phi);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_Phi,ADD_VALUES,Phi);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_Phi,ADD_VALUES,Phi);CHKERRQ(ierr);

		ierr = DMDAVecRestoreArray(da_Thermal,local_dPhi,&qq_dPhi);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_dPhi,ADD_VALUES,dPhi);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_dPhi,ADD_VALUES,dPhi);CHKERRQ(ierr);
	}


	if (periodic_boundary==1){
		ierr = mean_value_periodic_boundary_2d(da_Thermal,geoq_rho,local_geoq_rho,qq_rho,1);
		ierr = mean_value_periodic_boundary_2d(da_Thermal,geoq_H,local_geoq_H,qq_H,1);
		if (latent_heat==PETSC_TRUE){
			ierr = mean_value_periodic_boundary_2d(da_Thermal,geoq_latent_z,local_geoq_latent_z,qq_latent_z,1);
			ierr = mean_value_periodic_boundary_2d(da_Thermal,geoq_latent_T,local_geoq_latent_T,qq_latent_T,1);
		}
		ierr = mean_value_periodic_boundary_2d(da_Thermal,geoq,local_geoq,qq,1);
		ierr = mean_value_periodic_boundary_2d(da_Thermal,geoq_strain,local_geoq_strain,qq_strain,1);
		ierr = mean_value_periodic_boundary_2d(da_Thermal,geoq_strain_rate,local_geoq_strain_rate,qq_strain_rate,1);
		ierr = mean_value_periodic_boundary_2d(da_Thermal,geoq_cont,local_geoq_cont,qq_cont,1);
		if (magmatism_flag==PETSC_TRUE){
			// without these, X_depletion, Phi and dPhi were halved at the nodes of the seam (divided by the summed geoq_cont)
			ierr = mean_value_periodic_boundary_2d(da_Thermal,X_depletion,local_X_depletion,qq_X,1);
			ierr = mean_value_periodic_boundary_2d(da_Thermal,Phi,local_Phi,qq_Phi,1);
			ierr = mean_value_periodic_boundary_2d(da_Thermal,dPhi,local_dPhi,qq_dPhi,1);
		}
	}


	VecPointwiseDivide(geoq,geoq,geoq_cont);
	if (visc_harmonic_mean==1) VecReciprocal(geoq); //<--- harmonic

	VecPointwiseDivide(geoq_rho,geoq_rho,geoq_cont);
	VecPointwiseDivide(geoq_H,geoq_H,geoq_cont);
	if (latent_heat==PETSC_TRUE){
		VecPointwiseDivide(geoq_latent_z,geoq_latent_z,geoq_cont);
		VecPointwiseDivide(geoq_latent_T,geoq_latent_T,geoq_cont);
	}
	VecPointwiseDivide(geoq_strain,geoq_strain,geoq_cont);
	VecPointwiseDivide(geoq_strain_rate,geoq_strain_rate,geoq_cont);

	if (magmatism_flag==PETSC_TRUE){
		VecPointwiseDivide(X_depletion,X_depletion,geoq_cont);
		VecPointwiseDivide(dPhi,dPhi,geoq_cont);
		VecPointwiseDivide(Phi,Phi,geoq_cont);
	}

	if (visc_const_per_element==1){
		ierr = VecSet(geoq,0.0);CHKERRQ(ierr);
		ierr = VecSet(geoq_cont,0.0);CHKERRQ(ierr);
		ierr = VecSet(geoq_kappa,0.0);CHKERRQ(ierr);

		ierr = DMGlobalToLocalBegin(da_Thermal,geoq,INSERT_VALUES,local_geoq);
		ierr = DMGlobalToLocalEnd(  da_Thermal,geoq,INSERT_VALUES,local_geoq);
		ierr = DMDAVecGetArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);

		ierr = DMGlobalToLocalBegin(da_Thermal,geoq_kappa,INSERT_VALUES,local_geoq_kappa);
		ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_kappa,INSERT_VALUES,local_geoq_kappa);
		ierr = DMDAVecGetArray(da_Thermal,local_geoq_kappa,&qq_kappa);CHKERRQ(ierr);

		ierr = DMGlobalToLocalBegin(da_Thermal,geoq_cont,INSERT_VALUES,local_geoq_cont);
		ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_cont,INSERT_VALUES,local_geoq_cont);
		ierr = DMDAVecGetArray(da_Thermal,local_geoq_cont,&qq_cont);CHKERRQ(ierr);
		if (visc_harmonic_mean==1){
			for (p=0; p<nlocal; p++) {
				PetscReal cx,cz;
				PetscInt i,k;

				cx = array[2*p];
				cz = array[2*p+1];

				i = (int)(cx/dx_const);
				k = (int)((cz+depth)/dz_const);

				qq[k][i] += 1.0/geoq_fac[p];
				qq_kappa[k][i] += 1.0/conductivity[layer_array[p]];
				qq_cont[k][i] += 1.0;
			}
		}
		else {
			for (p=0; p<nlocal; p++) {
				PetscReal cx,cz;
				PetscInt i,k;

				cx = array[2*p];
				cz = array[2*p+1];

				i = (int)(cx/dx_const);
				k = (int)((cz+depth)/dz_const);

				qq[k][i] += geoq_fac[p];
				qq_kappa[k][i] += conductivity[layer_array[p]];
				qq_cont[k][i] += 1.0;
			}
		}


		ierr = DMDAVecRestoreArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq,ADD_VALUES,geoq);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq,ADD_VALUES,geoq);CHKERRQ(ierr);

		ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_cont,&qq_cont);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_cont,ADD_VALUES,geoq_cont);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_cont,ADD_VALUES,geoq_cont);CHKERRQ(ierr);

		ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_kappa,&qq_kappa);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_kappa,ADD_VALUES,geoq_kappa);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_kappa,ADD_VALUES,geoq_kappa);CHKERRQ(ierr);

		VecPointwiseDivide(geoq,geoq,geoq_cont);
		VecPointwiseDivide(geoq_kappa,geoq_kappa,geoq_cont);
		if (visc_harmonic_mean==1) VecReciprocal(geoq); //<--- harmonic
		if (visc_harmonic_mean==1) VecReciprocal(geoq_kappa); //<--- harmonic

	}



	ierr = DMSwarmRestoreField(dms,DMSwarmPICField_coor,&bs,NULL,(void**)&array);CHKERRQ(ierr);
	ierr = DMSwarmRestoreField(dms,"geoq_fac",NULL,NULL,(void**)&geoq_fac);CHKERRQ(ierr);
	ierr = DMSwarmRestoreField(dms,"layer",&bs,NULL,(void**)&layer_array);CHKERRQ(ierr);
	ierr = DMSwarmRestoreField(dms,"strain_fac",NULL,NULL,(void**)&strain_fac);CHKERRQ(ierr);
	ierr = DMSwarmRestoreField(dms,"strain_rate_fac",NULL,NULL,(void**)&strain_rate_fac);CHKERRQ(ierr);

	if (magmatism_flag==PETSC_TRUE){
		ierr = DMSwarmRestoreField(dms,"X",&bs,NULL,(void**)&X_array);CHKERRQ(ierr);
		ierr = DMSwarmRestoreField(dms,"Phi",&bs,NULL,(void**)&Phi_array);CHKERRQ(ierr);
		ierr = DMSwarmRestoreField(dms,"dPhi",&bs,NULL,(void**)&dPhi_array);CHKERRQ(ierr);
	}

	ierr = DMGlobalToLocalBegin(da_Thermal,Temper,INSERT_VALUES,local_Temper);
	ierr = DMGlobalToLocalEnd(  da_Thermal,Temper,INSERT_VALUES,local_Temper);

	ierr = DMDAVecGetArray(da_Thermal,local_Temper,&TT);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);

	ierr = DMDAVecGetArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);


	PetscInt       sx,sz,mmx,mmz;

	ierr = DMDAGetCorners(da_Thermal,&sx,&sz,NULL,&mmx,&mmz,NULL);CHKERRQ(ierr);

	int k,i;

	for (k=sz; k<sz+mmz; k++) {
		for (i=sx; i<sx+mmx; i++) {
			if (qq_rho[k][i]<air_threshold_density){ //check: force temperature zero for low density material
				TT[k][i]=0.0;
			}
		}
	}

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_Temper,&TT);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_Temper,INSERT_VALUES,Temper);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_Temper,INSERT_VALUES,Temper);CHKERRQ(ierr);

	if (sticky_blanket_air==1){
		if (visc_const_per_element==1){

			ierr = DMGlobalToLocalBegin(da_Thermal,geoq,INSERT_VALUES,local_geoq);
			ierr = DMGlobalToLocalEnd(  da_Thermal,geoq,INSERT_VALUES,local_geoq);
			ierr = DMDAVecGetArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);

			ierr = DMGlobalToLocalBegin(da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);
			ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);
			ierr = DMDAVecGetArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);
			PetscReal rho_min=5.0/rho0_scaled,rho_max=2700.0*0.8/rho0_scaled, rho_mean; //check: in the future, make this free to the user modify
			// an element is changed if it, or the one on its left, is at the interface: each rank changes only its elements and
			// reads the density of the neighbours in the ghosts, so that the result does not depend on the number of ranks
			auto blanket = [&](PetscInt ie, PetscInt ke) {
				rho_mean = (qq_rho[ke][ie] + qq_rho[ke][ie+1] + qq_rho[ke+1][ie] + qq_rho[ke+1][ie+1])/4.0;
				return rho_mean>rho_min && rho_mean<rho_max;
			};
			for (k=sz; k<PetscMin(sz+mmz,Nz-1); k++) {
				for (i=sx; i<sx+mmx; i++) {
					PetscBool change = PETSC_FALSE;
					if (i<Nx-1 && blanket(i,k)) change = PETSC_TRUE;
					if (i>0 && blanket(i-1,k)) change = PETSC_TRUE;
					if (i==0 && periodic_boundary==1 && blanket(-2,k)) change = PETSC_TRUE; // across the seam: the ghosts -2 and -1 are the nodes Nx-2 and Nx-1
					if (change && qq[k][i]<visc_MIN*50) qq[k][i]=visc_MIN*50;
				}
			}

			ierr = DMDAVecRestoreArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);
			ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq,INSERT_VALUES,geoq);CHKERRQ(ierr);
			ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq,INSERT_VALUES,geoq);CHKERRQ(ierr);


			ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);

		}
	}


	PetscFunctionReturn(0);

}

PetscErrorCode Swarm2Mesh_3d(){ ///!!!  geoq_kappa for 3D models have to be implemented!!!

	PetscErrorCode ierr;
	PetscScalar             ***qq,***qq_cont,***qq_rho,***TT,***qq_H,***qq_strain;
	PetscScalar				***qq_strain_rate;

	PetscFunctionBeginUser;

	ierr = VecSet(geoq,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_rho,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_cont,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_H,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_strain,0.0);CHKERRQ(ierr);
	ierr = VecSet(geoq_strain_rate,0.0);CHKERRQ(ierr);

	ierr = VecZeroEntries(local_geoq);CHKERRQ(ierr);
	ierr = VecZeroEntries(local_geoq_rho);CHKERRQ(ierr);
	ierr = VecZeroEntries(local_geoq_H);CHKERRQ(ierr);
	ierr = VecZeroEntries(local_geoq_strain);CHKERRQ(ierr);
	ierr = VecZeroEntries(local_geoq_strain_rate);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq,INSERT_VALUES,local_geoq);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq,INSERT_VALUES,local_geoq);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_H,INSERT_VALUES,local_geoq_H);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_H,INSERT_VALUES,local_geoq_H);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_strain,INSERT_VALUES,local_geoq_strain);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_strain,INSERT_VALUES,local_geoq_strain);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_strain_rate,INSERT_VALUES,local_geoq_strain_rate);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_strain_rate,INSERT_VALUES,local_geoq_strain_rate);


	ierr = DMDAVecGetArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da_Thermal,local_geoq_H,&qq_H);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da_Thermal,local_geoq_strain,&qq_strain);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da_Thermal,local_geoq_strain_rate,&qq_strain_rate);CHKERRQ(ierr);


	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_cont,INSERT_VALUES,local_geoq_cont);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_cont,INSERT_VALUES,local_geoq_cont);

	ierr = DMDAVecGetArray(da_Thermal,local_geoq_cont,&qq_cont);CHKERRQ(ierr);



	PetscInt nlocal,bs,p;

	PetscReal *array;
	PetscReal *geoq_fac;
	PetscReal *strain_fac;
	PetscReal *strain_rate_fac;
	PetscInt *layer_array;

	ierr = DMSwarmGetLocalSize(dms,&nlocal);CHKERRQ(ierr);

	ierr = DMSwarmGetField(dms,DMSwarmPICField_coor,&bs,NULL,(void**)&array);CHKERRQ(ierr);
	ierr = DMSwarmGetField(dms,"geoq_fac",NULL,NULL,(void**)&geoq_fac);CHKERRQ(ierr);
	ierr = DMSwarmGetField(dms,"layer",&bs,NULL,(void**)&layer_array);CHKERRQ(ierr);
	ierr = DMSwarmGetField(dms,"strain_fac",NULL,NULL,(void**)&strain_fac);CHKERRQ(ierr);
	ierr = DMSwarmGetField(dms,"strain_rate_fac",NULL,NULL,(void**)&strain_rate_fac);CHKERRQ(ierr);

	if (visc_harmonic_mean==1){
		for (p=0; p<nlocal; p++) {
			PetscReal cx,cy,cz;
			PetscReal rx,ry,rz,rfac;
			PetscInt i,j,k;

			cx = array[3*p];
			cy = array[3*p+1];
			cz = array[3*p+2];

			if (cx>=Lx) {
				printf("moveSwarm in 3D - outside: cx=%lf>=%lf\n",cx,Lx);
				cx=Lx-epsilon_x;
			}
			if (cx<=0.0) {
				printf("moveSwarm in 3D - outside: cx=%lf<=0.0\n",cx);
				cx=epsilon_x;
			}
			if (cy>=Ly) {
				printf("moveSwarm in 3D - outside: cy=%lf>=%lf\n",cy,Ly);
				cy=Ly-epsilon_x;
			}
			if (cy<=0.0) {
				printf("moveSwarm in 3D - outside: cy=%lf<=0.0\n",cy);
				cy=epsilon_x;
			}
			if (cz>=0){
				printf("moveSwarm in 3D - outside: cz=%lf>=0.0\n",cz);
				cz=-epsilon_x;
			}
			if (cz<=-depth){
				printf("moveSwarm in 3D - outside: cz=%lf<=-%lf\n",cz,depth);
				cz=-depth+epsilon_x;
			}

			i = (int)(cx/dx_const);
			j = (int)(cy/dy_const);
			k = (int)((cz+depth)/dz_const);



			if (i<0 || i>=Nx-1) {printf("estranho i=%d\n",i); exit(1);}
			if (j<0 || j>=Ny-1) {printf("estranho j=%d\n",j); exit(1);}
			if (k<0 || k>=Nz-1) {printf("estranho k=%d\n",k); exit(1);}

			if (i==Nx-1) i=Nx-2;
			if (j==Ny-1) j=Ny-2;
			if (k==Nz-1) k=Nz-2;

			rx = (cx-i*dx_const)/dx_const;
			ry = (cy-j*dy_const)/dy_const;
			rz = (cz-(-depth+k*dz_const))/dz_const;

			if (rx<0 || rx>1) {printf("estranho rx=%f\n",rx); exit(1);}
			if (ry<0 || ry>1) {printf("estranho ry=%f\n",ry); exit(1);}
			if (rz<0 || rz>1) {printf("estranho rz=%f\n",rz); exit(1);}


			rfac = (1.0-rx)*(1.0-ry)*(1.0-rz);
			qq		[k][j][i] += rfac/geoq_fac[p]; //<--- harmonic
			qq_rho	[k][j][i] += rfac*inter_rho[layer_array[p]];
			qq_H	[k][j][i] += rfac*inter_H[layer_array[p]];
			qq_strain[k][j][i] += rfac*strain_fac[p];
			qq_strain_rate[k][j][i] += rfac*strain_rate_fac[p];
			qq_cont	[k][j][i] += rfac;

			rfac = (rx)*(1.0-ry)*(1.0-rz);
			qq		[k][j][i+1] += rfac/geoq_fac[p]; //<--- harmonic
			qq_rho	[k][j][i+1] += rfac*inter_rho[layer_array[p]];
			qq_H	[k][j][i+1] += rfac*inter_H[layer_array[p]];
			qq_strain[k][j][i+1] += rfac*strain_fac[p];
			qq_strain_rate[k][j][i+1] += rfac*strain_rate_fac[p];
			qq_cont	[k][j][i+1] += rfac;

			rfac = (1.0-rx)*(ry)*(1.0-rz);
			qq		[k][j+1][i] += rfac/geoq_fac[p]; //<--- harmonic
			qq_rho	[k][j+1][i] += rfac*inter_rho[layer_array[p]];
			qq_H	[k][j+1][i] += rfac*inter_H[layer_array[p]];
			qq_strain[k][j+1][i] += rfac*strain_fac[p];
			qq_strain_rate[k][j+1][i] += rfac*strain_rate_fac[p];
			qq_cont	[k][j+1][i] += rfac;

			rfac = (rx)*(ry)*(1.0-rz);
			qq		[k][j+1][i+1] += rfac/geoq_fac[p]; //<--- harmonic
			qq_rho	[k][j+1][i+1] += rfac*inter_rho[layer_array[p]];
			qq_H	[k][j+1][i+1] += rfac*inter_H[layer_array[p]];
			qq_strain[k][j+1][i+1] += rfac*strain_fac[p];
			qq_strain_rate[k][j+1][i+1] += rfac*strain_rate_fac[p];
			qq_cont	[k][j+1][i+1] += rfac;



			rfac = (1.0-rx)*(1.0-ry)*(rz);
			qq		[k+1][j][i] += rfac/geoq_fac[p]; //<--- harmonic
			qq_rho	[k+1][j][i] += rfac*inter_rho[layer_array[p]];
			qq_H	[k+1][j][i] += rfac*inter_H[layer_array[p]];
			qq_strain[k+1][j][i] += rfac*strain_fac[p];
			qq_strain_rate[k+1][j][i] += rfac*strain_rate_fac[p];
			qq_cont	[k+1][j][i] += rfac;

			rfac = (rx)*(1.0-ry)*(rz);
			qq		[k+1][j][i+1] += rfac/geoq_fac[p]; //<--- harmonic
			qq_rho	[k+1][j][i+1] += rfac*inter_rho[layer_array[p]];
			qq_H	[k+1][j][i+1] += rfac*inter_H[layer_array[p]];
			qq_strain[k+1][j][i+1] += rfac*strain_fac[p];
			qq_strain_rate[k+1][j][i+1] += rfac*strain_rate_fac[p];
			qq_cont	[k+1][j][i+1] += rfac;

			rfac = (1.0-rx)*(ry)*(rz);
			qq		[k+1][j+1][i] += rfac/geoq_fac[p]; //<--- harmonic
			qq_rho	[k+1][j+1][i] += rfac*inter_rho[layer_array[p]];
			qq_H	[k+1][j+1][i] += rfac*inter_H[layer_array[p]];
			qq_strain[k+1][j+1][i] += rfac*strain_fac[p];
			qq_strain_rate[k+1][j+1][i] += rfac*strain_rate_fac[p];
			qq_cont	[k+1][j+1][i] += rfac;

			rfac = (rx)*(ry)*(rz);
			qq		[k+1][j+1][i+1] += rfac/geoq_fac[p]; //<--- harmonic
			qq_rho	[k+1][j+1][i+1] += rfac*inter_rho[layer_array[p]];
			qq_H	[k+1][j+1][i+1] += rfac*inter_H[layer_array[p]];
			qq_strain[k+1][j+1][i+1] += rfac*strain_fac[p];
			qq_strain_rate[k+1][j+1][i+1] += rfac*strain_rate_fac[p];
			qq_cont	[k+1][j+1][i+1] += rfac;
		}
	}
	else{
		for (p=0; p<nlocal; p++) {
			PetscReal cx,cy,cz;
			PetscReal rx,ry,rz,rfac;
			PetscInt i,j,k;

			cx = array[3*p];
			cy = array[3*p+1];
			cz = array[3*p+2];

			if (cx>=Lx) {
				printf("moveSwarm in 3D - outside: cx=%lf>=%lf\n",cx,Lx);
				cx=Lx-epsilon_x;
			}
			if (cx<=0.0) {
				printf("moveSwarm in 3D - outside: cx=%lf<=0.0\n",cx);
				cx=epsilon_x;
			}
			if (cy>=Ly) {
				printf("moveSwarm in 3D - outside: cy=%lf>=%lf\n",cy,Ly);
				cy=Ly-epsilon_x;
			}
			if (cy<=0.0) {
				printf("moveSwarm in 3D - outside: cy=%lf<=0.0\n",cy);
				cy=epsilon_x;
			}
			if (cz>=0){
				printf("moveSwarm in 3D - outside: cz=%lf>=0.0\n",cz);
				cz=-epsilon_x;
			}
			if (cz<=-depth){
				printf("moveSwarm in 3D - outside: cz=%lf<=-%lf\n",cz,depth);
				cz=-depth+epsilon_x;
			}

			i = (int)(cx/dx_const);
			j = (int)(cy/dy_const);
			k = (int)((cz+depth)/dz_const);



			if (i<0 || i>=Nx-1) {printf("estranho i=%d\n",i); exit(1);}
			if (j<0 || j>=Ny-1) {printf("estranho j=%d\n",j); exit(1);}
			if (k<0 || k>=Nz-1) {printf("estranho k=%d\n",k); exit(1);}

			if (i==Nx-1) i=Nx-2;
			if (j==Ny-1) j=Ny-2;
			if (k==Nz-1) k=Nz-2;

			rx = (cx-i*dx_const)/dx_const;
			ry = (cy-j*dy_const)/dy_const;
			rz = (cz-(-depth+k*dz_const))/dz_const;

			if (rx<0 || rx>1) {printf("estranho rx=%f\n",rx); exit(1);}
			if (ry<0 || ry>1) {printf("estranho ry=%f\n",ry); exit(1);}
			if (rz<0 || rz>1) {printf("estranho rz=%f\n",rz); exit(1);}


			rfac = (1.0-rx)*(1.0-ry)*(1.0-rz);
			qq		[k][j][i] += rfac*geoq_fac[p];
			qq_rho	[k][j][i] += rfac*inter_rho[layer_array[p]];
			qq_H	[k][j][i] += rfac*inter_H[layer_array[p]];
			qq_strain[k][j][i] += rfac*strain_fac[p];
			qq_strain_rate[k][j][i] += rfac*strain_rate_fac[p];
			qq_cont	[k][j][i] += rfac;

			rfac = (rx)*(1.0-ry)*(1.0-rz);
			qq		[k][j][i+1] += rfac*geoq_fac[p];
			qq_rho	[k][j][i+1] += rfac*inter_rho[layer_array[p]];
			qq_H	[k][j][i+1] += rfac*inter_H[layer_array[p]];
			qq_strain[k][j][i+1] += rfac*strain_fac[p];
			qq_strain_rate[k][j][i+1] += rfac*strain_rate_fac[p];
			qq_cont	[k][j][i+1] += rfac;

			rfac = (1.0-rx)*(ry)*(1.0-rz);
			qq		[k][j+1][i] += rfac*geoq_fac[p];
			qq_rho	[k][j+1][i] += rfac*inter_rho[layer_array[p]];
			qq_H	[k][j+1][i] += rfac*inter_H[layer_array[p]];
			qq_strain[k][j+1][i] += rfac*strain_fac[p];
			qq_strain_rate[k][j+1][i] += rfac*strain_rate_fac[p];
			qq_cont	[k][j+1][i] += rfac;

			rfac = (rx)*(ry)*(1.0-rz);
			qq		[k][j+1][i+1] += rfac*geoq_fac[p];
			qq_rho	[k][j+1][i+1] += rfac*inter_rho[layer_array[p]];
			qq_H	[k][j+1][i+1] += rfac*inter_H[layer_array[p]];
			qq_strain[k][j+1][i+1] += rfac*strain_fac[p];
			qq_strain_rate[k][j+1][i+1] += rfac*strain_rate_fac[p];
			qq_cont	[k][j+1][i+1] += rfac;



			rfac = (1.0-rx)*(1.0-ry)*(rz);
			qq		[k+1][j][i] += rfac*geoq_fac[p];
			qq_rho	[k+1][j][i] += rfac*inter_rho[layer_array[p]];
			qq_H	[k+1][j][i] += rfac*inter_H[layer_array[p]];
			qq_strain[k+1][j][i] += rfac*strain_fac[p];
			qq_strain_rate[k+1][j][i] += rfac*strain_rate_fac[p];
			qq_cont	[k+1][j][i] += rfac;

			rfac = (rx)*(1.0-ry)*(rz);
			qq		[k+1][j][i+1] += rfac*geoq_fac[p];
			qq_rho	[k+1][j][i+1] += rfac*inter_rho[layer_array[p]];
			qq_H	[k+1][j][i+1] += rfac*inter_H[layer_array[p]];
			qq_strain[k+1][j][i+1] += rfac*strain_fac[p];
			qq_strain_rate[k+1][j][i+1] += rfac*strain_rate_fac[p];
			qq_cont	[k+1][j][i+1] += rfac;

			rfac = (1.0-rx)*(ry)*(rz);
			qq		[k+1][j+1][i] += rfac*geoq_fac[p];
			qq_rho	[k+1][j+1][i] += rfac*inter_rho[layer_array[p]];
			qq_H	[k+1][j+1][i] += rfac*inter_H[layer_array[p]];
			qq_strain[k+1][j+1][i] += rfac*strain_fac[p];
			qq_strain_rate[k+1][j+1][i] += rfac*strain_rate_fac[p];
			qq_cont	[k+1][j+1][i] += rfac;

			rfac = (rx)*(ry)*(rz);
			qq		[k+1][j+1][i+1] += rfac*geoq_fac[p];
			qq_rho	[k+1][j+1][i+1] += rfac*inter_rho[layer_array[p]];
			qq_H	[k+1][j+1][i+1] += rfac*inter_H[layer_array[p]];
			qq_strain[k+1][j+1][i+1] += rfac*strain_fac[p];
			qq_strain_rate[k+1][j+1][i+1] += rfac*strain_rate_fac[p];
			qq_cont	[k+1][j+1][i+1] += rfac;
		}
	}


	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq,ADD_VALUES,geoq);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq,ADD_VALUES,geoq);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_rho,ADD_VALUES,geoq_rho);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_rho,ADD_VALUES,geoq_rho);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_H,&qq_H);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_H,ADD_VALUES,geoq_H);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_H,ADD_VALUES,geoq_H);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_strain,&qq_strain);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_strain,ADD_VALUES,geoq_strain);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_strain,ADD_VALUES,geoq_strain);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_strain_rate,&qq_strain_rate);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_strain_rate,ADD_VALUES,geoq_strain_rate);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_strain_rate,ADD_VALUES,geoq_strain_rate);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_cont,&qq_cont);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_cont,ADD_VALUES,geoq_cont);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_cont,ADD_VALUES,geoq_cont);CHKERRQ(ierr);

	//VecPointwiseMax(geoq_cont,geoq_cont,geoqOnes);
	VecPointwiseDivide(geoq,geoq,geoq_cont);
	if (visc_harmonic_mean==1) VecReciprocal(geoq); //<--- harmonic

	VecPointwiseDivide(geoq_rho,geoq_rho,geoq_cont);
	VecPointwiseDivide(geoq_H,geoq_H,geoq_cont);
	VecPointwiseDivide(geoq_strain,geoq_strain,geoq_cont);
	VecPointwiseDivide(geoq_strain_rate,geoq_strain_rate,geoq_cont);
	//VecPointwiseMax(geoq,geoq,geoqOnes);


	if (visc_const_per_element==1){
		ierr = VecSet(geoq,0.0);CHKERRQ(ierr);
		ierr = VecSet(geoq_cont,0.0);CHKERRQ(ierr);

		ierr = DMGlobalToLocalBegin(da_Thermal,geoq,INSERT_VALUES,local_geoq);
		ierr = DMGlobalToLocalEnd(  da_Thermal,geoq,INSERT_VALUES,local_geoq);
		ierr = DMDAVecGetArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);


		ierr = DMGlobalToLocalBegin(da_Thermal,geoq_cont,INSERT_VALUES,local_geoq_cont);
		ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_cont,INSERT_VALUES,local_geoq_cont);
		ierr = DMDAVecGetArray(da_Thermal,local_geoq_cont,&qq_cont);CHKERRQ(ierr);
		if (visc_harmonic_mean==1){
			for (p=0; p<nlocal; p++) {
				PetscReal cx,cy,cz;
				PetscInt i,j,k;

				cx = array[3*p];
				cy = array[3*p+1];
				cz = array[3*p+2];

				if (cx>=Lx) {
					printf("moveSwarm in 3D - outside: cx=%lf>=%lf\n",cx,Lx);
					cx=Lx-epsilon_x;
				}
				if (cx<=0.0) {
					printf("moveSwarm in 3D - outside: cx=%lf<=0.0\n",cx);
					cx=epsilon_x;
				}
				if (cy>=Ly) {
					printf("moveSwarm in 3D - outside: cy=%lf>=%lf\n",cy,Ly);
					cy=Ly-epsilon_x;
				}
				if (cy<=0.0) {
					printf("moveSwarm in 3D - outside: cy=%lf<=0.0\n",cy);
					cy=epsilon_x;
				}
				if (cz>=0){
					printf("moveSwarm in 3D - outside: cz=%lf>=0.0\n",cz);
					cz=-epsilon_x;
				}
				if (cz<=-depth){
					printf("moveSwarm in 3D - outside: cz=%lf<=-%lf\n",cz,depth);
					cz=-depth+epsilon_x;
				}

				i = (int)(cx/dx_const);
				j = (int)(cy/dy_const);
				k = (int)((cz+depth)/dz_const);

				qq[k][j][i] += 1.0/geoq_fac[p];
				qq_cont[k][j][i] += 1.0;
			}
		}
		else {
			for (p=0; p<nlocal; p++) {
				PetscReal cx,cy,cz;
				PetscInt i,j,k;

				cx = array[3*p];
				cy = array[3*p+1];
				cz = array[3*p+2];

				if (cx>=Lx) {
					printf("moveSwarm in 3D - outside: cx=%lf>=%lf\n",cx,Lx);
					cx=Lx-epsilon_x;
				}
				if (cx<=0.0) {
					printf("moveSwarm in 3D - outside: cx=%lf<=0.0\n",cx);
					cx=epsilon_x;
				}
				if (cy>=Ly) {
					printf("moveSwarm in 3D - outside: cy=%lf>=%lf\n",cy,Ly);
					cy=Ly-epsilon_x;
				}
				if (cy<=0.0) {
					printf("moveSwarm in 3D - outside: cy=%lf<=0.0\n",cy);
					cy=epsilon_x;
				}
				if (cz>=0){
					printf("moveSwarm in 3D - outside: cz=%lf>=0.0\n",cz);
					cz=-epsilon_x;
				}
				if (cz<=-depth){
					printf("moveSwarm in 3D - outside: cz=%lf<=-%lf\n",cz,depth);
					cz=-depth+epsilon_x;
				}

				i = (int)(cx/dx_const);
				j = (int)(cy/dy_const);
				k = (int)((cz+depth)/dz_const);

				qq[k][j][i] += geoq_fac[p];
				qq_cont[k][j][i] += 1.0;
			}
		}


		ierr = DMDAVecRestoreArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq,ADD_VALUES,geoq);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq,ADD_VALUES,geoq);CHKERRQ(ierr);

		ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_cont,&qq_cont);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq_cont,ADD_VALUES,geoq_cont);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq_cont,ADD_VALUES,geoq_cont);CHKERRQ(ierr);

		VecPointwiseDivide(geoq,geoq,geoq_cont);
		if (visc_harmonic_mean==1) VecReciprocal(geoq); //<--- harmonic

	}





	ierr = DMSwarmRestoreField(dms,DMSwarmPICField_coor,&bs,NULL,(void**)&array);CHKERRQ(ierr);
	ierr = DMSwarmRestoreField(dms,"geoq_fac",NULL,NULL,(void**)&geoq_fac);CHKERRQ(ierr);
	//ierr = DMSwarmRestoreField(dms,"rho_fac",NULL,NULL,(void**)&rho_fac);CHKERRQ(ierr);
	//ierr = DMSwarmRestoreField(dms,"H_fac",NULL,NULL,(void**)&H_fac);CHKERRQ(ierr);
	ierr = DMSwarmRestoreField(dms,"layer",&bs,NULL,(void**)&layer_array);CHKERRQ(ierr);
	ierr = DMSwarmRestoreField(dms,"strain_fac",NULL,NULL,(void**)&strain_fac);CHKERRQ(ierr);
	ierr = DMSwarmRestoreField(dms,"strain_rate_fac",NULL,NULL,(void**)&strain_rate_fac);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(da_Thermal,Temper,INSERT_VALUES,local_Temper);
	ierr = DMGlobalToLocalEnd(  da_Thermal,Temper,INSERT_VALUES,local_Temper);

	ierr = DMDAVecGetArray(da_Thermal,local_Temper,&TT);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);
	ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);

	ierr = DMDAVecGetArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);


	PetscInt       sx,sy,sz,mmx,mmy,mmz;

	ierr = DMDAGetCorners(da_Thermal,&sx,&sy,&sz,&mmx,&mmy,&mmz);CHKERRQ(ierr);

	int k,j,i;

	for (k=sz; k<sz+mmz; k++) {
		for (j=sy; j<sy+mmy; j++) {
			for (i=sx; i<sx+mmx; i++) {
				if (qq_rho[k][j][i]<air_threshold_density){
					TT[k][j][i]=0.0;
				}
			}
		}
	}

	ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(da_Thermal,local_Temper,&TT);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(da_Thermal,local_Temper,INSERT_VALUES,Temper);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(da_Thermal,local_Temper,INSERT_VALUES,Temper);CHKERRQ(ierr);

	if (sticky_blanket_air==1){
		if (visc_const_per_element==1){

			ierr = DMGlobalToLocalBegin(da_Thermal,geoq,INSERT_VALUES,local_geoq);
			ierr = DMGlobalToLocalEnd(  da_Thermal,geoq,INSERT_VALUES,local_geoq);
			ierr = DMDAVecGetArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);

			ierr = DMGlobalToLocalBegin(da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);
			ierr = DMGlobalToLocalEnd(  da_Thermal,geoq_rho,INSERT_VALUES,local_geoq_rho);
			ierr = DMDAVecGetArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);
			PetscReal rho_min=5.0/rho0_scaled,rho_max=2700.0*0.8/rho0_scaled, rho_mean; //check: in the future, make this free to the user modify
			// as in 2D: each rank changes only its elements, from the elements at the interface among it and its lower neighbours in x and y
			auto blanket = [&](PetscInt ie, PetscInt je, PetscInt ke) {
				if (ie<0 || je<0 || ie>=Nx-1 || je>=Ny-1) return false;
				rho_mean = (qq_rho[ke][je][ie] + qq_rho[ke][je][ie+1] + qq_rho[ke+1][je][ie] + qq_rho[ke+1][je][ie+1])/8.0;
				rho_mean+= (qq_rho[ke][je+1][ie] + qq_rho[ke][je+1][ie+1] + qq_rho[ke+1][je+1][ie] + qq_rho[ke+1][je+1][ie+1])/8.0;
				return rho_mean>rho_min && rho_mean<rho_max;
			};
			for (k=sz; k<PetscMin(sz+mmz,Nz-1); k++) {
				for (j=sy; j<sy+mmy; j++) {
					for (i=sx; i<sx+mmx; i++) {
						if ((blanket(i,j,k) || blanket(i-1,j,k) || blanket(i,j-1,k) || blanket(i-1,j-1,k)) && qq[k][j][i]<visc_MIN*50) qq[k][j][i]=visc_MIN*50;
					}
				}
			}

			ierr = DMDAVecRestoreArray(da_Thermal,local_geoq,&qq);CHKERRQ(ierr);
			ierr = DMLocalToGlobalBegin(da_Thermal,local_geoq,INSERT_VALUES,geoq);CHKERRQ(ierr);
			ierr = DMLocalToGlobalEnd(da_Thermal,local_geoq,INSERT_VALUES,geoq);CHKERRQ(ierr);


			ierr = DMDAVecRestoreArray(da_Thermal,local_geoq_rho,&qq_rho);CHKERRQ(ierr);

		}
	}


	PetscFunctionReturn(0);

}
