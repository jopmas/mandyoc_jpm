#include <petscksp.h>
#include <petscdmda.h>
#include <petscsys.h>
#include <petsctime.h>

PetscErrorCode DMDAGetElementCorners_2d(DM da,PetscInt *sx,PetscInt *sz,PetscInt *mx,PetscInt *mz);
PetscErrorCode DMDAGetElementCorners_3d(DM da,PetscInt *sx,PetscInt *sy,PetscInt *sz,PetscInt *mx,PetscInt *my,PetscInt *mz);

PetscReal montaKeVeloc_simplif_2d(PetscReal *Ke,PetscReal *KeG, PetscReal *geoq_ele);
PetscReal montaKeVeloc_simplif_3d(PetscReal *Ke,PetscReal *KeG, PetscReal *geoq_ele);

PetscErrorCode write_veloc(int cont, PetscInt binary_out);
PetscErrorCode write_veloc_cond(int cont, PetscInt binary_out);

PetscErrorCode ascii2bin(char *s1, char *s2);

typedef struct {
	PetscScalar u;
	PetscScalar w;
} Stokes2d;

typedef struct {
	PetscScalar u;
	PetscScalar v;
	PetscScalar w;
} Stokes3d;

extern PetscInt binary_output;

extern double Lx, depth;

extern double dt_calor_sec;

extern double gravity;

extern PetscReal *VCe;

extern PetscReal *VfMe;

extern long V_GT;
extern long T_NE;

extern PetscReal *Ke_veloc;
extern PetscReal *Ke_veloc_final;
extern PetscReal *Ke_veloc_general;

extern double dx_const;
extern double dy_const;
extern double dz_const;

extern double depth;

extern DM da_Veloc;

extern Vec dRho;

extern Vec Temper;

extern PetscInt Verif_VG;

extern double visco_r;

extern Vec Veloc_Cond;

extern Vec Pressure;

extern Vec local_Temper;

extern Vec local_VC;

extern Vec local_FV;

extern Vec local_FP;

extern Vec local_P;

extern Vec local_dRho;

extern Vec geoq;
extern Vec local_geoq;

extern Vec geoq_strain;
extern Vec local_geoq_strain;

extern Vec geoq_strain_rate;
extern Vec local_geoq_strain_rate;


extern Vec Precon;
extern Vec local_Precon;


extern double visc_aux_MAX;
extern double visc_aux_MIN;

extern double e2_aux_MAX;
extern double e2_aux_MIN;

extern double seg_per_ano;

extern Vec Veloc;
extern Vec Veloc_fut;
extern Vec Veloc_0;

extern Vec local_V;

extern long Nx,Nz;

extern double depth;

extern PetscInt veloc_extern;
extern PetscInt i_veloc;

extern PetscInt print_visc;

extern int tcont;
extern long print_step;

extern Vec Adiag;

extern Mat VB;

extern PetscInt free_surface_stab;

extern PetscReal theta_FSSA;

extern PetscInt periodic_boundary;

extern PetscReal veloc0_scaled;

// >>> WINKLER
extern double Ly;
extern int dimensions;
extern long Ny;
extern int winkler_foundation;
extern PetscReal winkler_delta_rho;
extern PetscReal winkler_theta;
extern PetscReal winkler_p0;
extern PetscBool winkler_p0_set;
extern PetscReal *winkler_h;
// mandyoc's element matrices (Ke_veloc, VCe, VfMe) multiply the Gauss quadrature by dx*dz instead of the
// Jacobian dx*dz/4, so they are 4 times the physical integrals. Boundary terms must carry the same factor.
static const PetscReal WINKLER_FE_SCALE = 4.0;
// In 3D the matrices use dx*dy*dz instead of the Jacobian dx*dy*dz/8: factor 8.
static const PetscReal WINKLER_FE_SCALE_3D = 8.0;
// <<< WINKLER

PetscErrorCode AssembleA_Veloc_2d(Mat A,Mat AG,DM veloc_da, DM temper_da){

	PetscErrorCode         ierr;

	PetscInt i,j,k;

	PetscInt               M,P;

	MatStencil indr[T_NE],ind1[1],ind2[1],ind[V_GT], indp[1];

	PetscScalar u[V_GT*V_GT],val_cond[1];

	PetscFunctionBeginUser;

	Stokes2d					**pc;

	ierr = VecZeroEntries(local_Precon);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(veloc_da,local_Precon,&pc);CHKERRQ(ierr);

	Stokes2d					**VVC;

	ierr = VecZeroEntries(local_VC);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(veloc_da,Veloc_Cond,INSERT_VALUES,local_VC);
	ierr = DMGlobalToLocalEnd(  veloc_da,Veloc_Cond,INSERT_VALUES,local_VC);

	ierr = DMDAVecGetArray(veloc_da,local_VC,&VVC);CHKERRQ(ierr);

	PetscInt       sx,sz,mmx,mmz;

	ierr = DMDAGetCorners(veloc_da,&sx,&sz,NULL,&mmx,&mmz,NULL);CHKERRQ(ierr);

	ierr = DMDAGetInfo(veloc_da,0,&M,&P,NULL,0,0,0, 0,0,0,0,0,0);CHKERRQ(ierr);


	for (k=sz; k<sz+mmz; k++) {
		for (i=sx; i<sx+mmx; i++) {
			if (periodic_boundary==1 && i==Nx-1){
				val_cond[0]=1.0;
				ind1[0].i = i;  ind1[0].j = k; ind1[0].c = 0;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind1,val_cond,ADD_VALUES);
				ind1[0].c = 1;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind1,val_cond,ADD_VALUES);

				val_cond[0]=-1.0;
				ind2[0].i = Nx;
				ind2[0].j = k;
				ind2[0].c = 0;
				ind1[0].c = 0;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind2,val_cond,ADD_VALUES);
				ind2[0].c = 1;
				ind1[0].c = 1;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind2,val_cond,ADD_VALUES);
			}
			else {
				ind1[0].i = i;  ind1[0].j = k; ind1[0].c = 0;
				val_cond[0] = 1.0-VVC[k][i].u;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind1,val_cond,ADD_VALUES);

				//ind1[0].i = i;  ind1[0].k = k; ind1[0].c = 1;
				//val_cond[0] = 1.0-VVC[k][i].v;
				//ierr = MatSetValuesStencil(A,1,ind1,1,ind1,val_cond,ADD_VALUES);

				ind1[0].i = i;  ind1[0].j = k; ind1[0].c = 1;
				val_cond[0] = 1.0-VVC[k][i].w;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind1,val_cond,ADD_VALUES);
			}
		}
	}

	int n,g;

	PetscInt               sex,sez,mx,mz;
	PetscInt               ei,ek;

	ierr = DMDAGetElementCorners_2d(veloc_da,&sex,&sez,&mx,&mz);CHKERRQ(ierr);


	PetscScalar             **qq;

	ierr = VecZeroEntries(local_geoq);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(temper_da,geoq,INSERT_VALUES,local_geoq);
	ierr = DMGlobalToLocalEnd(  temper_da,geoq,INSERT_VALUES,local_geoq);

	ierr = DMDAVecGetArray(temper_da,local_geoq,&qq);CHKERRQ(ierr);

	PetscScalar 			**rr;

	ierr = VecZeroEntries(local_dRho);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(temper_da,dRho,INSERT_VALUES,local_dRho);
	ierr = DMGlobalToLocalEnd(  temper_da,dRho,INSERT_VALUES,local_dRho);

	ierr = DMDAVecGetArray(temper_da,local_dRho,&rr);CHKERRQ(ierr);






	PetscReal volume = dx_const*dz_const;


	PetscReal geoq_ele[T_NE],rho_ele[T_NE];

	visc_aux_MAX = 1.0E-50;
	visc_aux_MIN = 1.0E50;






	PetscReal rho_mean_bottom;
	PetscReal traction_bottom;


	for (ek = sez; ek < sez+mz; ek++) {

		for (ei = sex; ei < sex+mx; ei++) {

			/* check: future 3d version
			indr[0].i=ei  ; indr[0].j=ej  ; indr[0].k=ek  ;
			indr[1].i=ei+1; indr[1].j=ej  ; indr[1].k=ek  ;
			indr[2].i=ei  ; indr[2].j=ej+1; indr[2].k=ek  ;
			indr[3].i=ei+1; indr[3].j=ej+1; indr[3].k=ek  ;
			indr[4].i=ei  ; indr[4].j=ej  ; indr[4].k=ek+1;
			indr[5].i=ei+1; indr[5].j=ej  ; indr[5].k=ek+1;
			indr[6].i=ei  ; indr[6].j=ej+1; indr[6].k=ek+1;
			indr[7].i=ei+1; indr[7].j=ej+1; indr[7].k=ek+1;
			 */

			indr[0].i=ei  ; indr[0].j=ek  ;
			indr[1].i=ei+1; indr[1].j=ek  ;
			indr[2].i=ei  ; indr[2].j=ek+1;
			indr[3].i=ei+1; indr[3].j=ek+1;

			for (i=0;i<T_NE;i++) geoq_ele[i]=qq[indr[i].j][indr[i].i];


			montaKeVeloc_simplif_2d(Ke_veloc,Ke_veloc_general,geoq_ele);


			for (i=0;i<V_GT*V_GT;i++) Ke_veloc_final[i]=Ke_veloc[i]*volume;


			//stabilization algorithm for geodynamic numerical simulations with free surface (Kaus, 2010)

			if (free_surface_stab==1){
				for (i=0;i<T_NE;i++) rho_ele[i]=rr[indr[i].j][indr[i].i];

				rho_mean_bottom = (-rho_ele[0] - rho_ele[1] + rho_ele[2] + rho_ele[3])/2.0;
				// >>> FSSA FIX (ported from geojobueno/mandyoc@bbaace4, branch sedimentation_parameters;
				//     see mandyocjll docs/bugs_mandyoc_cpp, items 7 and 8)
				// - rho_mean_bottom comes from dRho, which already holds the body force (-g*rho):
				//   the extra "*gravity" of the old line is removed.
				// - Kaus (2010) volume term per node: theta*dt*d(rho*g)/dz * dx*dz/4 = theta*dt*rho_mean_bottom*dx/4.
				//   Ke_veloc, VCe and VfMe are 4 times larger here (they omit the 1/4 Jacobian), so the
				//   consistent weight is dx_const, not dx_const/4 as in bbaace4 (that gives theta/4).
				// old: traction_bottom = theta_FSSA*dt_calor_sec*rho_mean_bottom*gravity*dx_const/2.0;
				traction_bottom = theta_FSSA*dt_calor_sec*rho_mean_bottom*dx_const;
				// <<< FSSA FIX

				Ke_veloc_final[1*9] += traction_bottom;
				Ke_veloc_final[3*9] += traction_bottom;

				Ke_veloc_final[5*9] += traction_bottom;
				Ke_veloc_final[7*9] += traction_bottom;

			}

			// >>> WINKLER: implicit part of the basal traction, -delta_rho*g*theta*dt*w, moved to the matrix.
			// Edge integral of N_I*N_J lumped on the two bottom nodes of the element (dx/2 each),
			// times the factor 4 of mandyoc's element matrices. Positions 1*9 and 3*9 are the w-w diagonal
			// entries of nodes 0 (ei,ek) and 1 (ei+1,ek).
			if (winkler_foundation==1 && ek==0){
				PetscReal k_winkler = WINKLER_FE_SCALE*(dx_const/2.0)*winkler_theta*winkler_delta_rho*gravity*dt_calor_sec;
				Ke_veloc_final[1*9] += k_winkler;
				Ke_veloc_final[3*9] += k_winkler;
			}
			// <<< WINKLER

			n=0;
			PetscInt nni = ei+1;
			if (periodic_boundary==1){
				if (nni==Nx-1) nni=Nx;
			}

			ind[n].i=ei  ; ind[n].j=ek  ; ind[n].c=0; n++;
			ind[n].i=ei  ; ind[n].j=ek  ; ind[n].c=1; n++;

			ind[n].i=nni; ind[n].j=ek  ; ind[n].c=0; n++;
			ind[n].i=nni; ind[n].j=ek  ; ind[n].c=1; n++;

			ind[n].i=ei  ; ind[n].j=ek+1; ind[n].c=0; n++;
			ind[n].i=ei  ; ind[n].j=ek+1; ind[n].c=1; n++;

			ind[n].i=nni; ind[n].j=ek+1; ind[n].c=0; n++;
			ind[n].i=nni; ind[n].j=ek+1; ind[n].c=1; n++;

			for (n=0;n<4;n++){
				g = 2*n;
				if (VVC[indr[n].j][indr[n].i].u==0){
					for (j=0;j<V_GT;j++) u[g*V_GT+j]=0.0;
				}
				else {
					for (j=0;j<V_GT;j++) u[g*V_GT+j]=Ke_veloc_final[g*V_GT+j];

				}

				g = 2*n+1;
				if (VVC[indr[n].j][indr[n].i].w==0){
					for (j=0;j<V_GT;j++) u[g*V_GT+j]=0.0;
				}
				else {
					for (j=0;j<V_GT;j++) u[g*V_GT+j]=Ke_veloc_final[g*V_GT+j];
				}

			}

			ierr = MatSetValuesStencil(A,V_GT,ind,V_GT,ind,u,ADD_VALUES);




			if (Verif_VG==0){
				indp[0].i=ei  ; indp[0].j=ek  ; indp[0].c=0;

				ierr = MatSetValuesStencil(AG,V_GT,ind,1,indp,VCe,ADD_VALUES);
			}


			//preconditioner construction
			for (n=0;n<V_GT;n++){
				pc[ek][ei].u+=VCe[n]*VCe[n]/Ke_veloc_final[n*V_GT+n];
			}
		}
	}

	ierr = MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);
	ierr = MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);

	MatGetDiagonal(A,Adiag);
	VecReciprocal(Adiag);
	MatDiagonalSet(VB,Adiag,INSERT_VALUES);


	if (Verif_VG==0){
		ierr = MatAssemblyBegin(AG,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);
		ierr = MatAssemblyEnd(AG,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);

		Verif_VG=1;
	}


	ierr = DMDAVecRestoreArray(veloc_da,local_Precon,&pc);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(veloc_da,local_Precon,ADD_VALUES,Precon);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(veloc_da,local_Precon,ADD_VALUES,Precon);CHKERRQ(ierr);



	ierr = DMDAVecRestoreArray(veloc_da,local_VC,&VVC);
	ierr = DMDAVecRestoreArray(temper_da,local_geoq,&qq);CHKERRQ(ierr);
	ierr = DMDAVecRestoreArray(temper_da,local_dRho,&rr);CHKERRQ(ierr);

	//printf("Visc_min = %lg, Visc_max = %lg\n",visc_aux_MIN,visc_aux_MAX);



	PetscFunctionReturn(0);
}

PetscErrorCode AssembleF_Veloc_2d(Vec F,DM veloc_da,DM drho_da,Vec FP){

	PetscScalar             **rr;
	Stokes2d					**ff,**ffp,**VV;

	Stokes2d					**pp;


	PetscInt               M,P;
	PetscErrorCode         ierr;

	PetscScalar				Vfe[V_GT],Vfe_P[V_GT],dr[T_NE];

	PetscInt               sex,sez,mx,mz;
	PetscInt               ei,ek;


	PetscFunctionBeginUser;
	ierr = DMDAGetInfo(veloc_da,0,&M,&P,NULL,0,0,0, 0,0,0,0,0,0);CHKERRQ(ierr);


	ierr = VecZeroEntries(local_V);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(veloc_da,Veloc,INSERT_VALUES,local_V);
	ierr = DMGlobalToLocalEnd(  veloc_da,Veloc,INSERT_VALUES,local_V);

	ierr = DMDAVecGetArray(veloc_da,local_V,&VV);CHKERRQ(ierr);



	/* get acces to the vector */

	ierr = VecZeroEntries(local_FV);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(veloc_da,local_FV,&ff);CHKERRQ(ierr);


	ierr = VecZeroEntries(local_FP);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(veloc_da,local_FP,&ffp);CHKERRQ(ierr);


	ierr = VecZeroEntries(local_dRho);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(drho_da,dRho,INSERT_VALUES,local_dRho);
	ierr = DMGlobalToLocalEnd(  drho_da,dRho,INSERT_VALUES,local_dRho);

	ierr = DMDAVecGetArray(drho_da,local_dRho,&rr);CHKERRQ(ierr);


	ierr = VecZeroEntries(local_P);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(veloc_da,Pressure,INSERT_VALUES,local_P);
	ierr = DMGlobalToLocalEnd(  veloc_da,Pressure,INSERT_VALUES,local_P);

	ierr = DMDAVecGetArray(veloc_da,local_P,&pp);CHKERRQ(ierr);


	Stokes2d					**VVC;

	ierr = VecZeroEntries(local_VC);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(veloc_da,Veloc_Cond,INSERT_VALUES,local_VC);
	ierr = DMGlobalToLocalEnd(  veloc_da,Veloc_Cond,INSERT_VALUES,local_VC);

	ierr = DMDAVecGetArray(veloc_da,local_VC,&VVC);CHKERRQ(ierr);
	//////






	PetscInt i,j,k,c,n,g;

	MatStencil indr[T_NE],ind[V_GT];

	ierr = DMDAGetElementCorners_2d(drho_da,&sex,&sez,&mx,&mz);CHKERRQ(ierr);

	PetscInt               sex1,sez1,mx1,mz1;

	ierr = DMDAGetElementCorners_2d(veloc_da,&sex1,&sez1,&mx1,&mz1);CHKERRQ(ierr);

	if ((sex-sex1!=0)||(sez-sez1!=0)||(mx-mx1!=0)||(mz-mz1!=0)){
		printf("%d %d %d %d\n",sex-sex1,sez-sez1,mx-mx1,mz-mz1);
		SETERRQ1(PETSC_COMM_WORLD,1,"Wrong partition (temper,velocity)\n",1);
	}

	// >>> WINKLER: reference pressure p0 = total weight / Lx, computed once from the body force used in
	// the solve (dRho = -g*rho, thermal expansion included), with the trapezoidal rule on the nodes.
	if (winkler_foundation==1 && winkler_p0_set==PETSC_FALSE){
		PetscInt wsx,wsz,wmx,wmz;
		ierr = DMDAGetCorners(drho_da,&wsx,&wsz,NULL,&wmx,&wmz,NULL);CHKERRQ(ierr);
		PetscReal weight_local = 0.0, weight_all = 0.0;
		for (PetscInt wk=wsz; wk<wsz+wmz; wk++){
			for (PetscInt wi=wsx; wi<wsx+wmx; wi++){
				PetscReal wx = (wi==0 || wi==Nx-1) ? dx_const/2.0 : dx_const;
				PetscReal wz = (wk==0 || wk==Nz-1) ? dz_const/2.0 : dz_const;
				weight_local += -rr[wk][wi]*wx*wz;
			}
		}
		MPI_Allreduce(&weight_local,&weight_all,1,MPIU_REAL,MPI_SUM,PETSC_COMM_WORLD);
		winkler_p0 = weight_all/Lx;
		winkler_p0_set = PETSC_TRUE;
		PetscPrintf(PETSC_COMM_WORLD,"Winkler foundation: p0 = %lg Pa (total weight / Lx)\n",winkler_p0);
	}
	// <<< WINKLER

	for (ek = sez; ek < sez+mz; ek++) {
		for (ei = sex; ei < sex+mx; ei++) {
			//montaKeThermal_simplif_2d(TCe, TKe, 0, 0);//modificar

			//for (c=0;c<T_NE*T_NE;c++) Ttotal_b[c] = TMe[c] - comp_alpha_thermal*dt_calor_sec*TCe[c];


			indr[0].i=ei  ; indr[0].j=ek  ;
			indr[1].i=ei+1; indr[1].j=ek  ;
			indr[2].i=ei  ; indr[2].j=ek+1;
			indr[3].i=ei+1; indr[3].j=ek+1;


			for (i=0;i<T_NE;i++) dr[i] = rr[indr[i].j][indr[i].i];


			for (i=0;i<V_GT;i++){
				Vfe[i] = 0.0;
				for (j=0;j<T_NE;j++){
					Vfe[i]+=VfMe[i*T_NE+j]*dr[j];
				}
				Vfe_P[i] = Vfe[i] - VCe[i]*pp[ek][ei].u;
			}

			// >>> WINKLER: explicit part of the basal traction, t_z = p0 - delta_rho*g*h^n (upward),
			// lumped on the two bottom nodes (dx/2 each) and times the factor 4 of the element matrices.
			// It goes into Vfe and Vfe_P before the fixed degrees of freedom are zeroed below.
			if (winkler_foundation==1 && ek==0){
				// with periodic_boundary the node Nx-1 is a copy of the node 0 (same w, so the same h), and the
				// forces assembled on it are moved to the node 0 below
				PetscInt i_right = (ei+1 < Nx) ? ei+1 : Nx-1;
				PetscReal t0 = winkler_p0 - winkler_delta_rho*gravity*winkler_h[ei];
				PetscReal t1 = winkler_p0 - winkler_delta_rho*gravity*winkler_h[i_right];
				Vfe[1]   += WINKLER_FE_SCALE*(dx_const/2.0)*t0;
				Vfe[3]   += WINKLER_FE_SCALE*(dx_const/2.0)*t1;
				Vfe_P[1] += WINKLER_FE_SCALE*(dx_const/2.0)*t0;
				Vfe_P[3] += WINKLER_FE_SCALE*(dx_const/2.0)*t1;
			}
			// <<< WINKLER

			n=0;
			ind[n].i=ei  ; ind[n].j=ek  ; ind[n].c=0; n++;
			ind[n].i=ei  ; ind[n].j=ek  ; ind[n].c=1; n++;

			ind[n].i=ei+1; ind[n].j=ek  ; ind[n].c=0; n++;
			ind[n].i=ei+1; ind[n].j=ek  ; ind[n].c=1; n++;

			ind[n].i=ei  ; ind[n].j=ek+1; ind[n].c=0; n++;
			ind[n].i=ei  ; ind[n].j=ek+1; ind[n].c=1; n++;

			ind[n].i=ei+1; ind[n].j=ek+1; ind[n].c=0; n++;
			ind[n].i=ei+1; ind[n].j=ek+1; ind[n].c=1; n++;




			for (n=0;n<4;n++){
				g = 2*n;
				if (VVC[indr[n].j][indr[n].i].u==0){
					Vfe[g]=0.0;
					Vfe_P[g]=0.0;
				}

				g = 2*n+1;
				if (VVC[indr[n].j][indr[n].i].w==0){
					Vfe[g]=0.0;
					Vfe_P[g]=0.0;
				}
			}


			for (c=0;c<V_GT;){
				ff[ind[c].j][ind[c].i].u += Vfe[c]; c++;
				ff[ind[c].j][ind[c].i].w += Vfe[c]; c++;
			}

			for (c=0;c<V_GT;){
				ffp[ind[c].j][ind[c].i].u += Vfe_P[c]; c++;
				ffp[ind[c].j][ind[c].i].w += Vfe_P[c]; c++;
			}


		}
	}


	PetscInt       sx,sz,mmx,mmz;

	ierr = DMDAGetCorners(veloc_da,&sx,&sz,NULL,&mmx,&mmz,NULL);CHKERRQ(ierr);

	for (k=sz; k<sz+mmz; k++) {
		for (i=sx; i<sx+mmx; i++) {
			if (periodic_boundary==1 && i==Nx-1) ;
			else {
			if (VVC[k][i].u==0){
				ffp[k][i].u=VV[k][i].u;
			}
			if (VVC[k][i].w==0){
				ffp[k][i].w=VV[k][i].w;
			}
			}
		}
	}


	ierr = DMDAVecRestoreArray(veloc_da,local_FV,&ff);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(veloc_da,local_FV,ADD_VALUES,F);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(veloc_da,local_FV,ADD_VALUES,F);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(veloc_da,local_FP,&ffp);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(veloc_da,local_FP,ADD_VALUES,FP);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(veloc_da,local_FP,ADD_VALUES,FP);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(drho_da,local_dRho,&rr);CHKERRQ(ierr);
	ierr = DMDAVecRestoreArray(veloc_da,local_P,&pp);CHKERRQ(ierr);
	ierr = DMDAVecRestoreArray(veloc_da,local_VC,&VVC);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(veloc_da,local_V,&VV);CHKERRQ(ierr);



	if (periodic_boundary==1){
		ierr = DMGlobalToLocalBegin(veloc_da,FP,INSERT_VALUES,local_FP);
		ierr = DMGlobalToLocalEnd(  veloc_da,FP,INSERT_VALUES,local_FP);
		ierr = DMDAVecGetArray(veloc_da,local_FP,&ffp);CHKERRQ(ierr);

		ierr = DMGlobalToLocalBegin(veloc_da,F,INSERT_VALUES,local_FV);
		ierr = DMGlobalToLocalEnd(  veloc_da,F,INSERT_VALUES,local_FV);
		ierr = DMDAVecGetArray(veloc_da,local_FV,&ff);CHKERRQ(ierr);

		for (k=sz; k<sz+mmz; k++) {
			for (i=sx; i<sx+mmx; i++) {
				if (i==0){
					ffp[k][i].u += ffp[k][i-1].u;
					ffp[k][i].w += ffp[k][i-1].w;

					ff[k][i].u += ff[k][i-1].u;
					ff[k][i].w += ff[k][i-1].w;

				}
			}
		}
		ierr = DMDAVecRestoreArray(veloc_da,local_FV,&ff);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(veloc_da,local_FV,INSERT_VALUES,F);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(veloc_da,local_FV,INSERT_VALUES,F);CHKERRQ(ierr);

		ierr = DMDAVecRestoreArray(veloc_da,local_FP,&ffp);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(veloc_da,local_FP,INSERT_VALUES,FP);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(veloc_da,local_FP,INSERT_VALUES,FP);CHKERRQ(ierr);

		ierr = DMGlobalToLocalBegin(veloc_da,FP,INSERT_VALUES,local_FP);
		ierr = DMGlobalToLocalEnd(  veloc_da,FP,INSERT_VALUES,local_FP);
		ierr = DMDAVecGetArray(veloc_da,local_FP,&ffp);CHKERRQ(ierr);

		ierr = DMGlobalToLocalBegin(veloc_da,F,INSERT_VALUES,local_FV);
		ierr = DMGlobalToLocalEnd(  veloc_da,F,INSERT_VALUES,local_FV);
		ierr = DMDAVecGetArray(veloc_da,local_FV,&ff);CHKERRQ(ierr);

		for (k=sz; k<sz+mmz; k++) {
			for (i=sx; i<sx+mmx; i++) {
				if (i==Nx-1){
					ffp[k][i].u = 0;
					ffp[k][i].w = 0;

					ff[k][i].u = 0;
					ff[k][i].w = 0;
				}
			}
		}
		ierr = DMDAVecRestoreArray(veloc_da,local_FV,&ff);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(veloc_da,local_FV,INSERT_VALUES,F);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(veloc_da,local_FV,INSERT_VALUES,F);CHKERRQ(ierr);

		ierr = DMDAVecRestoreArray(veloc_da,local_FP,&ffp);CHKERRQ(ierr);
		ierr = DMLocalToGlobalBegin(veloc_da,local_FP,INSERT_VALUES,FP);CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(veloc_da,local_FP,INSERT_VALUES,FP);CHKERRQ(ierr);
	}


	PetscFunctionReturn(0);
}

// >>> WINKLER: after the Stokes solution of a time step, h <- h + w*dt at the basal nodes.
// Every rank keeps the whole winkler_h array (Nx values in 2D, Nx*Ny in 3D, index i + j*Nx), so the
// increments are summed with MPI. (Name kept from the 2D version; it also handles 3D.)
PetscErrorCode update_winkler_displacement_2d(){
	PetscErrorCode ierr;
	PetscReal *dh_local, *dh_all;
	PetscInt n_basal = (dimensions==3) ? Nx*Ny : Nx;

	PetscFunctionBeginUser;
	if (winkler_foundation!=1 || winkler_h==NULL) PetscFunctionReturn(0);

	ierr = PetscCalloc1(n_basal,&dh_local);CHKERRQ(ierr);
	ierr = PetscCalloc1(n_basal,&dh_all);CHKERRQ(ierr);

	if (dimensions==3){
		Stokes3d ***VV;
		PetscInt sx,sy,sz,mmx,mmy,mmz;
		ierr = DMDAGetCorners(da_Veloc,&sx,&sy,&sz,&mmx,&mmy,&mmz);CHKERRQ(ierr);
		ierr = DMDAVecGetArrayRead(da_Veloc,Veloc_fut,&VV);CHKERRQ(ierr);
		if (sz==0){
			for (PetscInt j=sy; j<sy+mmy; j++)
				for (PetscInt i=sx; i<sx+mmx; i++) dh_local[i+j*Nx] = VV[0][j][i].w*dt_calor_sec;
		}
		ierr = DMDAVecRestoreArrayRead(da_Veloc,Veloc_fut,&VV);CHKERRQ(ierr);
	}
	else {
		Stokes2d **VV;
		PetscInt sx,sz,mmx,mmz;
		ierr = DMDAGetCorners(da_Veloc,&sx,&sz,NULL,&mmx,&mmz,NULL);CHKERRQ(ierr);
		ierr = DMDAVecGetArrayRead(da_Veloc,Veloc_fut,&VV);CHKERRQ(ierr);
		if (sz==0){
			for (PetscInt i=sx; i<sx+mmx; i++) dh_local[i] = VV[0][i].w*dt_calor_sec;
		}
		ierr = DMDAVecRestoreArrayRead(da_Veloc,Veloc_fut,&VV);CHKERRQ(ierr);
	}

	MPI_Allreduce(dh_local,dh_all,(PetscMPIInt)n_basal,MPIU_REAL,MPI_SUM,PETSC_COMM_WORLD);

	PetscReal h_min=1.0E50, h_max=-1.0E50, h_mean=0.0;
	for (PetscInt i=0; i<n_basal; i++){
		winkler_h[i] += dh_all[i];
		if (winkler_h[i]<h_min) h_min=winkler_h[i];
		if (winkler_h[i]>h_max) h_max=winkler_h[i];
		h_mean += winkler_h[i]/n_basal;
	}
	PetscPrintf(PETSC_COMM_WORLD,"Winkler foundation: basal displacement h min/mean/max = %lg / %lg / %lg m\n",h_min,h_mean,h_max);

	ierr = PetscFree(dh_local);CHKERRQ(ierr);
	ierr = PetscFree(dh_all);CHKERRQ(ierr);
	PetscFunctionReturn(0);
}
// <<< WINKLER

PetscErrorCode AssembleA_Veloc_3d(Mat A,Mat AG,DM veloc_da, DM temper_da){

	PetscErrorCode         ierr;

	PetscInt i,j,k;

	PetscInt               M,N,P;

	MatStencil indr[T_NE],ind1[1],ind[V_GT], indp[1];

	PetscScalar u[V_GT*V_GT],val_cond[1];

	Stokes3d					***pc;

	PetscFunctionBeginUser;

	ierr = VecZeroEntries(local_Precon);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(veloc_da,local_Precon,&pc);CHKERRQ(ierr);

	/////
	Stokes3d					***VVC;
	//Vec						local_VC;

	ierr = VecZeroEntries(local_VC);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(veloc_da,Veloc_Cond,INSERT_VALUES,local_VC);
	ierr = DMGlobalToLocalEnd(  veloc_da,Veloc_Cond,INSERT_VALUES,local_VC);

	ierr = DMDAVecGetArray(veloc_da,local_VC,&VVC);CHKERRQ(ierr);
	//////

	PetscInt       sx,sy,sz,mmx,mmy,mmz;

	ierr = DMDAGetCorners(veloc_da,&sx,&sy,&sz,&mmx,&mmy,&mmz);CHKERRQ(ierr);

	ierr = DMDAGetInfo(veloc_da,0,&M,&N,&P,0,0,0, 0,0,0,0,0,0);CHKERRQ(ierr);

	for (k=sz; k<sz+mmz; k++) {
		for (j=sy; j<sy+mmy; j++) {
			for (i=sx; i<sx+mmx; i++) {

				ind1[0].i = i; ind1[0].j = j; ind1[0].k = k; ind1[0].c = 0;
				val_cond[0] = 1.0-VVC[k][j][i].u;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind1,val_cond,ADD_VALUES);

				ind1[0].i = i; ind1[0].j = j; ind1[0].k = k; ind1[0].c = 1;
				val_cond[0] = 1.0-VVC[k][j][i].v;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind1,val_cond,ADD_VALUES);

				ind1[0].i = i; ind1[0].j = j; ind1[0].k = k; ind1[0].c = 2;
				val_cond[0] = 1.0-VVC[k][j][i].w;
				ierr = MatSetValuesStencil(A,1,ind1,1,ind1,val_cond,ADD_VALUES);


			}
		}
	}

	int n,g;

	PetscInt               sex,sey,sez,mx,my,mz;
	PetscInt               ei,ej,ek;

	ierr = DMDAGetElementCorners_3d(veloc_da,&sex,&sey,&sez,&mx,&my,&mz);CHKERRQ(ierr);

	//////////






	PetscScalar             ***qq;

	ierr = VecZeroEntries(local_geoq);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(temper_da,geoq,INSERT_VALUES,local_geoq);
	ierr = DMGlobalToLocalEnd(  temper_da,geoq,INSERT_VALUES,local_geoq);

	ierr = DMDAVecGetArray(temper_da,local_geoq,&qq);CHKERRQ(ierr);


	PetscScalar 			***rr;

	ierr = VecZeroEntries(local_dRho);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(temper_da,dRho,INSERT_VALUES,local_dRho);
	ierr = DMGlobalToLocalEnd(  temper_da,dRho,INSERT_VALUES,local_dRho);

	ierr = DMDAVecGetArray(temper_da,local_dRho,&rr);CHKERRQ(ierr);

	PetscReal sumRho;
	VecSum(dRho,&sumRho);
	//PetscPrintf(PETSC_COMM_WORLD,"Rho sum = %lf\n\n\n",sumRho);



	PetscReal volume = dx_const*dy_const*dz_const;


	PetscReal geoq_ele[T_NE], rho_ele[T_NE];

	visc_aux_MAX = 1.0E5;
	visc_aux_MIN = 1.0E50;

	e2_aux_MAX = 0.0;
	e2_aux_MIN = 1.0E50;


	PetscReal rho_mean_bottom;
	PetscReal traction_bottom;

	PetscReal theta_FSSA = 0.5;


	for (ek = sez; ek < sez+mz; ek++) {
		for (ej = sey; ej < sey+my; ej++) {
			for (ei = sex; ei < sex+mx; ei++) {


				indr[0].i=ei  ; indr[0].j=ej  ; indr[0].k=ek  ;
				indr[1].i=ei+1; indr[1].j=ej  ; indr[1].k=ek  ;
				indr[2].i=ei  ; indr[2].j=ej+1; indr[2].k=ek  ;
				indr[3].i=ei+1; indr[3].j=ej+1; indr[3].k=ek  ;
				indr[4].i=ei  ; indr[4].j=ej  ; indr[4].k=ek+1;
				indr[5].i=ei+1; indr[5].j=ej  ; indr[5].k=ek+1;
				indr[6].i=ei  ; indr[6].j=ej+1; indr[6].k=ek+1;
				indr[7].i=ei+1; indr[7].j=ej+1; indr[7].k=ek+1;

				for (i=0;i<T_NE;i++) geoq_ele[i]=qq[indr[i].k][indr[i].j][indr[i].i];


				montaKeVeloc_simplif_3d(Ke_veloc,Ke_veloc_general,geoq_ele);


				//stabilization algorithm for geodynamic numerical simulations with free surface (Kaus, 2010)

				if (free_surface_stab==1){
					for (i=0;i<T_NE;i++) rho_ele[i]=rr[indr[i].k][indr[i].j][indr[i].i];

					rho_mean_bottom = (-rho_ele[0] - rho_ele[1] - rho_ele[2] - rho_ele[3])/4.0;
					rho_mean_bottom+= (+rho_ele[4] + rho_ele[5] + rho_ele[6] + rho_ele[7])/4.0;
					traction_bottom = theta_FSSA*dt_calor_sec*rho_mean_bottom*gravity*dx_const*dy_const/4.0;//!!!

					Ke_veloc_final[ 2*25] += traction_bottom;///!!!
					Ke_veloc_final[ 5*25] += traction_bottom;///!!!

					Ke_veloc_final[ 8*25] += traction_bottom;///!!!
					Ke_veloc_final[11*25] += traction_bottom;///!!!

					Ke_veloc_final[14*25] += traction_bottom;///!!!
					Ke_veloc_final[17*25] += traction_bottom;///!!!

					Ke_veloc_final[20*25] += traction_bottom;///!!!
					Ke_veloc_final[23*25] += traction_bottom;///!!!

				}

				for (i=0;i<V_GT*V_GT;i++) Ke_veloc_final[i]=Ke_veloc[i]*volume;

				// >>> WINKLER: implicit part of the basal traction in 3D, after Ke_veloc_final is filled (the FSSA
				// term above is written before and lost, bug 29). Face integral of N_I*N_J lumped on the four
				// bottom nodes (dx*dy/4 each), times the factor 8 of the 3D element matrices. The w-w diagonal
				// entries of the nodes 0-3 are (3n+2)*(V_GT+1).
				if (winkler_foundation==1 && ek==0){
					PetscReal k_winkler = WINKLER_FE_SCALE_3D*(dx_const*dy_const/4.0)*winkler_theta*winkler_delta_rho*gravity*dt_calor_sec;
					for (n=0;n<4;n++) Ke_veloc_final[(3*n+2)*(V_GT+1)] += k_winkler;
				}
				// <<< WINKLER

				n=0;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=0; n++;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=1; n++;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=2; n++;

				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=0; n++;
				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=1; n++;
				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=2; n++;

				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=0; n++;
				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=1; n++;
				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=2; n++;

				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=0; n++;
				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=1; n++;
				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=2; n++;

				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=0; n++;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=1; n++;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=2; n++;

				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=0; n++;
				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=1; n++;
				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=2; n++;

				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=0; n++;
				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=1; n++;
				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=2; n++;

				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=0; n++;
				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=1; n++;
				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=2; n++;


				for (n=0;n<8;n++){
					g = 3*n;
					if (VVC[indr[n].k][indr[n].j][indr[n].i].u==0){
						for (j=0;j<V_GT;j++) u[g*V_GT+j]=0.0;
					}
					else {
						for (j=0;j<V_GT;j++) u[g*V_GT+j]=Ke_veloc_final[g*V_GT+j];

					}

					g = 3*n+1;
					if (VVC[indr[n].k][indr[n].j][indr[n].i].v==0){
						for (j=0;j<V_GT;j++) u[g*V_GT+j]=0.0;
					}
					else {
						for (j=0;j<V_GT;j++) u[g*V_GT+j]=Ke_veloc_final[g*V_GT+j];
					}

					g = 3*n+2;
					if (VVC[indr[n].k][indr[n].j][indr[n].i].w==0){
						for (j=0;j<V_GT;j++) u[g*V_GT+j]=0.0;
					}
					else {
						for (j=0;j<V_GT;j++) u[g*V_GT+j]=Ke_veloc_final[g*V_GT+j];
					}

				}

				ierr = MatSetValuesStencil(A,V_GT,ind,V_GT,ind,u,ADD_VALUES);




				if (Verif_VG==0){
					indp[0].i=ei  ; indp[0].j=ej  ; indp[0].k=ek  ; indp[0].c=0;

					ierr = MatSetValuesStencil(AG,V_GT,ind,1,indp,VCe,ADD_VALUES);
				}


				//preconditioner construction
				for (n=0;n<V_GT;n++){
					pc[ek][ej][ei].u+=VCe[n]*VCe[n]/Ke_veloc_final[n*V_GT+n];
				}


			}
		}
	}

	ierr = MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);
	ierr = MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);

	MatGetDiagonal(A,Adiag);
	VecReciprocal(Adiag);
	MatDiagonalSet(VB,Adiag,INSERT_VALUES);


	if (Verif_VG==0){
		ierr = MatAssemblyBegin(AG,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);
		ierr = MatAssemblyEnd(AG,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);

		Verif_VG=1;
	}

	//ierr = DMDAVecRestoreArray(da_Veloc,local_V,&VV);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(veloc_da,local_Precon,&pc);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(veloc_da,local_Precon,ADD_VALUES,Precon);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(veloc_da,local_Precon,ADD_VALUES,Precon);CHKERRQ(ierr);



	ierr = DMDAVecRestoreArray(veloc_da,local_VC,&VVC);
	//ierr = DMDAVecRestoreArray(temper_da,local_Temper,&tt);CHKERRQ(ierr);
	ierr = DMDAVecRestoreArray(temper_da,local_geoq,&qq);CHKERRQ(ierr);
	ierr = DMDAVecRestoreArray(temper_da,local_dRho,&rr);CHKERRQ(ierr);
	//ierr = DMDAVecRestoreArray(temper_da,local_geoq_strain,&qq_strain);CHKERRQ(ierr);

	//printf("Visc_min = %lg, Visc_max = %lg\n",visc_aux_MIN,visc_aux_MAX);

	//printf("e2_min = %lg, e2_max = %lg\n",e2_aux_MIN,e2_aux_MAX);

	PetscFunctionReturn(0);
}

PetscErrorCode AssembleF_Veloc_3d(Vec F,DM veloc_da,DM drho_da,Vec FP){

	PetscScalar             ***rr;
	Stokes3d					***ff,***ffp,***VV;

	Stokes3d					***pp;


	PetscInt               M,N,P;
	PetscErrorCode         ierr;

	PetscScalar				Vfe[V_GT],Vfe_P[V_GT],dr[T_NE];

	PetscInt               sex,sey,sez,mx,my,mz;
	PetscInt               ei,ej,ek;


	PetscFunctionBeginUser;
	ierr = DMDAGetInfo(veloc_da,0,&M,&N,&P,0,0,0, 0,0,0,0,0,0);CHKERRQ(ierr);


	ierr = VecZeroEntries(local_V);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(veloc_da,Veloc,INSERT_VALUES,local_V);
	ierr = DMGlobalToLocalEnd(  veloc_da,Veloc,INSERT_VALUES,local_V);

	ierr = DMDAVecGetArray(veloc_da,local_V,&VV);CHKERRQ(ierr);



	/* get acces to the vector */

	ierr = VecZeroEntries(local_FV);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(veloc_da,local_FV,&ff);CHKERRQ(ierr);


	ierr = VecZeroEntries(local_FP);CHKERRQ(ierr);
	ierr = DMDAVecGetArray(veloc_da,local_FP,&ffp);CHKERRQ(ierr);

	/////



	ierr = VecZeroEntries(local_dRho);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(drho_da,dRho,INSERT_VALUES,local_dRho);
	ierr = DMGlobalToLocalEnd(  drho_da,dRho,INSERT_VALUES,local_dRho);

	ierr = DMDAVecGetArray(drho_da,local_dRho,&rr);CHKERRQ(ierr);


	/////

	ierr = VecZeroEntries(local_P);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(veloc_da,Pressure,INSERT_VALUES,local_P);
	ierr = DMGlobalToLocalEnd(  veloc_da,Pressure,INSERT_VALUES,local_P);

	ierr = DMDAVecGetArray(veloc_da,local_P,&pp);CHKERRQ(ierr);

	/////
	Stokes3d					***VVC;
	//Vec						local_VC;

	ierr = VecZeroEntries(local_VC);CHKERRQ(ierr);

	ierr = DMGlobalToLocalBegin(veloc_da,Veloc_Cond,INSERT_VALUES,local_VC);
	ierr = DMGlobalToLocalEnd(  veloc_da,Veloc_Cond,INSERT_VALUES,local_VC);

	ierr = DMDAVecGetArray(veloc_da,local_VC,&VVC);CHKERRQ(ierr);
	//////






	PetscInt i,j,k,c,n,g;

	MatStencil indr[T_NE],ind[V_GT];

	ierr = DMDAGetElementCorners_3d(drho_da,&sex,&sey,&sez,&mx,&my,&mz);CHKERRQ(ierr);

	PetscInt               sex1,sey1,sez1,mx1,my1,mz1;

	ierr = DMDAGetElementCorners_3d(veloc_da,&sex1,&sey1,&sez1,&mx1,&my1,&mz1);CHKERRQ(ierr);

	if ((sex-sex1!=0)||(sey-sey1!=0)||(sez-sez1!=0)||(mx-mx1!=0)||(my-my1!=0)||(mz-mz1!=0)){
		printf("%d %d %d %d %d %d\n",sex-sex1,sey-sey1,sez-sez1,mx-mx1,my-my1,mz-mz1);
		SETERRQ1(PETSC_COMM_WORLD,1,"Wrong partition (temper,velocity)\n",1);
	}

	// >>> WINKLER: p0 = total weight / (Lx*Ly), computed once from dRho with the trapezoidal rule on the nodes
	if (winkler_foundation==1 && winkler_p0_set==PETSC_FALSE){
		PetscInt wsx,wsy,wsz,wmx,wmy,wmz;
		ierr = DMDAGetCorners(drho_da,&wsx,&wsy,&wsz,&wmx,&wmy,&wmz);CHKERRQ(ierr);
		PetscReal weight_local = 0.0, weight_all = 0.0;
		for (PetscInt wk=wsz; wk<wsz+wmz; wk++){
			for (PetscInt wj=wsy; wj<wsy+wmy; wj++){
				for (PetscInt wi=wsx; wi<wsx+wmx; wi++){
					PetscReal wx = (wi==0 || wi==Nx-1) ? dx_const/2.0 : dx_const;
					PetscReal wy = (wj==0 || wj==Ny-1) ? dy_const/2.0 : dy_const;
					PetscReal wz = (wk==0 || wk==Nz-1) ? dz_const/2.0 : dz_const;
					weight_local += -rr[wk][wj][wi]*wx*wy*wz;
				}
			}
		}
		MPI_Allreduce(&weight_local,&weight_all,1,MPIU_REAL,MPI_SUM,PETSC_COMM_WORLD);
		winkler_p0 = weight_all/(Lx*Ly);
		winkler_p0_set = PETSC_TRUE;
		PetscPrintf(PETSC_COMM_WORLD,"Winkler foundation: p0 = %lg Pa (total weight / (Lx*Ly))\n",winkler_p0);
	}
	// <<< WINKLER

	for (ek = sez; ek < sez+mz; ek++) {
		for (ej = sey; ej < sey+my; ej++) {
			for (ei = sex; ei < sex+mx; ei++) {
				//montaKeThermal_simplif_3d(TCe, TKe, 0, 0);//modificar

				//for (c=0;c<T_NE*T_NE;c++) Ttotal_b[c] = TMe[c] - comp_alpha_thermal*dt_calor_sec*TCe[c];


				indr[0].i=ei  ; indr[0].j=ej  ; indr[0].k=ek  ;
				indr[1].i=ei+1; indr[1].j=ej  ; indr[1].k=ek  ;
				indr[2].i=ei  ; indr[2].j=ej+1; indr[2].k=ek  ;
				indr[3].i=ei+1; indr[3].j=ej+1; indr[3].k=ek  ;
				indr[4].i=ei  ; indr[4].j=ej  ; indr[4].k=ek+1;
				indr[5].i=ei+1; indr[5].j=ej  ; indr[5].k=ek+1;
				indr[6].i=ei  ; indr[6].j=ej+1; indr[6].k=ek+1;
				indr[7].i=ei+1; indr[7].j=ej+1; indr[7].k=ek+1;



				for (i=0;i<T_NE;i++) dr[i] = rr[indr[i].k][indr[i].j][indr[i].i];


				for (i=0;i<V_GT;i++){
					Vfe[i] = 0.0;
					for (j=0;j<T_NE;j++){
						Vfe[i]+=VfMe[i*T_NE+j]*dr[j];
					}
					Vfe_P[i] = Vfe[i] - VCe[i]*pp[ek][ej][ei].u;
				}

				// >>> WINKLER: explicit part of the basal traction in 3D, t_z = p0 - delta_rho*g*h^n, lumped on the
				// four bottom nodes (dx*dy/4 each), times the factor 8; w of the node n is at 3n+2.
				// h of the node (i, j) is winkler_h[i + j*Nx].
				if (winkler_foundation==1 && ek==0){
					for (n=0;n<4;n++){
						PetscReal t = winkler_p0 - winkler_delta_rho*gravity*winkler_h[indr[n].i + indr[n].j*Nx];
						Vfe[3*n+2]   += WINKLER_FE_SCALE_3D*(dx_const*dy_const/4.0)*t;
						Vfe_P[3*n+2] += WINKLER_FE_SCALE_3D*(dx_const*dy_const/4.0)*t;
					}
				}
				// <<< WINKLER

				n=0;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=0; n++;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=1; n++;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=2; n++;

				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=0; n++;
				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=1; n++;
				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek  ; ind[n].c=2; n++;

				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=0; n++;
				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=1; n++;
				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=2; n++;

				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=0; n++;
				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=1; n++;
				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek  ; ind[n].c=2; n++;

				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=0; n++;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=1; n++;
				ind[n].i=ei  ; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=2; n++;

				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=0; n++;
				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=1; n++;
				ind[n].i=ei+1; ind[n].j=ej  ; ind[n].k=ek+1; ind[n].c=2; n++;

				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=0; n++;
				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=1; n++;
				ind[n].i=ei  ; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=2; n++;

				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=0; n++;
				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=1; n++;
				ind[n].i=ei+1; ind[n].j=ej+1; ind[n].k=ek+1; ind[n].c=2; n++;



				for (n=0;n<8;n++){
					g = 3*n;
					if (VVC[indr[n].k][indr[n].j][indr[n].i].u==0){
						Vfe[g]=0.0;
						Vfe_P[g]=0.0;
					}

					g = 3*n+1;
					if (VVC[indr[n].k][indr[n].j][indr[n].i].v==0){
						Vfe[g]=0.0;
						Vfe_P[g]=0.0;
					}

					g = 3*n+2;
					if (VVC[indr[n].k][indr[n].j][indr[n].i].w==0){
						Vfe[g]=0.0;
						Vfe_P[g]=0.0;
					}
				}


				for (c=0;c<V_GT;){
					ff[ind[c].k][ind[c].j][ind[c].i].u += Vfe[c]; c++;
					ff[ind[c].k][ind[c].j][ind[c].i].v += Vfe[c]; c++;
					ff[ind[c].k][ind[c].j][ind[c].i].w += Vfe[c]; c++;
				}

				for (c=0;c<V_GT;){
					ffp[ind[c].k][ind[c].j][ind[c].i].u += Vfe_P[c]; c++;
					ffp[ind[c].k][ind[c].j][ind[c].i].v += Vfe_P[c]; c++;
					ffp[ind[c].k][ind[c].j][ind[c].i].w += Vfe_P[c]; c++;
				}


				/*
				for (c=0;c<T_NE;c++){
					T_vec_aux_ele_final[c]=dt_calor_sec*TFe[c];
					for (j=0;j<T_NE;j++){
						T_vec_aux_ele_final[c]+=tt[ind[j].k][ind[j].j][ind[j].i]*Ttotal_b[c*T_NE+j];
					}
				}

				for (i=0;i<8;i++){
					if (ind[i].k==0 || ind[i].k==P-1){
						T_vec_aux_ele_final[i]=0.0;
					}
				}

				for (c=0;c<T_NE;c++){
					ff[ind[c].k][ind[c].j][ind[c].i] += T_vec_aux_ele_final[c];
				}
				 */
			}
		}
	}


	PetscInt       sx,sy,sz,mmx,mmy,mmz;

	ierr = DMDAGetCorners(veloc_da,&sx,&sy,&sz,&mmx,&mmy,&mmz);CHKERRQ(ierr);

	for (k=sz; k<sz+mmz; k++) {
		for (j=sy; j<sy+mmy; j++) {
			for (i=sx; i<sx+mmx; i++) {
				if (VVC[k][j][i].u==0){
					ffp[k][j][i].u=VV[k][j][i].u;
				}
				if (VVC[k][j][i].v==0){
					ffp[k][j][i].v=VV[k][j][i].v;
				}
				if (VVC[k][j][i].w==0){
					ffp[k][j][i].w=VV[k][j][i].w;
				}
			}
		}
	}


	ierr = DMDAVecRestoreArray(veloc_da,local_FV,&ff);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(veloc_da,local_FV,ADD_VALUES,F);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(veloc_da,local_FV,ADD_VALUES,F);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(veloc_da,local_FP,&ffp);CHKERRQ(ierr);
	ierr = DMLocalToGlobalBegin(veloc_da,local_FP,ADD_VALUES,FP);CHKERRQ(ierr);
	ierr = DMLocalToGlobalEnd(veloc_da,local_FP,ADD_VALUES,FP);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(drho_da,local_dRho,&rr);CHKERRQ(ierr);
	ierr = DMDAVecRestoreArray(veloc_da,local_P,&pp);CHKERRQ(ierr);
	ierr = DMDAVecRestoreArray(veloc_da,local_VC,&VVC);CHKERRQ(ierr);

	ierr = DMDAVecRestoreArray(veloc_da,local_V,&VV);CHKERRQ(ierr);

	//printf("passou...\n");

	/*char nome[100];
	PetscViewer viewer;
	sprintf(nome,"F_veloc.txt");

	PetscViewerASCIIOpen(PETSC_COMM_WORLD,nome,&viewer);
	VecView(F,viewer);
	PetscViewerDestroy(&viewer);*/

	PetscFunctionReturn(0);
}

PetscErrorCode Init_Veloc(int dimensions) {


	PetscErrorCode         ierr;

	PetscMPIInt rank;
	ierr = MPI_Comm_rank(PETSC_COMM_WORLD,&rank);CHKERRQ(ierr);



	PetscInt ix[1];
	PetscScalar y[1];

	PetscInt low,high;

	PetscInt t;

	PetscFunctionBeginUser;


	if (veloc_extern == 1) {
		char s1[100],s2[100];

		sprintf(s1,"input_velocity_%d.txt",i_veloc);
		sprintf(s2,"veloc_init.bin");

		PetscPrintf(PETSC_COMM_WORLD,"Reading %s\n",s1);

		if (rank==0){
			ierr = ascii2bin(s1,s2); CHKERRQ(ierr);
		}
		MPI_Barrier(PETSC_COMM_WORLD);


		PetscInt size0;
		PetscViewer    viewer;

		VecGetSize(Veloc,&size0);


		Vec Fprov;


		PetscViewerBinaryOpen(PETSC_COMM_WORLD,s2,FILE_MODE_READ,&viewer);
		VecCreate(PETSC_COMM_WORLD,&Fprov);
		VecLoad(Fprov,viewer);
		PetscViewerDestroy(&viewer);


		VecGetOwnershipRange(Fprov,&low,&high);



		Vec FN;

		DMDACreateNaturalVector(da_Veloc,&FN);


		for (t=low;t<high;t++){
			ix[0] = t;
			VecGetValues(Fprov,1,ix,y);
			VecSetValue(FN,t,y[0], INSERT_VALUES);
		}

		VecAssemblyBegin(FN);
		VecAssemblyEnd(FN);

		DMDANaturalToGlobalBegin(da_Veloc,FN,INSERT_VALUES,Veloc);
		DMDANaturalToGlobalEnd(da_Veloc,FN,INSERT_VALUES,Veloc);

		ierr = VecDestroy(&FN);CHKERRQ(ierr);
		ierr = VecDestroy(&Fprov);CHKERRQ(ierr);



		PetscBarrier(NULL);

		VecAssemblyBegin(Veloc);
		VecAssemblyEnd(Veloc);

		VecScale(Veloc,1./veloc0_scaled);

		i_veloc++;
	}
	else {
		Stokes2d **VV2d;
		Stokes3d ***VV3d;
		PetscInt sx, sy, sz, mmx, mmy, mmz;
		PetscInt M, N, P;

		ierr = VecZeroEntries(local_V);CHKERRQ(ierr);

		if (dimensions == 2) {
			ierr = DMDAVecGetArray(da_Veloc,local_V,&VV2d); CHKERRQ(ierr);
			ierr = DMDAGetCorners(da_Veloc,&sx,&sz,NULL,&mmx,&mmz,NULL); CHKERRQ(ierr);
			ierr = DMDAGetInfo(da_Veloc,0,&M,&P,NULL,0,0,0, 0,0,0,0,0,0); CHKERRQ(ierr);
			ierr = DMDAVecRestoreArray(da_Veloc,local_V,&VV2d); CHKERRQ(ierr);
		} else {
			ierr = DMDAVecGetArray(da_Veloc, local_V, &VV3d); CHKERRQ(ierr);
			ierr = DMDAGetCorners(da_Veloc, &sx, &sy, &sz, &mmx, &mmy, &mmz); CHKERRQ(ierr);
			ierr = DMDAGetInfo(da_Veloc, 0, &M, &N, &P, 0, 0, 0,  0, 0, 0, 0, 0, 0); CHKERRQ(ierr);
			ierr = DMDAVecRestoreArray(da_Veloc, local_V, &VV3d); CHKERRQ(ierr);
		}

		ierr = DMLocalToGlobalBegin(da_Veloc, local_V, INSERT_VALUES, Veloc); CHKERRQ(ierr);
		ierr = DMLocalToGlobalEnd(da_Veloc, local_V, INSERT_VALUES, Veloc); CHKERRQ(ierr);
	}

	VecCopy(Veloc, Veloc_fut);
	VecCopy(Veloc, Veloc_0);

	// >>> WINKLER: the vertical velocity of the basal nodes is now free. solve_veloc adds Veloc_0 to every
	// degree of freedom (VecAXPY after masking with Veloc_Cond), so a basal w coming from the velocity file
	// would be added to the solution at each solve: zero it in Veloc, Veloc_fut and Veloc_0.
	if (winkler_foundation==1 && dimensions==2){
		PetscInt sx,sz,mmx,mmz;
		Stokes2d **V0,**V1,**V2;
		ierr = DMDAGetCorners(da_Veloc,&sx,&sz,NULL,&mmx,&mmz,NULL);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Veloc,Veloc,&V0);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Veloc,Veloc_fut,&V1);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Veloc,Veloc_0,&V2);CHKERRQ(ierr);
		if (sz==0){
			for (PetscInt i=sx; i<sx+mmx; i++){ V0[0][i].w = 0.0; V1[0][i].w = 0.0; V2[0][i].w = 0.0; }
		}
		ierr = DMDAVecRestoreArray(da_Veloc,Veloc,&V0);CHKERRQ(ierr);
		ierr = DMDAVecRestoreArray(da_Veloc,Veloc_fut,&V1);CHKERRQ(ierr);
		ierr = DMDAVecRestoreArray(da_Veloc,Veloc_0,&V2);CHKERRQ(ierr);

		ierr = PetscCalloc1(Nx,&winkler_h);CHKERRQ(ierr);
	}
	if (winkler_foundation==1 && dimensions==3){
		PetscInt sx,sy,sz,mmx,mmy,mmz;
		Stokes3d ***V0,***V1,***V2;
		ierr = DMDAGetCorners(da_Veloc,&sx,&sy,&sz,&mmx,&mmy,&mmz);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Veloc,Veloc,&V0);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Veloc,Veloc_fut,&V1);CHKERRQ(ierr);
		ierr = DMDAVecGetArray(da_Veloc,Veloc_0,&V2);CHKERRQ(ierr);
		if (sz==0){
			for (PetscInt j=sy; j<sy+mmy; j++)
				for (PetscInt i=sx; i<sx+mmx; i++){ V0[0][j][i].w = 0.0; V1[0][j][i].w = 0.0; V2[0][j][i].w = 0.0; }
		}
		ierr = DMDAVecRestoreArray(da_Veloc,Veloc,&V0);CHKERRQ(ierr);
		ierr = DMDAVecRestoreArray(da_Veloc,Veloc_fut,&V1);CHKERRQ(ierr);
		ierr = DMDAVecRestoreArray(da_Veloc,Veloc_0,&V2);CHKERRQ(ierr);

		ierr = PetscCalloc1(Nx*Ny,&winkler_h);CHKERRQ(ierr);
	}
	// <<< WINKLER

	write_veloc(-1, binary_output);
	write_veloc_cond(-1, binary_output);

	PetscFunctionReturn(0);
}
