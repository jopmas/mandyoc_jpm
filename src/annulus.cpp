// Annulus geometry (geometry = annulus): 2D ring or ring segment in polar coordinates (the cylindrical annulus;
// the spherical annulus of Hernlund and Tackley, 2008, is not implemented), with finite elements, as StagYY does
// for the whole mantle in 2D (Tackley, 2008).
//
// The mesh stays the logical, uniform mesh of Mandyoc: x is the arc length at the outer radius (0 to Lx) and z is
// the radius minus the outer radius (-depth to 0). The two velocity components of a node are the tangential (u,
// along increasing x) and the radial (w, outward) ones. The elements are bilinear in (theta, r), so in the matrices:
//   - the x derivatives are (1/r) d/dtheta = (R_outer/r) d/dx and the area is r dtheta dr = (r/R_outer) dx dz;
//   - the strain rate has the curvature terms of the polar coordinates: e_tt = du/(r dtheta) + w/r, e_rr = dw/dr,
//     2 e_rt = dw/(r dtheta) + du/dr - u/r, and the divergence the term w/r;
//   - the body force (gravity) is radial, along w.
// A rigid rotation (u = omega*r, w = 0) has no strain, and a free slip boundary (w = 0) has no normal flow along
// the whole edge. The matrices do not depend on the angle, only on the radius: one set per row of elements (ek).
// The particles keep logical coordinates: dx/dt = (R_outer/r) u and dz/dt = w.
//
// The matrices follow the conventions of the Cartesian ones of Mandyoc (montaKeVeloc_general_2d, montaCeVeloc2d,
// montafeVeloc2d, montaKeThermal_general_2d), including the factor 4 of the Jacobian that they leave out.

#include <petscksp.h>
#include <petscdmda.h>

extern int dimensions;
extern long Nx, Nz;
extern double Lx, depth;
extern double dx_const, dz_const;
extern long V_NE, V_GN, V_GT, T_NE, GaussQuad;
extern double r06, r8p9, r5p9;
extern double c_heat_capacity;
extern PetscReal *v_vec_aux_ele;
extern PetscReal advection_scaled;
extern PetscReal diffusion_scaled;
extern PetscReal h0_scaled;

extern PetscInt geometry_annulus;
extern PetscReal outer_radius;
extern PetscInt remove_net_rotation;
extern int bcv_top_slip, bcv_bot_slip;

typedef struct {
	PetscScalar u;
	PetscScalar w;
} Stokes2d;

// matrices of each row of elements
static PetscReal *annulus_KeG = NULL;    // [ek][point][V_GT*V_GT], as Ke_veloc_general
static PetscReal *annulus_VCe = NULL;    // [ek][V_GT], as VCe
static PetscReal *annulus_VfMe = NULL;   // [ek][V_GT*V_NE], as VfMe
static PetscReal *annulus_TKe = NULL;    // [ek][T_NE*T_NE], as TKe
static PetscReal *annulus_TMe = NULL;    // [ek][T_NE*T_NE], as TMe
static PetscReal *annulus_TFe = NULL;    // [ek][T_NE], as TFe
static PetscReal *annulus_NT = NULL;     // [ek][point*T_NE + node], as NT
static PetscReal *annulus_NT_x = NULL;   // (1/r) dN/dtheta
static PetscReal *annulus_NT_z = NULL;   // dN/dr
static PetscReal *annulus_area = NULL;   // [ek][point]: r/R_outer

PetscReal annulus_metric_x(PetscReal z)
{
	return geometry_annulus ? outer_radius/(outer_radius + z) : 1.0;
}

PetscReal annulus_inverse_radius(PetscReal z)
{
	return geometry_annulus ? 1.0/(outer_radius + z) : 0.0;
}

// Full ring (360 degrees): periodic in x
PetscInt annulus_full()
{
	return geometry_annulus && PetscAbsReal(Lx/outer_radius - 2.0*PETSC_PI) < 1.0E-9*2.0*PETSC_PI;
}

// Full ring with free slip at the top and at the bottom: the rigid rotation is removed (see remove_net_rotation_2d)
PetscInt annulus_rotation_pinned()
{
	return annulus_full() && bcv_top_slip == 0 && bcv_bot_slip == 0;
}

// Physical length in x of the elements of the row ek (arc length at the middle of the row)
PetscReal annulus_arc_dx(PetscInt ek)
{
	PetscReal z = -depth + (ek + 0.5)*dz_const;
	return dx_const/annulus_metric_x(z);
}

PetscReal *annulus_Ke_general(PetscInt ek) {return annulus_KeG + ek*GaussQuad*V_GT*V_GT;}
PetscReal *annulus_Ce(PetscInt ek) {return annulus_VCe + ek*V_GT;}
PetscReal *annulus_fMe(PetscInt ek) {return annulus_VfMe + ek*V_GT*V_NE;}
PetscReal *annulus_TK(PetscInt ek) {return annulus_TKe + ek*T_NE*T_NE;}
PetscReal *annulus_TM(PetscInt ek) {return annulus_TMe + ek*T_NE*T_NE;}
PetscReal *annulus_TF(PetscInt ek) {return annulus_TFe + ek*T_NE;}

PetscErrorCode annulus_build_matrices()
{
	PetscErrorCode ierr;
	PetscInt ek, i, j, ii, n, point, cont;
	PetscReal kx, kz, ex, ez, Hx, Hz, prodH;
	PetscReal N[4], N_x[4], N_z[4], SN[3][8];
	PetscInt ne = Nz - 1;

	PetscFunctionBeginUser;

	if (dimensions != 2) SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_SUP, "geometry = annulus is 2D (dimensions = 2)");

	ierr = PetscCalloc1(ne*GaussQuad*V_GT*V_GT, &annulus_KeG); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*V_GT, &annulus_VCe); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*V_GT*V_NE, &annulus_VfMe); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*T_NE*T_NE, &annulus_TKe); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*T_NE*T_NE, &annulus_TMe); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*T_NE, &annulus_TFe); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*GaussQuad*T_NE, &annulus_NT); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*GaussQuad*T_NE, &annulus_NT_x); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*GaussQuad*T_NE, &annulus_NT_z); CHKERRQ(ierr);
	ierr = PetscCalloc1(ne*GaussQuad, &annulus_area); CHKERRQ(ierr);

	PetscReal volume = dx_const*dz_const;

	for (ek = 0; ek < ne; ek++) {
		PetscReal *KeG = annulus_Ke_general(ek), *Ce = annulus_Ce(ek), *fMe = annulus_fMe(ek);
		PetscReal *TK = annulus_TK(ek), *TM = annulus_TM(ek), *TF = annulus_TF(ek);
		PetscReal z_bottom = -depth + ek*dz_const;

		point = 0;
		for (kz = -r06; kz <= r06; kz += r06) {
			Hz = (kz == 0) ? r8p9 : r5p9;
			for (kx = -r06; kx <= r06; kx += r06) {
				Hx = (kx == 0) ? r8p9 : r5p9;

				PetscReal z = z_bottom + (1.0 + kz)*dz_const/2.0;
				PetscReal s = annulus_metric_x(z);     // R_outer/r
				PetscReal ir = annulus_inverse_radius(z);
				prodH = Hx*Hz/s;                        // r dtheta dr = (r/R_outer) dx dz
				annulus_area[ek*GaussQuad + point] = 1.0/s;

				cont = 0;
				for (ez = -1.; ez <= 1.; ez += 2.) {
					for (ex = -1.; ex <= 1.; ex += 2.) {
						N[cont] = (1 + ex*kx)*(1 + ez*kz)/4.0;
						N_x[cont] = ex*(1 + ez*kz)/2.0/dx_const*s;
						N_z[cont] = (1 + ex*kx)*ez/2.0/dz_const;
						cont++;
					}
				}

				// Stokes
				for (i = 0; i < 3; i++) for (j = 0; j < V_GT; j++) SN[i][j] = 0.0;
				for (n = 0; n < V_NE; n++) {
					SN[0][2*n] = N_x[n]; SN[0][2*n+1] = N[n]*ir;
					SN[1][2*n+1] = N_z[n];
					SN[2][2*n] = N_z[n] - N[n]*ir; SN[2][2*n+1] = N_x[n];
				}
				for (i = 0; i < V_GT; i++) {
					for (j = 0; j < V_GT; j++) {
						PetscReal a = 0.0;
						for (ii = 0; ii < 2; ii++) a += 2*SN[ii][i]*SN[ii][j];
						a += SN[2][i]*SN[2][j];
						KeG[(i*V_GT + j) + point*V_GT*V_GT] = prodH*a;
					}
				}
				for (n = 0; n < V_NE; n++) {
					Ce[2*n] += -prodH*N_x[n]*volume;
					Ce[2*n+1] += -prodH*(N_z[n] + N[n]*ir)*volume;
					for (j = 0; j < V_NE; j++) fMe[(2*n+1)*V_NE + j] += prodH*N[n]*N[j]*volume;
				}

				// heat
				for (n = 0; n < T_NE; n++) {
					annulus_NT[ek*GaussQuad*T_NE + point*T_NE + n] = N[n];
					annulus_NT_x[ek*GaussQuad*T_NE + point*T_NE + n] = N_x[n];
					annulus_NT_z[ek*GaussQuad*T_NE + point*T_NE + n] = N_z[n];
					if (c_heat_capacity > 0.0) TF[n] += prodH*volume*N[n]/c_heat_capacity;
					for (j = 0; j < T_NE; j++) {
						TM[n*T_NE + j] += prodH*volume*N[n]*N[j];
						TK[n*T_NE + j] += prodH*volume*(N_x[n]*N_x[j] + N_z[n]*N_z[j]);
					}
				}
				point++;
			}
		}
	}

	PetscPrintf(PETSC_COMM_WORLD, "\nAnnulus: radii %.6g to %.6g km, %.6g degrees%s\n",
		(outer_radius - depth)*h0_scaled/1.0E3, outer_radius*h0_scaled/1.0E3, Lx/outer_radius*180.0/PETSC_PI,
		annulus_full() ? (annulus_rotation_pinned() ? " (full ring, periodic, net rotation removed)" : " (full ring, periodic)") : "");

	PetscFunctionReturn(0);
}

// montaKeThermal_simplif_2d for the row ek of the annulus: advection + artificial diffusion + diffusion. The mean
// velocity of the element (tangential, radial) and the physical sizes (arc length) give the artificial diffusion.
PetscErrorCode montaKeThermal_simplif_annulus_2d(double *Ke_local, PetscInt ek, double kappa_eff)
{
	long i, j, c, q;
	double vv[2] = {0.0, 0.0};

	for (c = 0; c < V_NE; c++) {
		vv[0] += v_vec_aux_ele[c*V_GN];
		vv[1] += v_vec_aux_ele[c*V_GN+1];
	}
	vv[0] /= V_NE;
	vv[1] /= V_NE;

	for (i = 0; i < V_NE*V_NE; i++) Ke_local[i] = 0.0;

	double mod_vv = sqrt(vv[0]*vv[0] + vv[1]*vv[1]);
	double unit_vv[2] = {0.0, 0.0};
	if (mod_vv > 0) {unit_vv[0] = vv[0]/mod_vv; unit_vv[1] = vv[1]/mod_vv;}

	double h[2] = {annulus_arc_dx(ek), dz_const};
	double eps[2], a_aux[2], kappa_arti = 0.0;
	for (i = 0; i < 2; i++) {
		a_aux[i] = vv[i]*h[i]/(kappa_eff*diffusion_scaled*2.0);
		if (a_aux[i] < -1.0) eps[i] = -1. - 1./a_aux[i];
		else if (a_aux[i] <= 1.0) eps[i] = 0;
		else eps[i] = 1. - 1./a_aux[i];
		kappa_arti += eps[i]*vv[i]*h[i]/2.0;
	}

	double volume = dx_const*dz_const, NT_V[4], NT_u[4];
	PetscReal *NT = annulus_NT + ek*GaussQuad*T_NE;
	PetscReal *NT_x = annulus_NT_x + ek*GaussQuad*T_NE;
	PetscReal *NT_z = annulus_NT_z + ek*GaussQuad*T_NE;
	PetscReal *area = annulus_area + ek*GaussQuad;
	q = 0;
	for (double kz = -r06; kz <= r06; kz += r06) {
		double Hz = (kz == 0) ? r8p9 : r5p9;
		for (double kx = -r06; kx <= r06; kx += r06) {
			double Hx = (kx == 0) ? r8p9 : r5p9;
			double prodH = Hx*Hz*area[q];
			PetscInt p = q*T_NE;
			for (i = 0; i < V_NE; i++) NT_u[i] = mod_vv > 0 ? kappa_arti*(NT_x[i+p]*unit_vv[0] + NT_z[i+p]*unit_vv[1])/mod_vv : 0.0;
			for (j = 0; j < V_NE; j++) NT_V[j] = prodH*volume*(NT_x[j+p]*vv[0] + NT_z[j+p]*vv[1]);
			for (i = 0; i < V_NE; i++) {
				for (j = 0; j < V_NE; j++) {
					Ke_local[i*V_NE+j] += NT[i+p]*NT_V[j];
					if (mod_vv > 0) Ke_local[i*V_NE+j] += NT_u[i]*NT_V[j];
				}
			}
			q++;
		}
	}

	for (i = 0; i < V_NE*V_NE; i++) Ke_local[i] *= advection_scaled;
	kappa_eff *= diffusion_scaled;
	PetscReal *TK = annulus_TK(ek);
	for (i = 0; i < V_NE*V_NE; i++) Ke_local[i] += TK[i]*kappa_eff;

	return 0;
}

// Net rotation of the ring (rad/s): angular momentum / moment of inertia, uniform density. The nodes of the last
// column (i = Nx-1) are the same as those of the first one.
PetscErrorCode annulus_net_rotation_2d(DM da, Vec V, PetscReal *omega)
{
	PetscErrorCode ierr;
	PetscInt sx, sz, mmx, mmz, i, k;
	Stokes2d **VV;
	PetscReal a[2] = {0.0, 0.0}, b[2];

	PetscFunctionBeginUser;
	ierr = DMDAGetCorners(da, &sx, &sz, NULL, &mmx, &mmz, NULL); CHKERRQ(ierr);
	ierr = DMDAVecGetArrayRead(da, V, &VV); CHKERRQ(ierr);
	for (k = sz; k < sz+mmz; k++) {
		PetscReal r = outer_radius - depth + k*dz_const;
		PetscReal dA = r*dz_const*((k == 0 || k == Nz-1) ? 0.5 : 1.0);   // r dr dtheta (dtheta constant)
		for (i = sx; i < sx+mmx; i++) {
			if (i == Nx-1) continue;
			a[0] += r*VV[k][i].u*dA;
			a[1] += r*r*dA;
		}
	}
	ierr = DMDAVecRestoreArrayRead(da, V, &VV); CHKERRQ(ierr);
	ierr = MPI_Allreduce(a, b, 2, MPIU_REAL, MPIU_SUM, PETSC_COMM_WORLD); CHKERRQ(ierr);
	*omega = b[0]/b[1];
	PetscFunctionReturn(0);
}

// Full ring with free slip at the top and at the bottom: a rigid rotation does not change the equations. The
// tangential velocity of the node (1, 0) is fixed (create_veloc) and, after the solve, the net rotation of the ring
// is subtracted, as StagYY does at each time step (Tackley, 2008).
PetscErrorCode annulus_remove_net_rotation_2d(DM da, Vec V)
{
	PetscErrorCode ierr;
	PetscInt sx, sz, mmx, mmz, i, k;
	PetscReal omega;
	Stokes2d **VV;

	PetscFunctionBeginUser;
	if (!annulus_rotation_pinned() || !remove_net_rotation) PetscFunctionReturn(0);
	ierr = annulus_net_rotation_2d(da, V, &omega); CHKERRQ(ierr);
	ierr = DMDAGetCorners(da, &sx, &sz, NULL, &mmx, &mmz, NULL); CHKERRQ(ierr);
	ierr = DMDAVecGetArray(da, V, &VV); CHKERRQ(ierr);
	for (k = sz; k < sz+mmz; k++) {
		PetscReal r = outer_radius - depth + k*dz_const;
		for (i = sx; i < sx+mmx; i++) VV[k][i].u -= omega*r;
	}
	ierr = DMDAVecRestoreArray(da, V, &VV); CHKERRQ(ierr);
	PetscFunctionReturn(0);
}
