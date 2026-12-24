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
// the whole edge. The matrices do not depend on the angle, only on the radius and on the size of the element: one set
// per row of elements (ek) if the mesh is uniform in x. A mesh refined in x (mesh.h) needs them per element, and they
// are computed when asked. A refined box uses the same code, with R_outer/r = 1 and 1/r = 0.
// The particles keep logical coordinates: dx/dt = (R_outer/r) u and dz/dt = w.
//
// The matrices follow the conventions of the Cartesian ones of Mandyoc (montaKeVeloc_general_2d, montaCeVeloc2d,
// montafeVeloc2d, montaKeThermal_general_2d), including the factor 4 of the Jacobian that they leave out.

#include <petscksp.h>
#include <petscdmda.h>
#include "mesh.h"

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

// matrices of one element
typedef struct {
	PetscReal KeG[9*8*8];    // [point][V_GT*V_GT], as Ke_veloc_general
	PetscReal VCe[8];        // [V_GT], as VCe
	PetscReal VfMe[8*4];     // [V_GT*V_NE], as VfMe
	PetscReal TKe[4*4];      // [T_NE*T_NE], as TKe
	PetscReal TMe[4*4];      // [T_NE*T_NE], as TMe
	PetscReal TFe[4];        // [T_NE], as TFe
	PetscReal NT[9*4];       // [point*T_NE + node], as NT
	PetscReal NT_x[9*4];     // (1/r) dN/dtheta
	PetscReal NT_z[9*4];     // dN/dr
	PetscReal area[9];       // [point]: r/R_outer
} ElementMatrices;

static ElementMatrices *row_matrices = NULL;      // one per row of elements (mesh uniform in x)
static ElementMatrices stokes_now, thermal_now;   // the last element asked (mesh refined in x)
static PetscInt stokes_ei = -1, stokes_ek = -1, thermal_ei = -1, thermal_ek = -1;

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

// Physical length in x of the element (arc length at the middle of the row)
PetscReal annulus_arc_dx(PetscInt ei, PetscInt ek)
{
	PetscReal z = mesh_node_z(ek) + 0.5*mesh_dz(ek);
	if (!z_nodes) z = -depth + (ek + 0.5)*dz_const;
	return mesh_dx(ei)/annulus_metric_x(z);
}

// Annulus or refined mesh: the matrices are those of the element, not the constant ones of the uniform box
PetscBool element_matrices_on()
{
	return (geometry_annulus || mesh_refined()) ? PETSC_TRUE : PETSC_FALSE;
}

static void compute_matrices(ElementMatrices *E, double dx, double dz, double z_bottom, bool stokes, bool heat)
{
	PetscInt i, j, ii, n, point = 0, cont;
	PetscReal kx, kz, ex, ez, Hx, Hz, prodH;
	PetscReal N[4], N_x[4], N_z[4], SN[3][8];
	PetscReal volume = dx*dz;

	if (stokes) {
		PetscArrayzero(E->VCe, 8);
		PetscArrayzero(E->VfMe, 8*4);
	}
	if (heat) {
		PetscArrayzero(E->TKe, 4*4);
		PetscArrayzero(E->TMe, 4*4);
		PetscArrayzero(E->TFe, 4);
	}

	for (kz = -r06; kz <= r06; kz += r06) {
		Hz = (kz == 0) ? r8p9 : r5p9;
		for (kx = -r06; kx <= r06; kx += r06) {
			Hx = (kx == 0) ? r8p9 : r5p9;

			PetscReal z = z_bottom + (1.0 + kz)*dz/2.0;
			PetscReal s = annulus_metric_x(z);     // R_outer/r
			PetscReal ir = annulus_inverse_radius(z);
			prodH = Hx*Hz/s;                        // r dtheta dr = (r/R_outer) dx dz
			E->area[point] = 1.0/s;

			cont = 0;
			for (ez = -1.; ez <= 1.; ez += 2.) {
				for (ex = -1.; ex <= 1.; ex += 2.) {
					N[cont] = (1 + ex*kx)*(1 + ez*kz)/4.0;
					N_x[cont] = ex*(1 + ez*kz)/2.0/dx*s;
					N_z[cont] = (1 + ex*kx)*ez/2.0/dz;
					cont++;
				}
			}

			if (stokes) {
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
						E->KeG[(i*V_GT + j) + point*V_GT*V_GT] = prodH*a;
					}
				}
				for (n = 0; n < V_NE; n++) {
					E->VCe[2*n] += -prodH*N_x[n]*volume;
					E->VCe[2*n+1] += -prodH*(N_z[n] + N[n]*ir)*volume;
					for (j = 0; j < V_NE; j++) E->VfMe[(2*n+1)*V_NE + j] += prodH*N[n]*N[j]*volume;
				}
			}

			if (heat) {
				for (n = 0; n < T_NE; n++) {
					E->NT[point*T_NE + n] = N[n];
					E->NT_x[point*T_NE + n] = N_x[n];
					E->NT_z[point*T_NE + n] = N_z[n];
					if (c_heat_capacity > 0.0) E->TFe[n] += prodH*volume*N[n]/c_heat_capacity;
					for (j = 0; j < T_NE; j++) {
						E->TMe[n*T_NE + j] += prodH*volume*N[n]*N[j];
						E->TKe[n*T_NE + j] += prodH*volume*(N_x[n]*N_x[j] + N_z[n]*N_z[j]);
					}
				}
			}
			point++;
		}
	}
}

static ElementMatrices *stokes_matrices(PetscInt ei, PetscInt ek)
{
	if (row_matrices) return row_matrices + ek;
	if (ei != stokes_ei || ek != stokes_ek) {
		compute_matrices(&stokes_now, mesh_dx(ei), mesh_dz(ek), mesh_node_z(ek), true, false);
		stokes_ei = ei; stokes_ek = ek;
	}
	return &stokes_now;
}

static ElementMatrices *thermal_matrices(PetscInt ei, PetscInt ek)
{
	if (row_matrices) return row_matrices + ek;
	if (ei != thermal_ei || ek != thermal_ek) {
		compute_matrices(&thermal_now, mesh_dx(ei), mesh_dz(ek), mesh_node_z(ek), false, true);
		thermal_ei = ei; thermal_ek = ek;
	}
	return &thermal_now;
}

// Mesh refined in x: valid until the matrices of another element are asked
PetscReal *element_Ke_general(PetscInt ei, PetscInt ek) {return stokes_matrices(ei, ek)->KeG;}
PetscReal *element_Ce(PetscInt ei, PetscInt ek) {return stokes_matrices(ei, ek)->VCe;}
PetscReal *element_fMe(PetscInt ei, PetscInt ek) {return stokes_matrices(ei, ek)->VfMe;}
PetscReal *element_TM(PetscInt ei, PetscInt ek) {return thermal_matrices(ei, ek)->TMe;}
PetscReal *element_TF(PetscInt ei, PetscInt ek) {return thermal_matrices(ei, ek)->TFe;}

PetscErrorCode element_build_matrices()
{
	PetscErrorCode ierr;

	PetscFunctionBeginUser;

	if (dimensions != 2) SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_SUP, "geometry = annulus and mesh_from_ascii are 2D (dimensions = 2)");

	if (!x_nodes) {
		ierr = PetscMalloc1(Nz - 1, &row_matrices); CHKERRQ(ierr);
		for (PetscInt ek = 0; ek < Nz - 1; ek++) compute_matrices(row_matrices + ek, dx_const, mesh_dz(ek), mesh_node_z(ek), true, true);
	}

	if (geometry_annulus) PetscPrintf(PETSC_COMM_WORLD, "\nAnnulus: radii %.6g to %.6g km, %.6g degrees%s\n",
		(outer_radius - depth)*h0_scaled/1.0E3, outer_radius*h0_scaled/1.0E3, Lx/outer_radius*180.0/PETSC_PI,
		annulus_full() ? (annulus_rotation_pinned() ? " (full ring, periodic, net rotation removed)" : " (full ring, periodic)") : "");

	PetscFunctionReturn(0);
}

// montaKeThermal_simplif_2d for one element of the annulus or of a refined mesh: advection + artificial diffusion + diffusion. The mean
// velocity of the element (tangential, radial) and the physical sizes (arc length) give the artificial diffusion.
PetscErrorCode montaKeThermal_simplif_element_2d(double *Ke_local, PetscInt ei, PetscInt ek, double kappa_eff)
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

	double h[2] = {annulus_arc_dx(ei, ek), mesh_dz(ek)};
	double eps[2], a_aux[2], kappa_arti = 0.0;
	for (i = 0; i < 2; i++) {
		a_aux[i] = vv[i]*h[i]/(kappa_eff*diffusion_scaled*2.0);
		if (a_aux[i] < -1.0) eps[i] = -1. - 1./a_aux[i];
		else if (a_aux[i] <= 1.0) eps[i] = 0;
		else eps[i] = 1. - 1./a_aux[i];
		kappa_arti += eps[i]*vv[i]*h[i]/2.0;
	}

	ElementMatrices *E = thermal_matrices(ei, ek);
	double volume = mesh_dx(ei)*mesh_dz(ek), NT_V[4], NT_u[4];
	PetscReal *NT = E->NT;
	PetscReal *NT_x = E->NT_x;
	PetscReal *NT_z = E->NT_z;
	PetscReal *area = E->area;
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
	PetscReal *TK = E->TKe;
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
		if (z_nodes) {
			r = outer_radius + z_nodes[k];
			dA = r*0.5*((k > 0 ? mesh_dz(k-1) : 0.0) + (k < Nz-1 ? mesh_dz(k) : 0.0));
		}
		for (i = sx; i < sx+mmx; i++) {
			if (i == Nx-1) continue;
			// refined in x: length of the node over the mean one (the element before the node 0 is the last one)
			PetscReal wx = x_nodes ? 0.5*(mesh_dx(i > 0 ? i-1 : Nx-2) + mesh_dx(i))/dx_const : 1.0;
			a[0] += r*VV[k][i].u*dA*wx;
			a[1] += r*r*dA*wx;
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
		PetscReal r = z_nodes ? outer_radius + z_nodes[k] : outer_radius - depth + k*dz_const;
		for (i = sx; i < sx+mmx; i++) VV[k][i].u -= omega*r;
	}
	ierr = DMDAVecRestoreArray(da, V, &VV); CHKERRQ(ierr);
	PetscFunctionReturn(0);
}
