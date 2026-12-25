// New oceanic crust and lithosphere at the spreading ridges (oceanic_crust = on, 2D), as in mandyocjll. Every column of the
// mesh makes its own crust from the melt of its mantle, so that any number of ridges works. The particles keep the melt
// fraction that they have already given (mantle_melt): the latent heat is taken from the temperature only once, when they melt.
// The depths and thicknesses here are always in m, also with nondimensionalization = True (the temperature is always in oC).
#include <petscdmda.h>
#include <petscdmswarm.h>
#include <cstdlib>
#include <cstring>
#include <vector>
#include "mesh.h"

extern DM da_Thermal;
extern DM dms;
extern Vec Temper;
extern int dimensions;
extern int n_interfaces;
extern PetscInt periodic_boundary;
extern PetscReal h0_scaled, rho0_scaled, g0_scaled; // 1 without nondimensionalization
extern int geoq_on;
extern double RHOM, gravity, c_heat_capacity;
extern PetscReal Ts0, dTsdP, dTsdX, dS;
extern PetscScalar *inter_geoq;
extern PetscScalar *weakening_seed;
extern PetscBool magmatism_flag;

extern PetscInt oceanic_crust_layer;
extern char oceanic_crust_sources[];
extern PetscReal oceanic_crust_max_thickness;
extern PetscReal oceanic_crust_ridge_depth;
extern PetscInt oceanic_mantle_layer;
extern PetscReal oceanic_mantle_min_melt;

static std::vector<bool> melts;   // layers that melt: the sources and the residual mantle

static void crust_error(const char message[])
{
	PetscPrintf(PETSC_COMM_WORLD, "ERROR. oceanic_crust = on: %s\n", message);
	PETSCABORT(PETSC_COMM_WORLD, PETSC_ERR_USER);
}

// Stops the run if the parameters do not make sense (the layer n_interfaces is the air)
PetscErrorCode check_oceanic_crust()
{
	PetscFunctionBeginUser;
	if (dimensions != 2) crust_error("only available in 2D.");
	if (geoq_on != 1) crust_error("needs the particles (geoq = on).");
	if (magmatism_flag == PETSC_TRUE) crust_error("use either oceanic_crust or magmatism: with both, the latent heat of the melting would be taken twice.");
	if (oceanic_crust_layer < 0 || oceanic_crust_layer >= n_interfaces) crust_error("oceanic_crust_layer must be a layer below the air.");
	if (oceanic_mantle_layer < -1 || oceanic_mantle_layer >= n_interfaces) crust_error("oceanic_mantle_layer must be a layer below the air, or -1.");
	if (oceanic_crust_max_thickness <= 0) crust_error("oceanic_crust_max_thickness must be positive.");
	if (oceanic_crust_ridge_depth <= 0) crust_error("oceanic_crust_ridge_depth must be positive.");

	melts.assign(n_interfaces + 1, false);
	PetscInt n = 0;
	for (const char *c = oceanic_crust_sources; *c != '\0';) {
		char *end;
		long l = strtol(c, &end, 10);
		if (end == c || (*end != ',' && *end != '\0')) crust_error("oceanic_crust_sources: give the layers separated by commas, without spaces (0,1).");
		if (l < 0 || l >= n_interfaces) crust_error("oceanic_crust_sources: the layers must be below the air.");
		melts[l] = true; n++;
		c = *end == ',' ? end + 1 : end;
	}
	if (n == 0) crust_error("needs oceanic_crust_sources (mantle layers that melt, e.g. 0,1).");
	if (oceanic_mantle_layer >= 0) melts[oceanic_mantle_layer] = true;
	if (melts[oceanic_crust_layer]) crust_error("oceanic_crust_layer cannot be one of the layers that melt.");
	PetscPrintf(PETSC_COMM_WORLD, "Oceanic crust: the layers %s that melt become the layer %d", oceanic_crust_sources, (int)oceanic_crust_layer);
	if (oceanic_mantle_layer >= 0) PetscPrintf(PETSC_COMM_WORLD, ", and the mantle that melts more than %g%% the layer %d", 100*oceanic_mantle_min_melt, (int)oceanic_mantle_layer);
	PetscPrintf(PETSC_COMM_WORLD, "\n\n");
	PetscFunctionReturn(0);
}

// Solidus (oC) of the fertile mantle at the depth (m) below the surface of the rock (the solidus of the magmatism)
static inline PetscReal mantle_solidus(PetscReal d) {return Ts0 + dTsdP*(RHOM*rho0_scaled)*(gravity*g0_scaled)*PetscMax(d, 0.0);}

// Fall of the temperature (K) per unit of melt fraction: the latent heat T dS divided by the heat capacity
static inline PetscReal latent_temperature(PetscReal T) {return (T + 273)*dS/c_heat_capacity;}

// Increment of the melt fraction of the mantle at T and depth d that has already given `melt`: the excess of the temperature
// over the solidus, which rises with the depletion, pays the latent heat and the rise of the solidus
static inline PetscReal mantle_melt_increment(PetscReal T, PetscReal d, PetscReal melt)
{
	PetscReal excess = T - mantle_solidus(d) - dTsdX*melt;
	if (excess <= 0) return 0.0;
	return PetscMin(excess/(latent_temperature(T) + dTsdX), 1.0 - melt);
}

// Element and position in it, from 0 to 1, of a particle
struct Cell {PetscInt i, k; PetscReal rx, rz;};
static inline Cell locate(PetscReal x, PetscReal z)
{
	Cell c;
	c.i = PetscMax(0, PetscMin(mesh_i(x), (PetscInt)Nx-2));
	c.k = PetscMax(0, PetscMin(mesh_k(z), (PetscInt)Nz-2));
	c.rx = PetscMax(0.0, PetscMin(mesh_rx(x, c.i), 1.0));
	c.rz = PetscMax(0.0, PetscMin(mesh_rz(z, c.k), 1.0));
	return c;
}

static inline PetscReal at_x(const std::vector<PetscReal> &v, const Cell &c) {return (1 - c.rx)*v[c.i] + c.rx*v[c.i+1];}

// Values of the columns of elements at the nodes: the mean of the two neighbors (across the seam if periodic)
static std::vector<PetscReal> columns_to_nodes(const std::vector<PetscReal> &v)
{
	PetscInt n = v.size();
	std::vector<PetscReal> a(n + 1);
	for (PetscInt i = 0; i <= n; i++) {
		PetscReal left = i > 0 ? v[i-1] : periodic_boundary ? v[n-1] : v[0];
		PetscReal right = i < n ? v[i] : periodic_boundary ? v[0] : v[n-1];
		a[i] = (left + right)/2;
	}
	return a;
}

static PetscErrorCode sum_ranks(std::vector<PetscReal> &v)
{
	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, v.data(), (int)v.size(), MPIU_REAL, MPIU_SUM, PETSC_COMM_WORLD));
	PetscFunctionReturn(0);
}

// The new oceanic crust of a time step: melts the mantle, takes the latent heat from the temperature, and changes the layers
PetscErrorCode make_oceanic_crust()
{
	PetscInt nlocal, p, i, k, sx, sz, mx, mz;
	PetscReal *coor, *factor, *strain, *melt;
	PetscInt *layer;
	PetscScalar **tt;
	const PetscInt nx = Nx, nz = Nz, ex = Nx-1, ez = Nz-1;

	PetscFunctionBeginUser;
	PetscCall(DMSwarmGetLocalSize(dms, &nlocal));
	PetscCall(DMSwarmGetField(dms, DMSwarmPICField_coor, NULL, NULL, (void**)&coor));
	PetscCall(DMSwarmGetField(dms, "layer", NULL, NULL, (void**)&layer));
	PetscCall(DMSwarmGetField(dms, "geoq_fac", NULL, NULL, (void**)&factor));
	PetscCall(DMSwarmGetField(dms, "strain_fac", NULL, NULL, (void**)&strain));
	PetscCall(DMSwarmGetField(dms, "mantle_melt", NULL, NULL, (void**)&melt));

	std::vector<Cell> cell(nlocal);
	for (p = 0; p < nlocal; p++) cell[p] = locate(coor[2*p], coor[2*p+1]);

	// Thickness of the air in each column of elements, from the fraction of air particles of its elements: the grains of
	// rock in the air (or of air in the rock) weigh only their volume. The surface of the rock is at z = -thickness
	std::vector<PetscReal> air(ex*ez, 0.0), number(ex*ez, 0.0), column(ex, 0.0);
	for (p = 0; p < nlocal; p++) {
		PetscInt e = cell[p].k*ex + cell[p].i;
		number[e] += 1; air[e] += layer[p] == n_interfaces;
	}
	PetscCall(sum_ranks(air)); PetscCall(sum_ranks(number));
	for (k = 0; k < ez; k++) for (i = 0; i < ex; i++) if (number[k*ex+i] > 0) column[i] += h0_scaled*mesh_dz(k)*air[k*ex+i]/number[k*ex+i];
	std::vector<PetscReal> surface = columns_to_nodes(column);

	// Temperature of the whole mesh in every process
	std::vector<PetscReal> T(nx*nz, 0.0);
	PetscCall(DMDAGetCorners(da_Thermal, &sx, &sz, NULL, &mx, &mz, NULL));
	PetscCall(DMDAVecGetArray(da_Thermal, Temper, &tt));
	for (k = sz; k < sz+mz; k++) for (i = sx; i < sx+mx; i++) T[k*nx+i] = tt[k][i];
	PetscCall(sum_ranks(T));

	// Melting. The nodes lose the mean fall of the temperature of the particles around them (weights of the interpolation)
	std::vector<PetscReal> fall(nx*nz, 0.0), weight(nx*nz, 0.0);
	for (p = 0; p < nlocal; p++) {
		const Cell &c = cell[p];
		PetscInt n[4] = {c.k*nx + c.i, c.k*nx + c.i+1, (c.k+1)*nx + c.i, (c.k+1)*nx + c.i+1};
		PetscReal w[4] = {(1-c.rx)*(1-c.rz), c.rx*(1-c.rz), (1-c.rx)*c.rz, c.rx*c.rz}, dT = 0.0;
		if (melts[layer[p]]) {
			PetscReal Tp = w[0]*T[n[0]] + w[1]*T[n[1]] + w[2]*T[n[2]] + w[3]*T[n[3]];
			PetscReal dF = mantle_melt_increment(Tp, -h0_scaled*coor[2*p+1] - at_x(surface, c), melt[p]);
			melt[p] += dF; dT = latent_temperature(Tp)*dF;
		}
		for (int q = 0; q < 4; q++) {fall[n[q]] += w[q]*dT; weight[n[q]] += w[q];}
	}
	PetscCall(sum_ranks(fall)); PetscCall(sum_ranks(weight));
	if (periodic_boundary) for (k = 0; k < nz; k++) { // the last column of nodes is the first one
		fall[k*nx] += fall[k*nx+nx-1]; fall[k*nx+nx-1] = fall[k*nx];
		weight[k*nx] += weight[k*nx+nx-1]; weight[k*nx+nx-1] = weight[k*nx];
	}
	for (k = 1; k < nz-1; k++) for (i = 0; i < nx; i++) if (weight[k*nx+i] > 0) T[k*nx+i] -= fall[k*nx+i]/weight[k*nx+i];
	for (k = sz; k < sz+mz; k++) for (i = sx; i < sx+mx; i++) tt[k][i] = T[k*nx+i];
	PetscCall(DMDAVecRestoreArray(da_Thermal, Temper, &tt));

	// Thickness of crust: the integral over the depth of the melt that the particles gave. A column is a ridge if the mantle is
	// still above the solidus shallower than oceanic_crust_ridge_depth; the melt under a thicker plate stays below it (no crust)
	std::vector<PetscReal> melted(ex*ez, 0.0);
	for (p = 0; p < nlocal; p++) if (layer[p] != n_interfaces) melted[cell[p].k*ex + cell[p].i] += melt[p];
	PetscCall(sum_ranks(melted));
	column.assign(ex, 0.0);
	for (k = 0; k < ez; k++) for (i = 0; i < ex; i++) if (number[k*ex+i] > 0) column[i] += h0_scaled*mesh_dz(k)*melted[k*ex+i]/number[k*ex+i];
	std::vector<PetscReal> thickness = columns_to_nodes(column);
	PetscReal largest = 0.0;
	for (i = 0; i < nx; i++) {
		bool ridge = false;
		for (k = 0; k < nz && !ridge; k++) {
			PetscReal d = -h0_scaled*mesh_node_z(k) - surface[i];
			ridge = d >= 0 && d <= oceanic_crust_ridge_depth && T[k*nx+i] > mantle_solidus(d);
		}
		thickness[i] = ridge ? PetscMin(thickness[i], oceanic_crust_max_thickness) : 0.0;
		largest = PetscMax(largest, thickness[i]);
	}

	PetscInt made[2] = {0, 0}; // particles of new crust and of residual mantle
	for (p = 0; p < nlocal; p++) {
		if (!melts[layer[p]]) continue;
		PetscReal h = at_x(thickness, cell[p]);
		if (h > 0 && -h0_scaled*coor[2*p+1] - at_x(surface, cell[p]) < h) {
			layer[p] = oceanic_crust_layer; factor[p] = inter_geoq[oceanic_crust_layer];
			strain[p] = PetscMax(weakening_seed[oceanic_crust_layer], 0.0); made[0]++;
		}
		else if (oceanic_mantle_layer >= 0 && layer[p] != oceanic_mantle_layer && melt[p] > oceanic_mantle_min_melt) {
			layer[p] = oceanic_mantle_layer; factor[p] = inter_geoq[oceanic_mantle_layer]; made[1]++;
		}
	}
	PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, made, 2, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
	PetscPrintf(PETSC_COMM_WORLD, "New oceanic crust: %d particles (up to %.0f m), residual mantle: %d\n\n", (int)made[0], (double)largest, (int)made[1]);

	PetscCall(DMSwarmRestoreField(dms, "mantle_melt", NULL, NULL, (void**)&melt));
	PetscCall(DMSwarmRestoreField(dms, "strain_fac", NULL, NULL, (void**)&strain));
	PetscCall(DMSwarmRestoreField(dms, "geoq_fac", NULL, NULL, (void**)&factor));
	PetscCall(DMSwarmRestoreField(dms, "layer", NULL, NULL, (void**)&layer));
	PetscCall(DMSwarmRestoreField(dms, DMSwarmPICField_coor, NULL, NULL, (void**)&coor));
	PetscFunctionReturn(0);
}
