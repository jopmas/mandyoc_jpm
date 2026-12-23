// Density of the rocks from phase diagrams (tables of temperature and pressure), 2D.
//
// density_table_N.txt gives, in a regular grid of T and P, the density of a rock minus the density of the mantle at the
// same T and P (computed, for example, with MAGEMin). Both densities have the thermal expansion and the compressibility, so
// the difference has only the effect of the composition and of the minerals, and it can be added to the reference density
// of the incompressible model (density_table_reference), which receives the thermal expansion as every other layer.
//
// Latent heat (latent_heat = on): the entropy of the reactions S(T,P), from entropy_table_N.txt (J/kg/K, same format) or from
// the Clapeyron slope of the line of eclogite, enters the equation of the temperature (DM1_2d.cpp):
//     (cp + T dS/dT) DT/Dt = ... - T dS/dP DP/Dt,     DP/Dt = -rho g w
// i.e. an effective heat capacity and a term similar to the adiabatic heating.
#include <petscksp.h>
#include <stdio.h>
#include <string.h>

extern int n_interfaces;
extern PetscScalar *inter_rho;
extern PetscScalar *inter_rho_eclogite;
extern PetscBool eclogite_flag;
extern PetscReal eclogite_pressure, eclogite_temperature, eclogite_clapeyron, eclogite_pressure_width, eclogite_temperature_min;
extern PetscInt *inter_density_table, *inter_entropy_table;
extern PetscBool latent_heat;
extern PetscReal density_table_reference;
extern PetscReal rho0_scaled;
extern double RHOM;

typedef struct {
	PetscInt nT, nP;
	PetscReal T0, dT, P0, dP;
	PetscReal *drho; // kg/m3 (entropy tables: J/kg/K), T varies faster
} DensityTable;

static DensityTable *tables = NULL, *entropy_tables = NULL; // one per layer (NULL drho: no table)

static void table_error(const char *name, const char *text)
{
	PetscPrintf(PETSC_COMM_SELF, "ERROR. %s: %s\n", name, text);
	MPI_Abort(PETSC_COMM_WORLD, 1);
}

// Next line that is not empty or a comment
static char *table_line(char *line, int size, FILE *f)
{
	while (fgets(line, size, f) != NULL) {
		size_t i = strspn(line, " \t\r\n");
		if (line[i] != '\0' && line[i] != '#') return line;
	}
	return NULL;
}

// Reads <prefix>_<number>.txt: nT nP Tmin Tmax Pmin Pmax, then the first column of nT*nP lines
static void read_table(DensityTable *t, const char *prefix, PetscInt number)
{
	PetscMPIInt rank;
	MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
	char name[100], line[1000];
	double T1 = 0, P1 = 0, v[4] = {0, 0, 0, 0};
	int n[2] = {0, 0};
	FILE *f = NULL;
	snprintf(name, sizeof(name), "%s_%d.txt", prefix, (int)number);
	if (rank==0) {
		f = fopen(name, "r");
		if (f==NULL) table_error(name, "file not found.");
		if (table_line(line, 1000, f)==NULL || sscanf(line, "%d %d %lf %lf %lf %lf", &n[0], &n[1], &v[0], &T1, &v[2], &P1)!=6)
			table_error(name, "the first line must be nT nP Tmin Tmax Pmin Pmax.");
		if (n[0]<2 || n[1]<2 || T1<=v[0] || P1<=v[2]) table_error(name, "wrong limits or number of points.");
		v[1] = (T1-v[0])/(n[0]-1);
		v[3] = (P1-v[2])/(n[1]-1);
	}
	MPI_Bcast(n, 2, MPI_INT, 0, PETSC_COMM_WORLD);
	MPI_Bcast(v, 4, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
	t->nT = n[0]; t->nP = n[1]; t->T0 = v[0]; t->dT = v[1]; t->P0 = v[2]; t->dP = v[3];
	PetscCalloc1(t->nT*t->nP, &t->drho);
	if (rank==0) {
		for (PetscInt i=0; i<t->nT*t->nP; i++) {
			double d;
			if (table_line(line, 1000, f)==NULL || sscanf(line, "%lf", &d)!=1) table_error(name, "fewer points than nT*nP.");
			t->drho[i] = d;
		}
		if (table_line(line, 1000, f)!=NULL) table_error(name, "more points than nT*nP.");
		fclose(f);
	}
	MPI_Bcast(t->drho, t->nT*t->nP, MPIU_REAL, 0, PETSC_COMM_WORLD);
}

PetscBool layer_has_latent_heat(PetscInt layer)
{
	if (latent_heat==PETSC_FALSE) return PETSC_FALSE;
	return (entropy_tables[layer].drho!=NULL || (tables[layer].drho==NULL && eclogite_flag==PETSC_TRUE && inter_rho_eclogite[layer]!=inter_rho[layer])) ? PETSC_TRUE : PETSC_FALSE;
}

PetscErrorCode read_density_tables()
{
	PetscBool any_latent = PETSC_FALSE;
	PetscCalloc1(n_interfaces+1, &tables);
	PetscCalloc1(n_interfaces+1, &entropy_tables);
	if (density_table_reference <= 0.0) density_table_reference = RHOM*rho0_scaled;

	for (PetscInt l=0; l<n_interfaces+1; l++) {
		PetscBool eclogite = (eclogite_flag==PETSC_TRUE && inter_rho_eclogite[l]!=inter_rho[l]) ? PETSC_TRUE : PETSC_FALSE;
		if (inter_density_table[l] > 0) {
			if (eclogite) table_error("interfaces.txt", "a layer has both rho_eclogite and density_table.");
			read_table(&tables[l], "density_table", inter_density_table[l]);
			PetscPrintf(PETSC_COMM_WORLD, "Layer %d: density from density_table_%d.txt (%d x %d), reference %lg kg/m3\n", (int)l,
				(int)inter_density_table[l], (int)tables[l].nT, (int)tables[l].nP, (double)density_table_reference);
		}
		if (latent_heat==PETSC_TRUE && inter_entropy_table[l] > 0) {
			if (eclogite) table_error("interfaces.txt", "a layer has both rho_eclogite and entropy_table.");
			read_table(&entropy_tables[l], "entropy_table", inter_entropy_table[l]);
			PetscPrintf(PETSC_COMM_WORLD, "Layer %d: latent heat from entropy_table_%d.txt (%d x %d)\n", (int)l,
				(int)inter_entropy_table[l], (int)entropy_tables[l].nT, (int)entropy_tables[l].nP);
		}
		else if (layer_has_latent_heat(l)) PetscPrintf(PETSC_COMM_WORLD, "Layer %d: latent heat from eclogite_clapeyron\n", (int)l);
		if (layer_has_latent_heat(l)) any_latent = PETSC_TRUE;
	}
	if (latent_heat==PETSC_TRUE && !any_latent) table_error("latent_heat = on", "no layer has rho_eclogite or entropy_table.");
	return 0;
}

// Fraction of eclogite (0 to 1) in equilibrium at the temperature T (oC) and pressure P (Pa): linear in the pressure,
// 0.5 at the line P = eclogite_pressure + eclogite_clapeyron*(T - eclogite_temperature)
static PetscReal eclogite_fraction(PetscReal T, PetscReal P)
{
	PetscReal P_line = eclogite_pressure + eclogite_clapeyron*(T - eclogite_temperature);
	return PetscMin(PetscMax((P - P_line)/eclogite_pressure_width + 0.5, 0.0), 1.0);
}

PetscBool layer_has_reactions(PetscInt layer)
{
	return (tables[layer].drho!=NULL || (eclogite_flag==PETSC_TRUE && inter_rho_eclogite[layer]!=inter_rho[layer])) ? PETSC_TRUE : PETSC_FALSE;
}

// Density (in the units of inter_rho) of a layer at T (oC) and P (Pa). It is a function of the local T and P only: the
// particles keep no memory of the reactions. Below eclogite_temperature_min there is no reaction (metastable rock).
// Outside a table, the value at its border.
PetscReal layer_density(PetscInt layer, PetscReal T, PetscReal P)
{
	if (T < eclogite_temperature_min) return inter_rho[layer];
	DensityTable *t = &tables[layer];
	if (t->drho==NULL) return inter_rho[layer] + (inter_rho_eclogite[layer] - inter_rho[layer])*eclogite_fraction(T, P);

	PetscReal a = PetscMin(PetscMax((T - t->T0)/t->dT, 0.0), (PetscReal)(t->nT-1));
	PetscReal b = PetscMin(PetscMax((P - t->P0)/t->dP, 0.0), (PetscReal)(t->nP-1));
	PetscInt i = PetscMin((PetscInt)a, t->nT-2), k = PetscMin((PetscInt)b, t->nP-2);
	a -= i; b -= k;
	PetscReal *d = t->drho + k*t->nT + i;
	return (density_table_reference + (1.0-b)*((1.0-a)*d[0] + a*d[1]) + b*((1.0-a)*d[t->nT] + a*d[t->nT+1]))/rho0_scaled;
}

// Derivatives of the entropy of the reactions of a layer (J/kg/K) in relation to T (oC) and P (Pa): dS[0], dS[1]
void layer_entropy_derivatives(PetscInt layer, PetscReal T, PetscReal P, PetscReal *dS)
{
	dS[0] = dS[1] = 0.0;
	if (T < eclogite_temperature_min) return;
	DensityTable *t = &entropy_tables[layer];
	if (t->drho==NULL) {
		// Clapeyron: S = -slope*(1/rho - 1/rho_eclogite)*fraction, and the fraction is linear inside the transition
		PetscReal X = eclogite_fraction(T, P);
		if (X<=0.0 || X>=1.0) return;
		PetscReal dV = (1.0/inter_rho[layer] - 1.0/inter_rho_eclogite[layer])/rho0_scaled;
		dS[1] = -eclogite_clapeyron*dV/eclogite_pressure_width;
		dS[0] = -eclogite_clapeyron*dS[1];
		return;
	}
	PetscReal a = (T - t->T0)/t->dT, b = (P - t->P0)/t->dP;
	PetscBool in_T = (a>=0.0 && a<=t->nT-1) ? PETSC_TRUE : PETSC_FALSE, in_P = (b>=0.0 && b<=t->nP-1) ? PETSC_TRUE : PETSC_FALSE;
	a = PetscMin(PetscMax(a, 0.0), (PetscReal)(t->nT-1));
	b = PetscMin(PetscMax(b, 0.0), (PetscReal)(t->nP-1));
	PetscInt i = PetscMin((PetscInt)a, t->nT-2), k = PetscMin((PetscInt)b, t->nP-2);
	a -= i; b -= k;
	PetscReal *d = t->drho + k*t->nT + i;
	if (in_T) dS[0] = ((1.0-b)*(d[1] - d[0]) + b*(d[t->nT+1] - d[t->nT]))/t->dT; // constant outside the table
	if (in_P) dS[1] = ((1.0-a)*(d[t->nT] - d[0]) + a*(d[t->nT+1] - d[1]))/t->dP;
}
