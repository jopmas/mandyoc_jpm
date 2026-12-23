// Density of the rocks from phase diagrams (tables of temperature and pressure), 2D.
//
// density_table_N.txt gives, in a regular grid of T and P, the density of a rock minus the density of the mantle at the
// same T and P (computed, for example, with MAGEMin). Both densities have the thermal expansion and the compressibility, so
// the difference has only the effect of the composition and of the minerals, and it can be added to the reference density
// of the incompressible model (density_table_reference), which receives the thermal expansion as every other layer.
#include <petscksp.h>
#include <stdio.h>
#include <string.h>

extern int n_interfaces;
extern PetscScalar *inter_rho;
extern PetscScalar *inter_rho_eclogite;
extern PetscBool eclogite_flag;
extern PetscReal eclogite_pressure, eclogite_temperature, eclogite_clapeyron, eclogite_pressure_width, eclogite_temperature_min;
extern PetscInt *inter_density_table;
extern PetscReal density_table_reference;
extern PetscReal rho0_scaled;
extern double RHOM;

typedef struct {
	PetscInt nT, nP;
	PetscReal T0, dT, P0, dP;
	PetscReal *drho; // kg/m3, T varies faster
} DensityTable;

static DensityTable *tables = NULL; // one per layer (NULL drho: no table)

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

PetscErrorCode read_density_tables()
{
	PetscMPIInt rank;
	MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
	PetscCalloc1(n_interfaces+1, &tables);
	if (density_table_reference <= 0.0) density_table_reference = RHOM*rho0_scaled;

	for (PetscInt l=0; l<n_interfaces+1; l++) {
		if (inter_density_table[l] <= 0) continue;
		DensityTable *t = &tables[l];
		char name[100], line[1000];
		double T1 = 0, P1 = 0, v[4] = {0, 0, 0, 0};
		int n[2] = {0, 0};
		FILE *f = NULL;
		sprintf(name, "density_table_%d.txt", (int)inter_density_table[l]);
		if (rank==0) {
			if (eclogite_flag==PETSC_TRUE && inter_rho_eclogite[l]!=inter_rho[l]) table_error(name, "the layer also has rho_eclogite.");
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
		PetscPrintf(PETSC_COMM_WORLD, "Layer %d: density from %s (%d x %d), reference %lg kg/m3\n", (int)l, name, n[0], n[1], (double)density_table_reference);
	}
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
