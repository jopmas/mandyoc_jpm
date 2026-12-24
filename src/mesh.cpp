// Mesh refined in x and/or z (2D, box and annulus): see mesh.h.
//
// mesh_from_ascii = True reads x_nodes.txt (0 to lx) and z_nodes.txt (-lz to 0), one coordinate in m per line,
// increasing; # starts a comment. A missing file keeps that direction uniform. The files are those of mandyocjll.
#include "mesh.h"
#include <petscksp.h>
#include <vector>

extern int dimensions;
extern PetscReal h0_scaled;
extern PetscBool mesh_from_ascii;
extern PetscInt temper_extern;

double *x_nodes = NULL;
double *z_nodes = NULL;

// Nodes of one direction, from a to b (in the units of the model); NULL if there is no file
static PetscErrorCode read_nodes(const char *name, long n, double a, double b, double **nodes)
{
	PetscMPIInt rank;
	PetscInt state = 0;   // 0: no file; 1: read; 2: error
	std::vector<double> v;

	PetscFunctionBeginUser;
	PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
	if (rank == 0) {
		FILE *fp = fopen(name, "r");
		if (fp) {
			char line[1024];
			double value;
			state = 1;
			while (fgets(line, sizeof line, fp)) if (sscanf(line, " %lf", &value) == 1) v.push_back(value/h0_scaled);
			fclose(fp);
			double tol = 1.0e-6*(b - a);
			if ((long)v.size() != n) {
				fprintf(stderr, "Error. %s has %ld nodes, but param.txt has %ld.\n", name, (long)v.size(), n);
				state = 2;
			} else if (fabs(v[0] - a) > tol || fabs(v[n-1] - b) > tol) {
				fprintf(stderr, "Error. %s must go from %lg to %lg m (found %lg to %lg).\n", name, a*h0_scaled, b*h0_scaled, v[0]*h0_scaled, v[n-1]*h0_scaled);
				state = 2;
			} else {
				v[0] = a;
				v[n-1] = b;
				for (long i = 1; i < n; i++) if (!(v[i] > v[i-1])) {
					fprintf(stderr, "Error. %s: the coordinates must increase (line %ld).\n", name, i + 1);
					state = 2;
					break;
				}
			}
		}
	}
	PetscCallMPI(MPI_Bcast(&state, 1, MPIU_INT, 0, PETSC_COMM_WORLD));
	PetscCheck(state != 2, PETSC_COMM_WORLD, PETSC_ERR_FILE_UNEXPECTED, "Invalid nodes in %s", name);
	if (state == 1) {
		PetscCall(PetscMalloc1(n, nodes));
		if (rank == 0) std::copy(v.begin(), v.end(), *nodes);
		PetscCallMPI(MPI_Bcast(*nodes, (PetscMPIInt)n, MPI_DOUBLE, 0, PETSC_COMM_WORLD));
	}
	PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode mesh_read_nodes()
{
	PetscFunctionBeginUser;
	if (mesh_from_ascii != PETSC_TRUE) PetscFunctionReturn(PETSC_SUCCESS);
	PetscCheck(dimensions == 2, PETSC_COMM_WORLD, PETSC_ERR_SUP, "mesh_from_ascii = True is 2D (dimensions = 2)");
	PetscCall(read_nodes("x_nodes.txt", Nx, 0.0, Lx, &x_nodes));
	PetscCall(read_nodes("z_nodes.txt", Nz, -depth, 0.0, &z_nodes));
	PetscCheck(mesh_refined(), PETSC_COMM_WORLD, PETSC_ERR_FILE_OPEN, "mesh_from_ascii = True needs x_nodes.txt and/or z_nodes.txt");
	PetscCheck(temper_extern == 1, PETSC_COMM_WORLD, PETSC_ERR_SUP, "mesh_from_ascii = True needs temperature_from_ascii = True");
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "\nRefined mesh: smallest element %.6g x %.6g m\n", mesh_min_dx()*h0_scaled, mesh_min_dz()*h0_scaled));
	PetscFunctionReturn(PETSC_SUCCESS);
}

static double min_spacing(const double *v, long n)
{
	double h = v[1] - v[0];
	for (long i = 1; i < n - 1; i++) h = std::min(h, v[i+1] - v[i]);
	return h;
}

double mesh_min_dx() {return x_nodes ? min_spacing(x_nodes, Nx) : dx_const;}
double mesh_min_dz() {return z_nodes ? min_spacing(z_nodes, Nz) : dz_const;}

PetscInt mesh_surface_n(PetscInt ppe)
{
	if (!x_nodes) return (Nx - 1)*ppe + 1;
	return (PetscInt)ceil(Lx/(mesh_min_dx()/ppe) - 1.0e-9) + 1;
}

double mesh_surface_x(PetscInt j, PetscInt ppe)
{
	if (x_nodes) {
		PetscInt n = mesh_surface_n(ppe);
		return j >= n - 1 ? Lx : Lx*j/(n - 1);
	}
	double rx = ((j%ppe)*dx_const)/ppe;
	double x = (j/ppe)*dx_const + rx;
	// (Nx-1)*dx can exceed Lx by a rounding error (e.g. Lx = R*theta in the annulus): keep that point at Lx
	return (x > Lx && x - Lx < 1.0e-9*dx_const) ? Lx : x;
}

PetscInt mesh_surface_first(PetscInt i, PetscInt ppe)
{
	PetscInt n = mesh_surface_n(ppe);
	if (i >= Nx) return n;
	if (!x_nodes) return i*ppe;
	return std::min<PetscInt>((PetscInt)ceil(x_nodes[i]*(n - 1)/Lx - 1.0e-9), n - 1);
}

double mesh_node_length_x(PetscInt i, bool full_ring)
{
	double left = i > 0 ? mesh_dx(i - 1) : (full_ring ? mesh_dx(Nx - 2) : 0.0);
	return 0.5*(left + (i < Nx - 1 ? mesh_dx(i) : 0.0));
}

double mesh_node_length_z(PetscInt k) {return 0.5*((k > 0 ? mesh_dz(k - 1) : 0.0) + (k < Nz - 1 ? mesh_dz(k) : 0.0));}

static PetscInt fine_index(PetscInt e, double r) {return 5*e + std::min<PetscInt>(std::max<PetscInt>((PetscInt)(r*5), 0), 4);}

PetscInt mesh_fine_i(double x)
{
	if (!x_nodes) return (PetscInt)(int)(x*5/dx_const);
	PetscInt i = std::min<PetscInt>(std::max<PetscInt>(mesh_i(x), 0), Nx - 2);
	return fine_index(i, mesh_rx(x, i));
}

// a cell goes to its upper node, as (int)(-z*5/dz) does in the uniform mesh
PetscInt mesh_fine_k_from_top(double z)
{
	if (!z_nodes) return (PetscInt)(int)(-z*5/dz_const);
	PetscInt k = std::min<PetscInt>(std::max<PetscInt>(mesh_k(z), 0), Nz - 2);
	return 5*(Nz - 1) - 1 - fine_index(k, mesh_rz(z, k));
}

static double fine_node(const double *v, long n, PetscInt i)
{
	PetscInt e = i/5;
	return e >= n - 1 ? v[n-1] : v[e] + (i%5)*(v[e+1] - v[e])/5;
}

double mesh_fine_x(PetscInt i) {return x_nodes ? fine_node(x_nodes, Nx, i) : Lx*i/(5.0*(Nx - 1));}
double mesh_fine_z(PetscInt k) {return z_nodes ? fine_node(z_nodes, Nz, k) : -depth + depth*k/(5.0*(Nz - 1));}
