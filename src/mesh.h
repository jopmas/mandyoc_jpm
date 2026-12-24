// Geometry of the mesh (2D): uniform, or refined in x and/or z with the nodes read from x_nodes.txt and z_nodes.txt
// (mesh_from_ascii = True, as in mandyocjll). In a uniform direction the arithmetic is that of the original code,
// with dx_const and dz_const, so that the results do not change; in a refined one, the nodes and a binary search.
#ifndef MANDYOC_MESH_H
#define MANDYOC_MESH_H

#include <petscsys.h>
#include <algorithm>

extern long Nx, Nz;
extern double Lx, depth;
extern double dx_const, dz_const;

extern double *x_nodes;   // Nx coordinates from 0 to Lx, or NULL (uniform)
extern double *z_nodes;   // Nz coordinates from -depth to 0, or NULL (uniform)

PetscErrorCode mesh_read_nodes();

static inline bool mesh_refined() {return x_nodes != NULL || z_nodes != NULL;}

// Coordinate of a node and size of an element
static inline double mesh_node_x(PetscInt i) {return x_nodes ? x_nodes[i] : i*dx_const;}
static inline double mesh_node_z(PetscInt k) {return z_nodes ? z_nodes[k] : -depth + k*dz_const;}
static inline double mesh_dx(PetscInt i) {return x_nodes ? x_nodes[i+1] - x_nodes[i] : dx_const;}
static inline double mesh_dz(PetscInt k) {return z_nodes ? z_nodes[k+1] - z_nodes[k] : dz_const;}

// Element of a point (Nx-1 or Nz-1 at or after the last node, which the callers treat, as (int)(x/dx) did)
static inline PetscInt mesh_i(double x)
{
	if (!x_nodes) return (PetscInt)(int)(x/dx_const);
	return (PetscInt)(std::upper_bound(x_nodes, x_nodes + Nx, x) - x_nodes) - 1;
}
static inline PetscInt mesh_k(double z)
{
	if (!z_nodes) return (PetscInt)(int)((z + depth)/dz_const);
	return (PetscInt)(std::upper_bound(z_nodes, z_nodes + Nz, z) - z_nodes) - 1;
}

// Position in the element, from 0 to 1
static inline double mesh_rx(double x, PetscInt i) {return x_nodes ? (x - x_nodes[i])/(x_nodes[i+1] - x_nodes[i]) : (x - i*dx_const)/dx_const;}
static inline double mesh_rz(double z, PetscInt k) {return z_nodes ? (z - z_nodes[k])/(z_nodes[k+1] - z_nodes[k]) : (z - (-depth + k*dz_const))/dz_const;}

// Smallest element (time step)
double mesh_min_dx();
double mesh_min_dz();

// Surface swarm (sp_surface_tracking): regular points along x, ppe per element; if x is refined, spaced by the
// smallest element over ppe (as in mandyocjll), so that the surface processes keep a regular grid. Number of points,
// coordinate of the point j, and first point of a process whose first node is i (Nx: the number of points)
PetscInt mesh_surface_n(PetscInt ppe);
double mesh_surface_x(PetscInt j, PetscInt ppe);
PetscInt mesh_surface_first(PetscInt i, PetscInt ppe);

// Length or height of a node (half of each element around it): weights of the trapezoidal rule. full_ring: the first
// node of x also has half of the last element (the last node, its copy, is left out by the caller)
double mesh_node_length_x(PetscInt i, bool full_ring);
double mesh_node_length_z(PetscInt k);

// Lithology: each element split in 5 x 5 cells. Column of a point, and row counted from the top; coordinate of the
// column or row i (rows from the base)
PetscInt mesh_fine_i(double x);
PetscInt mesh_fine_k_from_top(double z);
double mesh_fine_x(PetscInt i);
double mesh_fine_z(PetscInt k);

#endif
