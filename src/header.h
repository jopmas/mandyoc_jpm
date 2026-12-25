#ifndef GIT_VERSION
#define GIT_VERSION "git-version-unavailable"
#endif

#include "sp_mode.h"

// Parameter file numerical variables
PetscReal rtol = PETSC_DEFAULT;
PetscReal denok_min = 1.0E-4;
PetscInt particles_per_ele = 81;
PetscReal theta_FSSA = 0.5;
PetscReal sub_division_time_step = 1.0;
PetscReal particles_perturb_factor = 0.5;
PetscReal Xi_min = 1.0E-14;
PetscReal random_initial_strain = 0;
PetscReal pressure_const = -1.0;
PetscInt nx_ppe = 0;
PetscInt ny_ppe = 0;
PetscInt nz_ppe = 0;
PetscInt initial_print_step = 0;
PetscReal initial_print_max_time = 1.0E6;
PetscScalar K_fluvial = 2.0E-7;
PetscScalar m_fluvial = 1.0;
PetscScalar sea_level = 0.0;
PetscScalar basal_heat = -1.0;
PetscScalar sp_d_c = 0.0;
// Parameter file string variables
SP_Mode sp_mode;
// Parameter file boolean variables
PetscInt WITH_NON_LINEAR = 0; // 1=True, 0=False
PetscInt WITH_ADIABATIC_H = 0; // 1=True, 0=False
PetscInt WITH_SHEAR_H = 0; // 1=True, 0=False
PetscReal Xi_shear = 1; //scale factor
PetscInt WITH_RADIOGENIC_H = 0; // 1=True, 0=False
PetscInt PLASTICITY = 1; // 1=True, 0=False
PetscInt direct_solver = 1; // 1=direct, 0=iterative
PetscInt visc_const_per_element = 0; // 1=constant, 0=variable
PetscInt visc_harmonic_mean = 1; // 1=harmoninc, 0=arithmetic
PetscInt pressure_in_rheol = 0; // 1=pressure, 0=depth
PetscInt variable_bcv = 0; // 0=False, 1=True
PetscInt interfaces_from_ascii = 0; // 1=True, 0=False
PetscInt temper_extern = 0; // 1=True, 0=False
PetscInt veloc_extern = 0; // 1=True, 0=False
PetscInt bcv_extern = 0; // 1=True, 0=False
PetscInt binary_output = 0; // 1=True, 0=False
PetscInt hdf5_output = 0; // [jopmas/Claude] 1=True, 0=False. HDF5/NetCDF-4 output, see src/hdf5_output.cpp
PetscInt zarr_output = 0; // [jopmas/Claude] 1=True, 0=False. Zarr v2 output, see src/zarr_output.cpp
PetscInt zarr_compression = 1; // [jopmas/Claude] zlib level 0..9 (0 = no compression)
PetscInt netcdf_output = 0; // [jopmas/Claude] 1=True, 0=False. NetCDF-4 output of the grid fields, see src/netcdf_output.cpp
PetscInt netcdf_compression = 1; // [jopmas/Claude] deflate level 0..9 (0 = no compression)
PetscInt netcdf_shuffle = 1; // [jopmas/Claude] 1=True, 0=False. HDF5 shuffle filter before deflate
PetscInt sticky_blanket_air = 0; // 1=True, 0=False
PetscInt multi_velocity = 0; // 1=True, 0=False
PetscInt free_surface_stab = 1; // 1=True, 0=False
PetscInt print_step_files = 1; // 1=True, 0=False
PetscInt RK4 = 0; // 0=Euler (4 substeps), 1=Runge-Kutta 4 with velocity varying in time
PetscInt checkered = 0; // 1=True, 0=False
PetscInt initial_dynamic_range = 0; // 1=True, 0=False
PetscInt periodic_boundary = 0; // 1=True, 0=False
PetscInt high_kappa_in_asthenosphere = 0; // 1=True, 0=False
// Annulus geometry (annulus.cpp): 2D ring or ring segment
PetscInt geometry_annulus = 0; // 1=annulus, 0=cartesian
PetscReal outer_radius = 6371.0E3; // m
PetscReal angular_span = -1.0; // degrees (< 0: lx is the arc length at the outer radius)
PetscInt remove_net_rotation = 1; // 1=True, 0=False
// Will be added to param.txt
PetscBool sp_surface_tracking = PETSC_FALSE; // PETSC_TRUE/PETSC_FALSE
PetscBool sp_surface_processes = PETSC_FALSE; // PETSC_TRUE/PETSC_FALSE
PetscBool set_sp_d_c = PETSC_FALSE; // PETSC_TRUE/PETSC_FALSE
PetscBool plot_sediment = PETSC_FALSE; // PETSC_TRUE/PETSC_FALSE
PetscBool a2l = PETSC_TRUE; // PETSC_TRUE/PETSC_FALSE
PetscBool magmatism_flag = PETSC_FALSE; // 1=True, 0=False
PetscBool magmatism_extraction_flag = PETSC_TRUE;
// Parameter file native C variables
int dimensions = 2;
long Nx = -1;
long Ny = -1;
long Nz = -1;
long layers;
double Lx, Ly, depth;
int n_interfaces = 0;
int ContMult;
long stepMAX;
double timeMAX;
double dt_MAX;
long print_step;
double visco_r;
double visc_MAX;
double visc_MIN;
int geoq_on = 1; // 1=on, 2=off
double escala_viscosidade;
double veloc_superf;
double RHOM;
double alpha_exp_thermo;
double kappa;
double gravity;
double Delta_T;
double H_per_mass;
double c_heat_capacity;
int T_initial_cond;
int rheol;
int bcv_top_normal;
int bcv_top_slip;
int bcv_bot_normal;
int bcv_bot_slip;
int bcv_left_normal;
int bcv_left_slip;
int bcv_right_normal;
int bcv_right_slip;
int bcv_back_normal=1;
int bcv_back_slip=0;
int bcv_front_normal=1;
int bcv_front_slip=0;
int bcT_top;
int bcT_bot;
int bcT_left;
int bcT_right;
int bcT_front = 1;
int bcT_back = 1;
// End of parameter file variables

PetscInt Px = PETSC_DECIDE;
PetscInt Py = PETSC_DECIDE;
PetscInt Pz = PETSC_DECIDE;

double visc_MAX_comp;
double visc_MIN_comp;
double visc_aux_MAX;
double visc_aux_MIN;

long T_NE = 4;
long T_GN = 1;

long DIMEN = 2;

long GaussQuad = 9;

long V_NE = 4;
long V_GN = 2;
long V_GT = V_NE*V_GN;

// Interfaces file variables
PetscScalar *interfaces;
PetscScalar *inter_rho;
PetscScalar *inter_rho_eclogite; // density of each layer as eclogite (= inter_rho: no transformation)
PetscScalar *inter_geoq;
PetscScalar *inter_H;
PetscScalar *inter_A;
PetscScalar *inter_n;
PetscScalar *inter_Q;
PetscScalar *inter_V;
PetscScalar weakening_min = 0.05; // Salazar-Mora et al. (2018)
PetscScalar weakening_max = 1.05; // Salazar-Mora et al. (2018)
PetscScalar *weakening_seed;
PetscScalar *cohesion_min;
PetscScalar *cohesion_max;
PetscScalar *friction_angle_min;
PetscScalar *friction_angle_max;
PetscBool   weakening_from_interfaces_file = PETSC_FALSE;
PetscScalar *conductivity;

PetscReal A_healing = 3.17E-14; // per second =  1/Myr
PetscReal k_healing = 10.0;
PetscReal T0_healing = 0.0;

PetscBool strain_healing = PETSC_FALSE;

int tcont=0;

double seg_per_ano = 365.0*24.0*3600.0;

double dt_calor = 0.0;
double dt_calor_sec=dt_calor*seg_per_ano;

double tempo=0;


double alpha_thermal=0.5;
double comp_alpha_thermal = 1.0 - alpha_thermal;

PetscInt i_veloc=0;

PetscBool mesh_from_ascii = PETSC_FALSE; // nodes of a refined mesh from x_nodes.txt and z_nodes.txt (mesh.h)

double dx_const;
double dy_const;
double dz_const;


double e2_aux_MAX;
double e2_aux_MIN;

double H_lito;

double h_air;

double beta_max;
double ramp_begin;
double ramp_end;

PetscReal *TKe, *TCe, *TFe, *TCe_fut, *TMe, *Ttotal, *Ttotal_b;


PetscReal *T_vec_aux_ele;
PetscReal *T_vec_aux_ele_final;



double r06 = 0.7745966692414834; //sqrt(0.6)
double r8p9 = 8.0/9.0;
double r5p9 = 5.0/9.0;


PetscReal *NT;
PetscReal *NT_x;
PetscReal *NT_y;
PetscReal *NT_z;


////////

Vec v_vec;
Vec v_vec_fut;

PetscInt *indice_aux_vec_ele;

PetscReal *v_vec_aux_ele;

/////////

Mat TA, TB;
Vec Tf, Temper, Temper_0;

Vec dRho;

DM da_Thermal;

KSP T_ksp;

Vec Temper_Cond;

Vec local_FT;
Vec local_Temper;
Vec local_TC;

Vec geoq;
Vec local_geoq;

Vec geoq_rho;
Vec local_geoq_rho;

Vec geoq_H;
Vec local_geoq_H;

Vec geoq_cont;
Vec local_geoq_cont;

Vec geoq_strain;
Vec local_geoq_strain;

Vec geoq_kappa;
Vec local_geoq_kappa;

Vec geoq_strain_rate;
Vec local_geoq_strain_rate;

Vec divV;
Vec local_divV;

Vec X_depletion;
Vec local_X_depletion;

Vec dPhi;
Vec local_dPhi;

Vec Phi;
Vec local_Phi;

// position of the shallowest particle that melted since the last extraction (z = -PETSC_MAX_REAL: none)
PetscReal x_magma_high = 0.0;
PetscReal z_magma_high = -PETSC_MAX_REAL;

PetscInt magmatic_layer = 0;

PetscReal previous_magmatic_volume = 0.0;

PetscReal Ts0 = 1080.0; //oC
PetscReal dTsdP = 3.4E-3/(3300.0*10); //K/Pa
PetscReal dTsdX = 440.0; //K
PetscReal dS = 400.0; //J/kg/K

// New oceanic crust and residual mantle made at the ridges (oceanic_crust.cpp), with the solidus above
PetscBool oceanic_crust = PETSC_FALSE;
PetscInt oceanic_crust_layer = -1;
char oceanic_crust_sources[256] = "";          // mantle layers that melt, separated by commas
PetscReal oceanic_crust_max_thickness = 30.0E3; // m
PetscReal oceanic_crust_ridge_depth = 30.0E3;  // m
PetscInt oceanic_mantle_layer = -1;            // -1: the residual mantle keeps its layer
PetscReal oceanic_mantle_min_melt = 0.05;      // melt fraction

PetscReal *N_x_Gauss;
PetscReal *N_y_Gauss;
PetscReal *N_z_Gauss;

PetscInt print_visc;

Mat VA, VB, VG;
Vec Vf, Veloc, Veloc_fut,Veloc_weight,Veloc_0;

Vec Adiag;

Vec Veloc_step1, Veloc_step2;

Vec Vf_P;

Vec Pressure;
Vec Pressure_aux;

int PRESSURE_INIT=0;

DM da_Veloc;

// RK4: same partition as da_Veloc, with ghosts for the stages in the neighbor element
DM da_Veloc_adv = NULL;
Vec local_V0_adv = NULL, local_V1_adv = NULL;

KSP V_ksp;

PetscReal *Vfe;

PetscReal *Ke_veloc;
PetscReal *Ke_veloc_final;

PetscReal *Ke_veloc_general;

PetscReal *VCe;
PetscReal *VfMe;

PetscInt Verif_VG=0;

PetscInt Verif_first_veloc=0;


Vec Precon;

Vec local_Precon;

Vec rk_vec2;

Vec rk_vec;
Vec sk_vec;
Vec gs_vec;
Vec uk_vec;

Vec Veloc_Cond;


Vec zk_vec;
Vec zk_vec2;

Vec local_V;
Vec local_VC;
Vec local_FV;
Vec local_FP;
Vec local_P;
Vec local_P_aux;

Vec local_dRho;

///////

DM dmcell;

DM dms;

PetscInt particles_add_remove;

PetscInt *ppp;
PetscInt *p_remove;
PetscInt *p_i;

PetscReal *p_add_coor;
PetscReal *p_add_r;
PetscReal *p_add_r_rho;
PetscReal *p_add_r_H;
PetscInt *p_add_i;
PetscInt *p_add_layer;
PetscReal *p_add_r_strain;
PetscReal *p_add_r_strain_rate;

PetscReal *p_add_X;
PetscReal *p_add_mantle_melt;
PetscReal *p_add_dPhi;
PetscReal *p_add_Phi;

PetscInt cont_particles=0;

PetscReal epsilon_x = 1.0E-7;

unsigned int seed;

PetscInt *seed_layer;
PetscInt seed_layer_size;
PetscBool seed_layer_set = PETSC_FALSE;

PetscReal *strain_seed_layer;
PetscInt strain_seed_layer_size;
PetscBool strain_seed_layer_set = PETSC_FALSE;

PetscBool strain_seed_constant = PETSC_TRUE;
PetscBool strain_seed_constant_set = PETSC_FALSE;

PetscScalar *var_bcv_time;
PetscScalar *var_bcv_scale;
PetscInt n_var_bcv=0;
PetscInt cont_var_bcv=0;

PetscScalar *mv_time;
PetscInt n_mv=0;
PetscInt cont_mv=0;

////// Flags

PetscInt print_step_aux;

//Rescaled variables for non-dimensional scenarios
//(necessary to calculate the effective viscosity using
//dimensional pressure, temperature, strain rate and cummulative strain)
PetscInt non_dim = 0;

PetscReal h0_scaled = 1.0;
PetscReal visc0_scaled = 1.0;
PetscReal g0_scaled = 1.0;
PetscReal rho0_scaled = 1.0;
PetscReal time0_scaled;
PetscReal veloc0_scaled;
PetscReal kappa0_scaled = 1.0;
PetscReal temperature0_scaled = 1.0;

PetscReal advection_scaled;
PetscReal diffusion_scaled;
PetscReal radiogenic_scaled;
PetscReal adiabatic_scaled;

PetscReal strain_rate0_scaled;
PetscReal pressure0_scaled;

PetscReal air_threshold_density = 100.0;

// Transformation to eclogite (layers with rho_eclogite in interfaces.txt; 2D). Always in SI units and Celsius.
PetscBool eclogite_flag = PETSC_FALSE;
PetscBool reactions_flag = PETSC_FALSE;     // some layer has rho_eclogite or density_table
PetscInt *inter_density_table;              // number of the density table of each layer (0: none)
PetscBool latent_heat = PETSC_FALSE;         // latent heat of the reactions (rho_eclogite and entropy_table)
PetscInt *inter_entropy_table;              // number of the entropy table of each layer (0: none)
Vec geoq_latent_z, local_geoq_latent_z;     // J/kg/K/m, change of the entropy of the reactions with the depth, by the pressure
Vec geoq_latent_T, local_geoq_latent_T;     // J/kg/K2, change of the entropy of the reactions with the temperature
PetscReal density_table_reference = -1.0;   // kg/m3, density of the mantle of the tables (default: density_mantle)
PetscReal eclogite_pressure = 1.5E9;        // Pa, middle of the transition at eclogite_temperature
PetscReal eclogite_temperature = 600.0;     // oC
PetscReal eclogite_clapeyron = 1.5E6;       // Pa/K
PetscReal eclogite_pressure_width = 0.5E9;  // Pa, from no eclogite to 100%
PetscReal eclogite_temperature_min = 400.0; // oC, no reaction below it (metastable crust)

PetscBool export_kappa = PETSC_FALSE;

PetscBool export_lithology = PETSC_FALSE;

// surface processes
DM dmcell_s;
DM dms_s;
PetscInt dms_s_ppe = 2; // dm swarm surface number of particles per element
PetscInt buffer_s;

// Multiple sediment layer
PetscReal *sediment_layer_time;
PetscInt *sediment_layer_id;
PetscInt n_sediment_layer = 0;
PetscInt cont_sediment_layer = 0;
PetscInt active_sediment_layer;

// SP_Mode SP_SEDIMENTATION_RATE_LIMITED
PetscReal *sedimentation_rate_time;
PetscReal *sedimentation_rate_value;
PetscInt n_sedimentation_rate=0;
PetscInt cont_sedimentation_rate=0;
PetscReal sedimentation_rate = 0.0;

// Variable base level - Joao Bueno development
PetscInt variable_baselevel = 0;
PetscReal *var_bl_time;
PetscReal *var_bl_value;
PetscInt n_var_bl=0;
PetscInt cont_bl_level=0;
// Sea level is defined above

// Sedimentation parameters
PetscReal continental_slope = 2; // in degrees, but it will be converted to its tangent
PetscReal strain_sed = 0.6; // 0-1, 0:no strain accumulated in sediment layer, 1:full strain softening in sediment layer
PetscReal aggradation_rate = 0.0001; // m/y , make it as a flag or something variable over the time.
