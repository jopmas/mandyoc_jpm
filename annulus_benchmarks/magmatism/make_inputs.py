"""C++ vs Julia in the annulus with magmatism (melting and latent heat) and without melt extraction.

The scenario of ../nonlinear_rheology (30 degree segment of the upper mantle, sticky air, crust, lithosphere,
asthenosphere, rheology_model = 19, FSSA), with the lithosphere thinned from 130 km to 40 km at the centre so that
the asthenosphere melts by decompression: the solidus of mandyoc (Ts0 = 1080 C + 3.4 C/km, the defaults) is below
the temperature between about 40 and 73 km depth. magmatism = on, magmatism_extraction = off (the extraction needs
sp_surface_tracking, which is not available in the annulus). 20 steps, dt fixed by dt_max.

python make_inputs.py OUTDIR
"""
import os
import sys

import numpy as np

model = 19
out = sys.argv[1]
os.makedirs(out, exist_ok=True)

R_out, depth, span = 6371.0e3, 700.0e3, 30.0
lx = R_out * np.deg2rad(span)
Nx, Nz = 335, 71
x = np.linspace(0, lx, Nx)
z = np.linspace(-depth, 0, Nz)

air, uc, lc = 40.0e3, 20.0e3, 15.0e3
lab = 130.0e3 - 90.0e3 * np.exp(-((x - lx / 2) / 200.0e3) ** 2)     # depth of the lithosphere below the surface
surface = -air * np.ones(Nx)
interfaces = [surface - lab, surface - uc - lc, surface - uc, surface]  # bases of litho mantle, lower crust, upper crust, air

# layers from the bottom: asthenosphere, lithospheric mantle, lower crust, upper crust, air
with open(f"{out}/interfaces.txt", "w") as f:
    f.write("C 1.0 1.0 1.0 1.0 1.0\n")
    f.write("rho 3378.0 3354.0 2800.0 2700.0 1.0\n")
    f.write("H 0.0 9.0e-12 2.857142857142857e-10 9.25925925925926e-10 0.0\n")
    f.write("A 1.393e-14 2.4168e-15 8.574e-28 8.574e-28 1.0e-18\n")
    f.write("n 3.0 3.5 4.0 4.0 1.0\n")
    f.write("Q 429.0e3 540.0e3 222.0e3 222.0e3 0.0\n")
    f.write("V 15.0e-6 25.0e-6 0.0 0.0 0.0\n")
    for i in range(Nx):
        f.write(" ".join("%.1f" % l[i] for l in interfaces) + "\n")

# temperature: 0 in the air, linear in the lithosphere to 1300 C at its base, then +0.4 C/km
Z, X = np.meshgrid(z, x, indexing="ij")
d = -(Z - surface[None, :])                     # depth below the surface
L = lab[None, :] * np.ones_like(Z)
T = np.where(d <= 0, 0.0, np.where(d < L, 1300.0 * d / L, 1300.0 + 0.4e-3 * (d - L)))
with open(f"{out}/input_temperature_0.txt", "w") as f:
    f.write("T1\nT2\nT3\nT4\n")
    np.savetxt(f, T.ravel(), fmt="%.6f")

params = f"""# Annulus, magmatism without extraction, rheology_model = {model}: 30 degree segment of the upper mantle, sticky air, FSSA
geometry                            = annulus
outer_radius                        = {R_out}
angular_span                        = {span}
nx                                  = {Nx}
nz                                  = {Nz}
lx                                  = {lx:.6f}
lz                                  = {depth}

solver                              = direct
denok                               = 1.0e-15
particles_per_element               = 20
particles_perturb_factor            = 0.0
rtol                                = 1.0e-7
RK4                                 = Euler
Xi_min                              = 1.0e-7
random_initial_strain               = 0.0
pressure_const                      = -1.0
initial_dynamic_range               = True
periodic_boundary                   = False
high_kappa_in_asthenosphere         = False
basal_heat                          = 0.0
sp_surface_tracking                 = False
sp_surface_processes                = False
sp_mode                             = none
free_surface_stab                   = True
theta_FSSA                          = 0.5
sticky_blanket_air                  = True

step_max                            = 20
time_max                            = 100.0e6
dt_max                              = 5.0e3
step_print                          = 5
sub_division_time_step              = 0.5
print_step_files                    = False
export_lithology                    = False

viscosity_reference                 = 1.0e26
viscosity_max                       = 1.0e25
viscosity_min                       = 1.0e18
viscosity_per_element               = constant
viscosity_mean_method               = arithmetic
viscosity_dependence                = pressure
rheology_model                      = {model}
non_linear_method                   = on
geoq                                = on
geoq_fac                            = 100.0

interfaces_from_ascii               = True
n_interfaces                        = 4
temperature_from_ascii              = True
velocity_from_ascii                 = False

temperature_difference              = 1500.
thermal_expansion_coefficient       = 3.28e-5
thermal_diffusivity_coefficient     = 1.0e-6
gravity_acceleration                = 10.0
density_mantle                      = 3300.
heat_capacity                       = 1250.
adiabatic_component                 = on
radiogenic_component                = on
magmatism                           = on
magmatism_extraction                = off

top_normal_velocity                 = fixed
top_tangential_velocity             = free
bot_normal_velocity                 = fixed
bot_tangential_velocity             = free
left_normal_velocity                = fixed
left_tangential_velocity            = free
right_normal_velocity               = fixed
right_tangential_velocity           = free

top_temperature                     = fixed
bot_temperature                     = fixed
left_temperature                    = free
right_temperature                   = free
"""
with open(f"{out}/param.txt", "w") as f:
    f.write(params)
print(f"magmatism, rheology_model {model}: {Nx} x {Nz}, Lx = {lx / 1e3:.0f} km")
