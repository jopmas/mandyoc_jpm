"""Surface tracking, surface diffusion and melt extraction in the annulus: C++ vs Julia, and against Cartesian.

The scenario of ../magmatism (upper mantle with sticky air, crust, lithosphere thinned to 40 km, asthenosphere that
melts by decompression, rheology_model = 19, FSSA), with sp_surface_tracking, sp_surface_processes (sp_mode =
diffusion) and magmatism_extraction = on: at the output steps the new melt goes to the surface as a Gaussian, and
the air below the new surface becomes the upper crust (magmatic_layer = 3). 20 steps, dt fixed by dt_max.

python make_inputs.py OUTDIR [--cartesian] [--radius R_KM] [--span DEGREES] [--nx NX] [--center FRACTION] [--steps N]

  --cartesian      the same box (Lx = the arc at the outer radius) in Cartesian geometry
  --radius         outer radius (km, default 6371); a large radius tends to the Cartesian case
  --span           angular span (degrees, default 30; 360 is the full ring)
  --nx             nodes in x (default: elements of about 10 km)
  --center         position of the thinning as a fraction of Lx (default 0.5; 0 straddles the seam of the full ring)
"""
import argparse
import os
import sys

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("out"); ap.add_argument("--cartesian", action="store_true"); ap.add_argument("--radius", type=float, default=6371.0)
ap.add_argument("--span", type=float, default=30.0); ap.add_argument("--nx", type=int, default=0)
ap.add_argument("--center", type=float, default=0.5); ap.add_argument("--steps", type=int, default=20)
a = ap.parse_args()
model = 19
out = a.out
os.makedirs(out, exist_ok=True)

R_out, depth, span = a.radius * 1e3, 700.0e3, a.span
lx = R_out * np.deg2rad(span)
Nx, Nz = (a.nx or int(round(lx / 10e3)) + 1), 71
x = np.linspace(0, lx, Nx)
z = np.linspace(-depth, 0, Nz)

air, uc, lc = 40.0e3, 20.0e3, 15.0e3
dxc = x - a.center * lx
if span >= 360.0:
    dxc -= lx * np.round(dxc / lx)              # the full ring: the shortest way around
lab = 130.0e3 - 90.0e3 * np.exp(-(dxc / 200.0e3) ** 2)     # depth of the lithosphere below the surface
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

geom = "" if a.cartesian else f"""geometry                            = annulus
outer_radius                        = {R_out}
angular_span                        = {span}
"""
params = f"""# {"Cartesian box" if a.cartesian else f"Annulus, {span} degrees, R = {R_out / 1e3:g} km"}: surface diffusion and melt extraction, rheology_model = {model}
{geom}nx                                  = {Nx}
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
periodic_boundary                   = {"True" if span >= 360.0 and not a.cartesian else "False"}
high_kappa_in_asthenosphere         = False
basal_heat                          = 0.0
sp_surface_tracking                 = True
sp_surface_processes                = True
sp_mode                             = diffusion
sp_d_c                              = 1.0
a2l                                 = True
sea_level                           = 0.0
free_surface_stab                   = True
theta_FSSA                          = 0.5
sticky_blanket_air                  = True

step_max                            = {a.steps}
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
magmatism_extraction                = on
magmatic_layer                      = 3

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
with open(f"{out}/sediment_layers.txt", "w") as f:  # no change in time; the air below the surface becomes upper crust
    f.write("0\n3\n")
print(f"surface, {'cartesian' if a.cartesian else f'annulus {span} deg, R = {R_out / 1e3:g} km'}, rheology_model {model}: {Nx} x {Nz}, Lx = {lx / 1e3:.0f} km")
