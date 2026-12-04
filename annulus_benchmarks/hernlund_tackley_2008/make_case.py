"""Inputs of the benchmark cases of Hernlund and Tackley (2008, PEPI 171, 48-54), Tables 1-4, rows "Scaled cylindrical".

The paper compares 2D annuli with a 3D spherical shell of radii r_i = 1.22 D and r_o = 2.22 D (D = shell thickness,
r_i/r_o = 0.55). The 2D cylindrical annulus (geometry = annulus in mandyoc) uses the scaling of van Keken (2001):
same thickness and r_o/r_i = (2.22/1.22)^2, so r_i = 0.4327 D and r_o = 1.4327 D.

Boussinesq, free slip at both boundaries (the net rotation is removed), T' = 0 at the top.
  basal heating:    T' = 1 at the bottom, Ra = rho alpha g dT D^3/(kappa eta0)
  internal heating: insulating bottom, H' = rho H D^2/(k dT) (volumetric), Ra x H' is the internal-heating Ra
  viscosity:        constant, or eta' = exp[13.8156 (0.5 - T')] (6 orders of magnitude); Ra is then defined with the
                    viscosity at T' = 0.5. In mandyoc: rheology_model = 10, eta = eta_ref exp(-6.907755 T/1000 C),
                    which is the same law with dT = 2000 C and eta_ref = 1000 eta(T' = 0.5).
Resolution of the paper: 32 radial points x 256 points per 2 pi (64 x 512 for the isoviscous Ra = 1e6 cases).

python make_case.py CASE OUTDIR      (CASE: one of CASES below)
"""
import os
import sys

import numpy as np

# name: heating, viscosity, Ra, H', nx-1 (around), nz-1 (radial), t_end (in D^2/kappa), <v_rms> of the paper
# (scaled cylinder, in kappa/D; used only to choose step_print). The runs of the Ra = 1e6 cases were stopped at
# these t_end (their param.txt had a time_max twice as long, and step_print for it)
CASES = {
    "A4": ("basal", "const", 1e4, 0.0, 256, 32, 0.30, 35.6),
    "A5": ("basal", "const", 1e5, 0.0, 256, 32, 0.15, 165.0),
    "A6": ("basal", "const", 1e6, 0.0, 512, 64, 0.01, 613.0),
    "B5": ("basal", "T", 1e5, 0.0, 256, 32, 0.10, 495.0),
    "B6": ("basal", "T", 1e6, 0.0, 256, 32, 0.015, 1850.0),
    "C4": ("internal", "const", 1e4, 3.4, 256, 32, 0.40, 22.8),
    "C5": ("internal", "const", 1e5, 6.6, 256, 32, 0.20, 77.0),
    "C6": ("internal", "const", 1e6, 14.0, 512, 64, 0.02, 268.0),
    "D5": ("internal", "T", 1e5, 5.0, 256, 32, 0.20, 148.0),
    "D6": ("internal", "T", 1e6, 10.0, 256, 32, 0.03, 650.0),
}
N_OUTPUTS = 300                                   # outputs per run (time series of Nu, v_rms, <T>)
D = 2890.0e3                                      # shell thickness (m)
RI_SPHERE, RO_SPHERE = 1.22, 2.22
RI = 1.0 / ((RO_SPHERE / RI_SPHERE) ** 2 - 1.0)   # van Keken (2001): r_o/r_i = (2.22/1.22)^2, r_o - r_i = 1
RO = RI + 1.0
rho, g, alpha, kappa, cp, dT = 3300.0, 10.0, 3.0e-5, 1.0e-6, 1250.0, 2000.0
YEAR = 365.0 * 24 * 3600.0                        # the year of mandyoc (seg_per_ano)
TIME_UNIT = D**2 / kappa / YEAR                    # D^2/kappa in years


def write_case(name, out):
    heating, visc, Ra, H, nel_x, nel_z, t_end, vrms = CASES[name]
    os.makedirs(out, exist_ok=True)
    R_out = RO * D
    Nx, Nz = nel_x + 1, nel_z + 1
    eta_half = rho * g * alpha * dT * D**3 / (kappa * Ra)       # viscosity at T' = 0.5 (constant viscosity: eta0)
    if visc == "const":
        eta_ref, model, vmin, vmax = eta_half, 0, 0.1 * eta_half, 10.0 * eta_half
    else:
        eta_ref, model = 1.0e3 * eta_half, 10                   # eta_ref exp(-6.907755 * 1000/1000) = eta_half
        vmin, vmax = 0.5e-6 * eta_ref, 2.0 * eta_ref
    H_mass = H * cp * kappa * dT / D**2                         # W/kg: rho H_mass D^2/(k dT) = H'

    x = np.linspace(0, 2 * np.pi * R_out, Nx)
    z = np.linspace(-D, 0, Nz)
    theta = x / R_out - np.pi
    s = (z + D) / D                                             # 0 at the bottom, 1 at the top
    S, TH = np.meshgrid(s, theta, indexing="ij")
    r = (RI + S)
    if heating == "basal":
        T = np.log(RO / r) / np.log(RO / RI)                    # conduction between the boundaries
    else:
        T = 0.5 * H * (1.0 - S**2) / 3.0                        # rough internal-heating profile, T' = 0 at the top
        T = np.minimum(T, 0.6)
    T = T + 0.05 * np.sin(np.pi * S) * (np.cos(4 * TH) + 0.3 * np.sin(7 * TH) + 0.1 * np.cos(11 * TH))
    T[-1, :] = 0.0
    if heating == "basal":
        T[0, :] = 1.0
    T = np.clip(T, 0.0, 1.0) * dT

    with open(f"{out}/interfaces.txt", "w") as f:
        f.write("C 1.0 1.0\nrho %g %g\nH %.6e %.6e\nA 0.0 0.0\nn 0.0 0.0\nQ 0.0 0.0\nV 0.0 0.0\n" % (rho, rho, H_mass, H_mass))
        for _ in range(Nx):
            f.write("%f\n" % (-D - 1.0e3))
    with open(f"{out}/input_temperature_0.txt", "w") as f:
        f.write("T1\nT2\nT3\nT4\n")
        np.savetxt(f, T.ravel(), fmt="%.8f")

    t_max = t_end * TIME_UNIT
    # dt = 0.1 dx/(v_max sub_division_time_step) = 0.5 dx/v_max, dx = arc at the inner radius; v_max ~ 3 v_rms
    # (with 1.0 dx/v_max an RK4 stage can move more than the 2 ghost elements while the convection starts)
    steps = t_end / (0.5 * 2 * np.pi * RI / nel_x / (3 * vrms))
    step_print = max(1, int(steps / N_OUTPUTS))
    params = f"""# Hernlund and Tackley (2008), case {name}: {heating} heating, viscosity {visc}, Ra = {Ra:g}, H' = {H:g}
# scaled cylinder: r_i = {RI:.5f} D, r_o = {RO:.5f} D; t_end = {t_end} D^2/kappa
geometry                            = annulus
outer_radius                        = {R_out:.6f}
angular_span                        = 360.0
remove_net_rotation                 = True
nx                                  = {Nx}
nz                                  = {Nz}
lx                                  = {2 * np.pi * R_out:.6f}
lz                                  = {D}

solver                              = direct
denok                               = 1.0e-12
particles_per_element               = 9
particles_perturb_factor            = 0.7
rtol                                = 1.0e-7
RK4                                 = Runge-Kutta
initial_dynamic_range               = False
free_surface_stab                   = False
sp_surface_tracking                 = False
sp_surface_processes                = False
sp_mode                             = none

step_max                            = 10000000
time_max                            = {t_max:.6e}
dt_max                              = {t_max / 200:.6e}
step_print                          = {step_print}
print_step_files                    = False
export_lithology                    = False
sub_division_time_step              = 0.2

viscosity_reference                 = {eta_ref:.6e}
viscosity_max                       = {vmax:.6e}
viscosity_min                       = {vmin:.6e}
viscosity_per_element               = constant
viscosity_mean_method               = harmonic
viscosity_dependence                = pressure
rheology_model                      = {model}
geoq                                = on
geoq_fac                            = 1.0

interfaces_from_ascii               = True
n_interfaces                        = 1
temperature_from_ascii              = True
velocity_from_ascii                 = False

temperature_difference              = {dT}
thermal_expansion_coefficient       = {alpha}
thermal_diffusivity_coefficient     = {kappa}
gravity_acceleration                = {g}
density_mantle                      = {rho}
heat_capacity                       = {cp}
non_linear_method                   = off
adiabatic_component                 = off
radiogenic_component                = {"on" if heating == "internal" else "off"}

top_normal_velocity                 = fixed
top_tangential_velocity             = free
bot_normal_velocity                 = fixed
bot_tangential_velocity             = free

top_temperature                     = fixed
bot_temperature                     = {"fixed" if heating == "basal" else "free"}
"""
    with open(f"{out}/param.txt", "w") as f:
        f.write(params)
    with open(f"{out}/case.txt", "w") as f:
        f.write(f"name {name}\nheating {heating}\nviscosity {visc}\nRa {Ra}\nH {H}\nri {RI}\nro {RO}\nD {D}\n"
                f"dT {dT}\nkappa {kappa}\ntime_unit_years {TIME_UNIT}\nt_end {t_end}\n")


if __name__ == "__main__":
    write_case(sys.argv[1], sys.argv[2])
