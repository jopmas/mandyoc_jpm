"""Inputs of the Davies et al. 2D cylindrical benchmark (as in the ASPECT manual) for mandyocjll, in SI units.
python make_inputs.py OUT --case 1.1|2.1 --nx 385 --nz 33 [--sub 1.0] [--steps N] [--print N] [--tmax T*]
Nondimensional: d = 1000 km, r = 1.22..2.22, T = T/1000 C, v* = v / (kappa/d), t* = t / (d^2/kappa)."""
import argparse
from pathlib import Path
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("out"); ap.add_argument("--case", default="1.1", choices=["1.1", "2.1", "2.2", "2.3"])
ap.add_argument("--nx", type=int, default=385); ap.add_argument("--nz", type=int, default=33)
ap.add_argument("--sub", type=float, default=1.0); ap.add_argument("--steps", type=int, default=100)
ap.add_argument("--print", dest="every", type=int, default=50); ap.add_argument("--tmax", type=float, default=2.0)
ap.add_argument("--init", help="run whose last temperature is the initial one (cases 2.2 and 2.3)")
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

d, R_out = 1.0e6, 2.22e6
R_in = R_out - d
rho, g, kappa, dT, eta = 3300.0, 10.0, 1.0e-6, 1000.0, 1.0e22
Ra = {"1.1": 1.0e4, "2.1": 1.0e4, "2.2": 1.0e5, "2.3": 1.0e3}[a.case]
alpha = Ra * kappa * eta / (rho * g * dT * d**3)
free = "fixed" if a.case == "1.1" else "free"

x = np.linspace(0, 2 * np.pi * R_out, a.nx)
z = np.linspace(-d, 0, a.nz)
R, TH = np.meshgrid(R_out + z, x / R_out - np.pi, indexing="ij")
T = dT * (np.log(R_out / R) / np.log(R_out / R_in) + 0.05 * np.sin(np.pi * (R - R_in) / d) * np.cos(4 * TH))
T[0, :], T[-1, :] = dT, 0.0
if a.init:
    import zarr
    g_ = zarr.open(f"{a.init}/temperature.zarr", mode="r")
    T = np.asarray(g_["temperature"][g_["step"].shape[0] - 1])
    assert T.shape == (a.nz, a.nx), T.shape
with open(out / "input_temperature_0.txt", "w") as f:
    f.write("T1\nT2\nT3\nT4\n"); np.savetxt(f, T.ravel(), fmt="%.8f")
with open(out / "interfaces.txt", "w") as f:
    f.write("C 1.0 1.0\nrho %g %g\nH 0 0\nA 0 0\nn 0 0\nQ 0 0\nV 0 0\n" % (rho, rho))
    f.write("".join("%f\n" % (-d - 1.0e3) for _ in range(a.nx)))

year = 365.25 * 24 * 3600
p = dict(geometry="annulus", outer_radius=R_out, angular_span=360.0, remove_net_rotation=True, nx=a.nx, nz=a.nz,
         lx=2 * np.pi * R_out, lz=d, solver="direct", denok=1.0e-14, rtol=1.0e-7, particles_per_element=20,
         particles_perturb_factor=0.7, RK4="Runge-Kutta", initial_dynamic_range=False, free_surface_stab=False,
         sp_surface_tracking=False, sp_surface_processes=False, sp_mode="none",
         step_max=a.steps, time_max=a.tmax * d**2 / kappa / year, dt_max=1.0e10, sub_division_time_step=a.sub,
         step_print=a.every, viscosity_reference=eta, viscosity_max=1.0e23, viscosity_min=1.0e19,
         viscosity_per_element="constant", viscosity_mean_method="harmonic", viscosity_dependence="pressure",
         rheology_model=10 if a.case == "2.3" else 0, geoq="on", geoq_fac=1.0, interfaces_from_ascii=True, n_interfaces=1,
         temperature_from_ascii=True, velocity_from_ascii=False, print_step_files=False, export_lithology=False,
         temperature_difference=dT, thermal_expansion_coefficient=alpha, thermal_diffusivity_coefficient=kappa,
         gravity_acceleration=g, density_mantle=rho, heat_capacity=1250.0, non_linear_method="off",
         adiabatic_component="off", radiogenic_component="off",
         top_normal_velocity="fixed", top_tangential_velocity=free, bot_normal_velocity="fixed",
         bot_tangential_velocity=free, top_temperature="fixed", bot_temperature="fixed")
(out / "param.txt").write_text("".join(f"{k:36s}= {v}\n" for k, v in p.items()))
print(f"case {a.case}: alpha = {alpha:.5g}, mesh {a.nx} x {a.nz}, sub = {a.sub}")
