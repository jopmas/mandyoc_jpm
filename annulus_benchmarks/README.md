# Annulus geometry: benchmarks and C++ vs Julia comparisons

Results of the tests of `geometry = annulus` (branch `spherical_shell` of `jopmas/mandyoc_jpm` and of
`jopmas/mandyocjll`). The report, in Portuguese, is `../spherical_shell_doc/anel_mandyoc.pdf`.

Kept in git: inputs (or the scripts that make them), scripts, logs, time series and tables (`.csv`, `.md`) and
figures. The raw outputs (`*.zarr` of mandyocjll, `*_<step>.txt` of the C++ code) are several GB for the
Hernlund and Tackley cases; they are not kept (`.gitignore`) and are regenerated with the scripts below.

| Folder | What |
|---|---|
| `hernlund_tackley_2008/` | Benchmark of Hernlund and Tackley (2008, PEPI 171, 48-54), Tables 1-4, rows "Scaled cylindrical": basal and internal heating, constant and temperature-dependent viscosity, Ra = 1e4 to 1e6; both codes |
| `nonlinear_rheology/` | C++ vs Julia with `rheology_model` 9 and 19 (the rheologies of the group): 30 degree segment of the upper mantle with sticky air, crust, lithosphere and asthenosphere |
| `magmatism/` | C++ vs Julia with magmatism (melting, latent heat), without extraction: the segment of `nonlinear_rheology` with a thinner lithosphere; the same case in Cartesian geometry shows the same differences |
| `surface/` | Surface tracking, surface diffusion, melt extraction and FastScape in the annulus: C++ vs Julia in a 30 degree segment, annulus vs box (Julia, also with a radius of 1e6 km), FastScape in a segment (Julia), and the full ring with the thinning at the center and across the seam (Julia) |
| `cpp_vs_julia_ring/` | C++ vs Julia, full ring, constant viscosity, Ra = 1e5, 10 steps |
| `performance/` | Wall time of C++ and Julia: full ring with constant viscosity, 4 ranks (`run_benchmark.sh`); the rheology 19 cases of `surface/` (30 degree segment, 1 rank; full ring, 4 ranks; `run_nonlinear.sh`) |
| `example_julia_400_steps/` | The example `mandyocjll/examples/annulus_mantle_convection`, 400 steps |
| `compare_cpp_julia.py` | Largest relative difference between the outputs of the two codes, per step and field |

## Hernlund and Tackley (2008)

```bash
cd hernlund_tackley_2008
python make_case.py A5 runs/A5/input                 # inputs of one case (A4 ... D6, see make_case.py)
MPIEXEC=mpiexec bash run_case.sh A5 cpp runs 2       # C++ (needs at least 2 ranks: the ring is periodic)
bash run_case.sh A5 jl runs 2                        # Julia
python analyze.py runs/A5/cpp results/A5_cpp.csv     # time series: Nu_top, Nu_bot, Nu_vol, v_rms, <T>
python summarize.py runs results                     # summary.csv, summary.md, time_series.png
python latex_table.py results/summary.csv results/table.tex   # the table of the report
```

Runs that have not reached a statistically steady state are continued from their last temperature field (the
only state that evolves here: one material, viscosity from T), each code from its own field:

```bash
python continue_case.py B6 runs/B6/cpp runs_cont/B6/input 0.015   # 0.015 D^2/kappa more
bash run_case.sh B6 cpp runs_cont 2
python analyze.py runs_cont/B6/cpp runs_cont/B6/cpp.csv           # times start where the first run ended
python merge_runs.py merged runs runs_cont                        # one series per case and code
python summarize.py merged results
```

`results/series/` has the merged time series of every case and code; `results/runs.md` lists the legs of each
run and the machine that ran it.

The paper compares 2D annuli with a 3D spherical shell of radii 1.22 D and 2.22 D. The cylindrical annulus of
mandyoc is compared with the "scaled cylindrical" rows: the radii of van Keken (2001), r_i = 0.4327 D and
r_o = 1.4327 D (same thickness, r_o/r_i = (2.22/1.22)^2). The temperature-dependent viscosity of the paper,
eta' = exp[13.8156 (0.5 - T')], is `rheology_model = 10` with dT = 2000 C.

## Nonlinear rheologies

```bash
cd nonlinear_rheology
python make_inputs.py 19 runs/r19/input   # or 9
# run both codes in copies of runs/r19/input (add "fssa_legacy = True" to the Julia param.txt to use the FSSA
# term of the C++ code), then
python ../compare_cpp_julia.py runs/r19/cpp runs/r19/jl results/rheology_19.csv
python plot.py runs/r19/jl 10 results/rheology_19_step10.png
```

## Magmatism without extraction

```bash
cd magmatism
python make_inputs.py runs/input
# run both codes in copies of runs/input (Julia with "fssa_legacy = True"), then
python ../compare_cpp_julia.py runs/cpp runs/jl results/annulus.csv velocity temperature pressure viscosity strain_rate Phi dPhi X_depletion
# the Cartesian case: the same param.txt without the lines geometry, outer_radius and angular_span
```

## Surface, melt extraction and FastScape

```bash
cd surface
python make_inputs.py inputs/seca --center 0.501            # 30 degree segment; --cartesian for the box
python make_inputs.py inputs/big --radius 1e6 --span 0.191113  # large radius, the same Lx: tends to the box
python make_inputs.py inputs/ring --span 360 --nx 1001 --steps 10             # full ring (Julia only)
python make_inputs.py inputs/ring0 --span 360 --nx 1001 --steps 10 --center 0 # the same, thinning across the seam
python make_inputs.py inputs/ringa --span 360 --nx 1001 --steps 10 --center 0.50033  # both moved by 1/3 of an element
python make_inputs.py inputs/ring0a --span 360 --nx 1001 --steps 10 --center 0.00033 # (no tie in the extraction)
bash run.sh seca cpp 1; bash run.sh seca jl 1               # run.sh CASE CODE NP (Julia with fssa_legacy = True)
python ../compare_cpp_julia.py seca_cpp seca_jl results/seca_cpp_vs_julia.csv velocity temperature pressure viscosity strain_rate Phi X_depletion
python compare_surface.py seca_cpp seca_jl results/seca_surface_cpp_vs_julia.csv   # surface and extractions (any pair of runs)
python compare_ring_shift.py ring_jl ring0_jl results/ring_center_vs_seam.csv      # full ring, rotated by half a ring
python compare_ring_shift.py ringa_jl ring0a_jl results/ringa_center_vs_seam.csv   # the same, without the tie
python plot_surface.py results/surface_steps.png 5,10,20 "C++=seca_cpp" "Julia=seca_jl"
```

`--center 0.501` moves the thinning by 1/3 of an element: with it exactly at the center, the two shallowest melted
particles are mirror images, and which one the C++ code takes for the extraction depends on the rounding (see the
report). FastScape: the same inputs with `sp_mode = fastscape` (`fsa`, `fsc`). `logs/runs.txt` lists every run, in
order, including the reruns after the fixes; `logs/` has the logs of the final runs.

`ringnsnl`/`ring0nsnl` (`results/ringnsnl_center_vs_seam.csv`): `ringns`/`ring0ns` with `step_max = 0`,
`magmatism = off` and `free_surface_stab = False`, the nonlinear solve alone (rheology 19, with the ramp). It isolates
bug 35 (the pinned node of the free-slip ring): 0.5% in `u` before the fix, 6e-10 after. `results/ringft_*` and
`results/ringnf_*` are from before the fix, step 0 only: with a no-slip base (exact, no pinned node) and without the FSSA (the same
0.5% as with it).
