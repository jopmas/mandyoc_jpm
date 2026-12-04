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
| `cpp_vs_julia_ring/` | C++ vs Julia, full ring, constant viscosity, Ra = 1e5, 10 steps |
| `performance/` | Wall time of C++ and Julia, full ring, 4 ranks |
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
```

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
