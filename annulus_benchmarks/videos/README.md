# Vídeos dos cenários de validação do anel (Julia, mandyocjll)

Gerados com `make_video.py` (requer o ambiente tapioca: ffmpeg com libx264). Rodadas com o FSSA nominal (corrigido) do Julia, 4 ranks.

| vídeo | cenário | rodada |
|---|---|---|
| `conv.mp4` | convecção, anel completo, reologia 0 (Ra≈1e5), 295 Myr | `cpp_vs_julia_ring/input`, `step_max=400`, `step_print=5` |
| `r19.mp4` | reologia não linear 19, setor de 30° | `nonlinear_rheology/make_inputs.py 19`, 100 passos |
| `seca.mp4` | setor com difusão da superfície + extração de magma | `surface/make_inputs.py --center 0.501 --steps 150` |
| `ring0a.mp4` | anel completo (360°), afinamento sobre a emenda (x=0) | `surface/make_inputs.py --span 360 --nx 1001 --steps 60 --center 0.00033` |

```
python make_video.py RUN conv.mp4 --kind ring --title "..."
python make_video.py RUN r19.mp4 --kind box --fields temperature viscosity speed --halfwidth 1700 --fps 6
python make_video.py RUN seca.mp4 --kind box --fields temperature viscosity Phi --center 0.5 --halfwidth 700 --fps 6
python make_video.py RUN ring0a.mp4 --kind box --fields temperature viscosity Phi --center 0.00033 --halfwidth 700 --fps 3
```
Hernlund & Tackley não foi incluído (milhares de passos, horas por rodada).
