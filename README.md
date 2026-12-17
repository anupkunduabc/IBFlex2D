# IBFlex2D

[![tests](https://github.com/anupkunduabc/IBFlex2D/actions/workflows/tests.yml/badge.svg)](https://github.com/anupkunduabc/IBFlex2D/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25143867.svg)](https://doi.org/10.5281/zenodo.25143867)

**An immersed-boundary solver for flow-induced deformation of thin elastic plates (2D, incompressible, laminar): a plate attached to a cylinder in a channel, or a free flag in a uniform stream.**

IBFlex2D solves the incompressible Navier–Stokes equations on a uniform Cartesian grid. It couples them to a geometrically nonlinear Euler–Bernoulli beam through an immersed-boundary method. It reproduces the Turek–Hron (2006) FSI benchmarks (steady and oscillating), supports a pulsatile inflow for lock-in studies (Kundu et al., 2017), and simulates a free flag without the cylinder (Huang et al., 2007). The whole code is about 650 lines of NumPy/SciPy, with no compiled extensions and no meshing.

## Method

| Part | Discretisation |
|---|---|
| Fluid | Staggered (MAC) grid, central differences, 2nd-order Adams–Bashforth, Chorin projection; verified 2nd order on a Taylor–Green vortex |
| Pressure | Direct Poisson solve with a 2D discrete cosine transform (Neumann boundaries), O(N log N) |
| Cylinder (optional) | Direct forcing on grid faces inside the cylinder |
| Plate | Extensible, geometrically nonlinear Euler–Bernoulli beam, plane-strain stiffness, explicit sub-cycling; clamped or pinned leading edge |
| Coupling | Roma 3-point delta function. Feedback forcing on markers placed on the plate outline (thickness *h*), with force and moment transfer to the beam; or on the centre line for a thin filament (`thick=False`) |
| Enclosed fluid | `implicit` (beam mass (ρs − ρf)h, for ρs > ρf), `mask` (volume forcing) or `none` (steady states) |
| Boundaries | Channel (parabolic or uniform inflow, no-slip or free-slip walls, convective outflow) or closed free-slip box |

## Installation

```bash
git clone https://github.com/anupkunduabc/IBFlex2D.git
cd IBFlex2D
pip install -e .            # needs numpy, scipy, matplotlib (ffmpeg only for animations)
python -m pytest -q         # 7 unit tests, about 5 s
python -m ibflex2d run ST-2D2 --ny 64 --out out_quick   # quick test run (~20 s)
python test_run/compare.py out_quick/summary.json test_run/quick/summary.json   # prints PASS
```

The full test run (FSI2, about 7 min) is described in `test_run/README.md`. The same checks run automatically on every commit (`.github/workflows/tests.yml`).

## Quick start

```bash
ibflex2d list                                   # predefined cases
ibflex2d run FSI2 --ny 128                      # Turek-Hron FSI2, about 7 min on one core
ibflex2d run FSI1 --ny 128 --window 1           # Turek-Hron FSI1, steady deflection
ibflex2d run FSI2 --set K=0.4 --set St_f=0.4    # pulsatile inflow
ibflex2d run FLAG-H07 --window 10               # free flag in a uniform stream, about 4 min (10 s window: the flapping period exceeds the default 3 s)
```

### Animations

Store fields during a run, then turn them into an MP4 (needs ffmpeg):

```bash
ibflex2d run FSI2 --set T_end=13.5 --set field_dt=0.02 --set field_from=10.5 --out results/fsi2
python examples/animate.py results/fsi2/fields.npz fsi2.mp4 --xlim 0 1.6

ibflex2d run FLAG-H07 --window 10 --set field_dt=0.05 --set field_from=22 --out results/flag
python examples/animate.py results/flag/fields.npz flag.mp4 --xlim 4.5 11 --ylim 2 6 --vmax 6
```

The video shows the vorticity with the plate drawn to scale and the tip displacement traced underneath. Ready-made videos of both cases are in `supplementary/`.

### Options

Every field of `ibflex2d.Config` can be overridden with `--set key=value`, for example the grid, `U_mean`, `nu`, `rho_s`, `E`, `L_plate`, `h`, `K`, `St_f`, `cfl` and the coupling gains `ca` and `cb`. Options for other configurations:

| Field | Values | Meaning |
|---|---|---|
| `body` | `cylinder`, `none` | with `none` the plate root is fixed at (`xc`, `yc`) |
| `inflow` | `parabolic`, `uniform` | inlet profile with mean (or uniform) velocity `U_mean` |
| `walls` | `noslip`, `slip` | top and bottom channel walls |
| `domain` | `channel`, `box` | `box`: closed box with free-slip walls (verification) |
| `root` | `clamped`, `pinned` | leading-edge condition |
| `theta0` | angle [rad] | initial plate inclination |
| `g_x` | acceleration | streamwise gravity on the plate mass |
| `EI`, `EA`, `mu_l` | > 0 | bending and axial stiffness and line density, overriding `E`, `h`, `rho_s` |
| `thick` | `True`, `False` | markers on the outline, or on the centre line (thin filament) |
| `tip_spacing` | default 1.25 | tip-face marker spacing in grid cells (keep ≥ 1) |

Outputs go in `results/<case>_ny<ny>/`:
- `summary.json`: configuration and statistics (mean ± amplitude, frequency, Ytip/D, Stp, Cd, Cl; for the flag the length scale is L),
- `history.csv`: tip position and forces versus time,
- optionally `fields.npz` (velocity and pressure fields and plate shapes, with `--set field_dt=...`).

Python API:

```python
from ibflex2d import Config, Simulation, CASES, summarize
sim = Simulation(Config(**CASES["FSI2"], ny=128))
sim.run()
print(summarize(sim, window=3.0)["uy"])
```

## Files and directory structure

| Path | Contents |
|---|---|
| `ibflex2d/solver.py` | `Config` (all parameters, SI defaults) and `Simulation`: fluid solver, beam, immersed-boundary coupling, time loop |
| `ibflex2d/cases.py` | predefined cases (Schäfer–Turek 2D-2, Turek–Hron CFD2/3 and FSI1–3, Kundu et al. 2017, free flag of Huang et al. 2007) and reference values |
| `ibflex2d/post.py` | statistics (mean ± amplitude, frequency, rms) and optional low-pass filtering |
| `ibflex2d/cli.py`, `__main__.py` | command-line interface (`ibflex2d run`, `ibflex2d list`) |
| `tests/` | unit tests (pytest) |
| `test_run/` | sample input and reference output of a quick and a full test run, and `compare.py` |
| `examples/` | FSI2 through the Python API, pulsatile lock-in, animation of stored fields |
| `validation/` | `run_all.sh`, `run_dt_study.sh`, `run_domain_study.sh` (rerun every case of the paper), `verify_taylor_green.py`, `make_tables.py`, `make_figures.py`, `runs/` (outputs used in the paper), `figures/`, `openfoam/` (independent OpenFOAM reference case) |
| `paper/` | LaTeX source of the CPC manuscript; numbers and tables are generated by `validation/make_tables.py` |
| `supplementary/` | Videos S1 (FSI2) and S2 (free flag) |
| `.github/workflows/` | continuous integration |
| `CITATION.cff`, `LICENSE`, `pyproject.toml`, `requirements.txt` | citation metadata, GPL-3.0 licence, packaging |

## Units

All inputs are SI quantities divided by the fluid density (ρf = 1). For example, the Turek–Hron plate with E = 1.4 MPa in water is `E=1400`, and ρs = 10⁴ kg/m³ is `rho_s=10`. Forces are reported per metre of depth, multiplied back by `rho_f_SI` (default 1000). The flag case is non-dimensional (L = U = ρf = 1, `rho_f_SI=1`).

## Validation and accuracy

`validation/run_all.sh` reruns every case in the paper (about 2.5 h on 4 cores), `validation/verify_taylor_green.py` repeats the convergence test, and `validation/make_tables.py` and `validation/make_figures.py` regenerate the tables, numbers and figures. Main results (default settings unless stated; full tables in the paper):

| Case | Quantity | IBFlex2D | Reference |
|---|---|---|---|
| Taylor–Green vortex (fluid only) | order of accuracy | 1.98 | 2 |
| Schäfer–Turek 2D-2 (cylinder) | St | 0.301–0.303 (4 grids) | 0.295–0.305 |
| | C_D,max / C_L,max | 3.25–3.35 / 0.95–1.00 | 3.22–3.24 / 0.99–1.01 |
| Turek–Hron FSI1 (steady) | tip u_y | 0.822 mm (+0.2 %) | 0.821 mm |
| | drag / lift | 14.25 / 0.764 N/m | 14.30 / 0.764 N/m |
| Turek–Hron FSI2 | frequency | 1.98 Hz | 2.0 Hz |
| | tip u_y amplitude | −8 % (Δt₀, ny = 160); about −14 % extrapolated to Δt → 0 | 80.6 mm |
| | drag mean ± amplitude | +1 % / −3 % (Δt₀, ny = 160) | 208.8 ± 73.8 N/m |
| Kundu et al. 2017, Re = 200 | Ytip/D, Stp | 0.83, 0.207 | 0.89, 0.20 |
| Kundu et al. 2017, ρs = 5 | Ytip/D, Stp | 0.36, 0.231 | 0.45, 0.23 |
| Pulsatile lock-in (K = 0.4, St_f = 0.4) | rms tip increase | +14 % | +16 % |
| Free flag (Huang et al. 2007), L/Δx = 48–96 | A/L | 0.371–0.391 | 0.35–0.38 (4 studies) |
| | St = fL/U | 0.316–0.318 | 0.30–0.32 |

**Validated within a few percent**
- steady deflection and forces (FSI1),
- oscillation frequency and mode, for the plate behind the cylinder and the free flag,
- response regimes (self-sustained oscillation, lock-in, no beating),
- trends with Re, ρs and pulsatile forcing.

**Underpredicted (plate behind the cylinder)**
- Oscillation amplitude, and it depends on the time step (observed order about 0.6). Run a Δt study (`--set cfl=0.15`, `--set cfl=0.075`) before using amplitudes or forces quantitatively.

**Domain size (free flag)**
- The flag amplitude depends on the domain: with the inlet only 1.5 L upstream and a 4 L wide channel it is about 8 % above the published range. The default domain (12 L × 8 L, inlet 6 L upstream) is large enough.

**Not validated (known limitations)**
- Light oscillating plates (ρs/ρf ≈ 1, FSI3): frequency within 2 %, but mean drag about 29 % and lift amplitude about 47 % too high.
- Fewer than about 6 cells across the plate thickness (ny < 128 for the Turek–Hron geometry). Such runs can diverge.
- Stronger coupling gains than the default can make the explicit coupling diverge.
- 3D or turbulent flow.
- `retract` (inward marker shift, Breugem 2012) is available but not tuned.

## Changes since the first draft

- Tip-face markers are now spaced at 1.25 Δx (was 0.8 Δx). The closer spacing let the feedback integrals of neighbouring tip markers drift and produced a spurious couple at the tip, which made the steady FSI1 deflection creep (1.15 mm after 20 s against 0.82 mm). FSI1 is now validated; FSI2 changes by a few percent; FSI3 forces got worse.
- New configurations: no cylinder, uniform inflow, free-slip walls, pinned leading edge, gravity, stiffness overrides, closed box.
- New verification (Taylor–Green) and validation (FSI1, free flag) cases, unit tests, CI, and animations.

## Citation

See `CITATION.cff`. Please cite the accompanying paper (submitted to Computer Physics Communications) and the archived software release:

> A. Kundu, IBFlex2D: an immersed-boundary solver for flow-induced deformation of thin elastic plates and flags, version 1.0.1, Zenodo (2026). https://doi.org/10.5281/zenodo.25143867

## Licence

GNU General Public License v3.0 or later (GPL-3.0-or-later). See `LICENSE`.

## Acknowledgement

The computing facility used for this work was funded by the Internally Funded Faculty Projects 2024 scheme of Sri Sivasubramaniya Nadar College of Engineering, Kalavakkam 603110, India, awarded to Dr. Anup Kundu.

Parts of the code were developed with the assistance of an AI model (Claude, Anthropic). The author reviewed, tested and validated the implementation.
