# GeoFME — Geodetic Focal Mechanism Estimates

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**GeoFME** (Geodetic Focal Mechanism Estimates) is a Bayesian source-inversion
code for estimating earthquake source parameters — focal mechanism (strike,
dip, rake) and fault geometry — from geodetic data (InSAR LOS displacements,
GNSS 3-D displacements, and leveling). The code was developed to support

> Wei, G. (2026). *Refining Geodetic Focal Mechanism Estimates for
> Moderate-to-Strong Earthquakes Using Second-Degree Spatial Moments of Slip*,
> submitted.

**⚠️ Status:** this repository accompanies a manuscript currently in
submission. The code, the README, and the published results will be updated as
the paper advances through review. The current version reproduces the
synthetic tests of the paper.

---

## Overview

A uniform-slip dislocation source can be inverted with two alternative
geometric parameterizations:

1. **Rectangular source** (classic model) — parameterized by the center
   `(x, y, depth)`, `strike`, `dip`, `length`, `width`, `rake`, and `slip`.
   The rectangle edges are forced to be parallel/perpendicular to the strike
   direction.

2. **Rotated-rectangular source** (new in this study) — the rectangle is
   still uniform-slip, but its long side may rotate within the fault plane.
   It is parameterized by the center `(x, y, depth)`, `strike`, `dip`,
   `length_short`, `Δ` (the non-negative length difference between the long
   and short sides, so `length_long = length_short + Δ`), the rotation angle
   `θ` of the long side relative to the strike direction (counter-clockwise
   as viewed from the hanging wall, `θ ∈ [-90°, 90°]`), `rake`, and `slip`.
   This parameterization represents the second-degree spatial moments of the
   slip distribution. With `θ = 0` and `Δ = length − width` it reduces
   exactly to the rectangular source.

The two models are sampled with a staged Sequential Monte Carlo (SMC) / MCMC
scheme with a moment-magnitude prior and one data-noise hyperparameter
(`σ`, in log₁₀ space) per dataset. The sampler (`SMC_mpi.py`) is a
parallelized (joblib/MPI) adaptation of Rishabh Dutta's
[SMC-python](https://github.com/rishabhdutta/SMC-python) toolbox
(Dutta et al., 2021). Green's functions are computed with
[cutde](https://github.com/tbenthompson/cutde) triangular dislocations in an
elastic half-space, or optionally with a [Pyrocko](https://pyrocko.org)
Green's-function store for a layered velocity model.

### Why the rotated-rectangular source?

For moderate-to-strong earthquakes, geodetic slip models with strong
along-dip gradients (or any slip pattern whose principal direction is not
aligned with strike) bias the strike estimate of the classic rectangular
source. Allowing the rectangle to rotate within the fault plane absorbs the
second-degree moment of the slip distribution, yielding stable and accurate
focal-mechanism estimates (see `results/` and the paper).

## Repository layout

```
GeoFME/
├── geofme/                    # core source code (flat modules, importable)
│   ├── SMC_mpi.py             # staged SMC sampler (joblib-parallel)
│   ├── run_smc.py             # convenience wrapper around SMC_mpi
│   ├── foward_model.py        # Green's functions (cutde / Pyrocko GF store)
│   ├── geometry.py            # fault-plane mesh builders
│   ├── posteriors.py          # posterior functions (rectangular source and helpers)
│   ├── rotated_rectangular_source.py  # NEW: rotated-rectangular (2nd-moment) source
│   └── utm_zone.py            # UTM zone helpers
├── examples/
│   └── synthetic_second_moments/   # 5 synthetic scenarios (θ = 0–90°) + run scripts
│       ├── run_rectangular_source/
│       ├── run_rotated_rectangular_source/
│       └── data/scenario_XX/       # observed InSAR (2 tracks) + GNSS data
└── results/                   # published posterior samples and figures per scenario
```

The core modules were extracted from the
[GeoBIT](https://github.com/) Bayesian inversion framework
(Guoguang Wei); only the modules needed for the single-source uniform-slip
inversions of this study are included.

## Installation

Python 3 with:

```bash
pip install numpy scipy joblib cutde utm matplotlib   # required
pip install pyrocko                                    # optional: layered Green's functions
```

Clone the repository and put the core modules on `PYTHONPATH`:

```bash
git clone <repo-url> GeoFME
export PYTHONPATH=$PYTHONPATH:$PWD/GeoFME/geofme
```

(No package installation is needed — all modules are imported flat, e.g.
`from posteriors import ...`.)

## Quick start

The synthetic tests of the paper are fully reproducible from
`examples/synthetic_second_moments/`:

```bash
cd examples/synthetic_second_moments/run_rotated_rectangular_source
cp ../data/scenario_01_th0/* .    # copy the observation data (+ covariance matrices)
python Bayesian_inversion_main.py # posterior smoke test, then SMC sampling
```

and analogously for `run_rectangular_source` (which additionally reads the
per-scenario covariance matrices `Cov_ASC.npy` / `Cov_DESC.npy` /
`Cov_GPS.npy` published in the same data directory). Each script first evaluates the
posterior at two test models (checking that `θ = 0, Δ = L − W` reproduces the
rectangular source), then starts the staged SMC sampling. Results are written
to `sample1/stage<k>/` (samples, posterior values, temperature `β`, …); the
final stage's `allsamples` file is the posterior sample set published in
`results/`.

Sampling parameters are set at the top of the main scripts
(`num_chains`, `num_steps`, `num_cpu`). The paper's runs used
`num_chains = 1000`, `num_steps = 100`, `num_cpu = 500` (rectangular source)
and `num_cpu = 200` (rotated-rectangular source); reduce `num_cpu`
(and keep `num_chains / num_cpu` integer) on smaller machines.

## Input data format

Coordinates are UTM easting/northing in km (zone determined from the mean
data coordinate). The observed-data files use the following column layout:

```
InSAR data:    x[km]  y[km]  z[km]  east-vector  north-vector  up-vector  los-disp[m]
GNSS data:     x[km]  y[km]  z[km]  east-disp[m]  north-disp[m]  up-disp[m]
Leveling data: x[km]  y[km]  z[km]  up-disp[m]
```

Set `insar_data`, `gnss_data`, `level_data` in `pre_posterior.py` (or `None`
for unused data types), and optionally give inverse covariance matrices as
`.npy` files via `*_data_cov`.

## Source parameterization

**Rectangular source** (parameter order in the sample files):

| # | Parameter  | Unit | Description                            |
|---|------------|------|----------------------------------------|
| 1 | x_east     | km   | fault-center UTM easting               |
| 2 | y_north    | km   | fault-center UTM northing              |
| 3 | depth      | km   | fault-center depth                     |
| 4 | strike     | deg  | strike (clockwise from North)          |
| 5 | dip        | deg  | dip                                    |
| 6 | length     | km   | along-strike length                    |
| 7 | width      | km   | along-dip width                        |
| 8 | rake       | deg  | rake                                   |
| 9 | slip       | m    | uniform slip                           |
| 10…| σᵢ         | log₁₀(m) | noise hyperparameter per dataset   |

**Rotated-rectangular source** (parameter order in the sample files):

| # | Parameter     | Unit | Description                                        |
|---|---------------|------|----------------------------------------------------|
| 1 | x_east        | km   | fault-center UTM easting                           |
| 2 | y_north       | km   | fault-center UTM northing                          |
| 3 | depth         | km   | fault-center depth                                 |
| 4 | strike        | deg  | strike (clockwise from North)                      |
| 5 | dip           | deg  | dip                                                |
| 6 | length_short  | km   | short-side length                                  |
| 7 | Δ (delta)     | km   | long side = length_short + Δ (Δ ≥ 0)               |
| 8 | θ (theta)     | deg  | rotation of the long side from strike, CCW from the hanging wall, [−90, 90] |
| 9 | rake          | deg  | rake                                               |
| 10 | slip         | m    | uniform slip                                       |
| 11…| σᵢ           | log₁₀(m) | noise hyperparameter per dataset               |

## Published inversion results

`results/` contains the posterior samples and summary figures of the five
synthetic scenarios (Mw 6.5, true strike 45°, dip 30°), each with a slip
distribution whose second-degree-moment principal direction is θ:

| Scenario | θ_true | Rectangular source                          | Rotated-rectangular source                      |
|----------|--------|---------------------------------------------|-------------------------------------------------|
| `scenario_01_th0`    |   0°  | `rect_allsamples.csv` + marginals/datafit figures | `rot_rect_allsamples.csv` + figures         |
| `scenario_02_th22p5` | 22.5° | same layout                                 | same layout                                     |
| `scenario_03_th45`   |  45°  | same layout                                 | same layout                                     |
| `scenario_04_th67p5` | 67.5° | same layout                                 | same layout                                     |
| `scenario_05_th90`   |  90°  | same layout                                 | same layout                                     |

Each `*_allsamples.csv` holds 1,000 posterior samples (one per row; columns
as in the tables above, comma-separated). All parameter estimates reported in
the paper are the medians of the corresponding marginal posteriors. See
[`results/README.md`](results/README.md) for the median estimates and the
exact provenance (original run directories and SMC stages) of every file.

The figures in `results/scenario_XX/` are:
- `marginals_geo_combined_rect_vs_rot_rect.png` — marginal posterior
  distributions of the geometric source parameters, rectangular (blue) vs
  rotated-rectangular (orange) model;
- `Datafit_comparison_rect_vs_rot_rect.png` — observed data, model
  prediction, and residual for the ascending/descending InSAR and GNSS data
  of both models.

`results/plot_marginals.py` regenerates the marginal-distribution figure of
any scenario from the published CSV files.

## Citing

If you use GeoFME in your research, please cite the paper:

> Wei, G. (2026). *Refining Geodetic Focal Mechanism Estimates for
> Moderate-to-Strong Earthquakes Using Second-Degree Spatial Moments of Slip*,
> submitted.

and cite the software via its DOI (Zenodo — to be added upon publication).

If you use the SMC sampler, please also cite the toolbox it is based on:

> Dutta, R., Jónsson, S., & Vasyura-Bathke, H. (2021). Simultaneous Bayesian
> estimation of non-planar fault geometry and spatially-variable slip.
> *Journal of Geophysical Research: Solid Earth*, 126(7), e2020JB020441.
> https://doi.org/10.1029/2020JB020441

## License

[MIT](LICENSE) © 2026 Guoguang Wei

## Acknowledgements

The SMC sampler is adapted from
[SMC-python](https://github.com/rishabhdutta/SMC-python) (Rishabh Dutta;
Dutta et al., 2021). Green's functions use
[cutde](https://github.com/tbenthompson/cutde) (T. Ben Thompson).
