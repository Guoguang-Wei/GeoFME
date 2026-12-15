# Synthetic tests — second-degree spatial moments of slip

This example reproduces the synthetic tests of the paper

> Wei, G. (2026). *Refining Geodetic Focal Mechanism Estimates for
> Moderate-to-Strong Earthquakes Using Second-Degree Spatial Moments of Slip*,
> submitted.

Five Mw 6.5 synthetic earthquakes (true strike 45°, dip 30°) were simulated
with slip distributions whose second-degree-moment principal direction θ
varies: 0°, 22.5°, 45°, 67.5°, 90°. For each scenario, ascending and
descending InSAR LOS displacements (quadtree-sampled) and GNSS 3-D
displacements were computed and inverted with

- the **rectangular source** (`run_rectangular_source/`), and
- the **rotated-rectangular source** (`run_rotated_rectangular_source/`).

## Layout

```
synthetic_second_moments/
├── run_rectangular_source/
│   ├── Bayesian_inversion_main.py   # parameter bounds + SMC sampling
│   └── pre_posterior.py             # data/GM settings + posterior function
├── run_rotated_rectangular_source/
│   ├── Bayesian_inversion_main.py   # parameter bounds + SMC sampling
│   ├── pre_posterior.py             # posterior function (rotated-rect.)
│   └── convert_data_to_UTM.py       # lon/lat -> UTM data conversion
└── data/
    └── scenario_XX/
        ├── A_insar_data_rotated.txt    # ascending InSAR LOS data
        ├── D_insar_data_rotated.txt    # descending InSAR LOS data
        ├── GNSS_data_rotated.txt       # GNSS 3-D displacements
        ├── Cov_ASC.npy                 # InSAR covariance matrices (.npy)
        ├── Cov_DESC.npy
        └── Cov_GPS.npy
```

The data files are UTM (easting/northing in km), column layout:

```
InSAR: x[km]  y[km]  z[km]  east-vec  north-vec  up-vec  los-disp[m]
GNSS : x[km]  y[km]  z[km]  east[m]  north[m]  up[m]
```

Covariance provenance: `Cov_GPS.npy` is identical for all five scenarios
(common GNSS network). The InSAR covariance matrices differ per scenario;
`scenario_03_th45`'s were generated under the previous scenario naming
(`scenario_02_ccw45`, "ccw45" = θ 45°) and were used by that scenario's
rectangular-source run — the observation files of the two directories are
byte-identical (MD5-verified), so they are consistent.

The full synthetic-experiment directories (slip models, data-generation
scripts) live under
`mine/AI_work/Synthetic_fault/synthetic_output_rotated_dip30/scenario_XX/`
and are not part of this repository.

## Running an inversion

The scripts import the core modules from `../../geofme/` (resolved relative
to the script location), so no `PYTHONPATH` setup is needed. Copy the data of
one scenario next to the scripts, then run:

```bash
cd run_rectangular_source
cp ../data/scenario_01_th0/* .        # observation data + covariance matrices
python Bayesian_inversion_main.py
```

or, for the rotated-rectangular source:

```bash
cd run_rotated_rectangular_source
cp ../data/scenario_01_th0/* .
python Bayesian_inversion_main.py
```

Each main script first evaluates the posterior at a test model (a smoke test
that also verifies the rotated-rectangular source with θ = 0 and
Δ = L − W reproduces the rectangular source), then starts the staged SMC
sampling. Results are written to `sample1/stage<k>/`; the final stage's
`allsamples` is the posterior sample set (1000 chains × the parameter
vector).

### Sampling parameters

Set at the top of the main scripts:

```python
sm_save_path = 'sample1'
num_chains = 1000   # posterior samples
num_steps  = 100    # MCMC steps per chain
num_cpu    = 8      # joblib workers; num_chains/num_cpu must be integer
```

The paper's rectangular runs used `num_cpu = 500` (one
`sample_scenario_XX/` output directory per scenario); the rotated-rectangular
runs used `num_cpu = 200`.

## Source parameterization and bounds

**Rectangular source** (`run_rectangular_source/`, posterior function
`posterior_single_rectangular_source` in `geofme/posteriors.py`):

| Parameter | Bounds | Unit |
|-----------|--------|------|
| x_east    | ±20    | km (UTM, relative to the data centroid) |
| y_north   | ±20    | km |
| depth     | 2–20   | km |
| strike    | 0–359  | deg |
| dip       | 1–90   | deg |
| length    | 1–30   | km |
| width     | 1–30   | km |
| rake      | 60–120 | deg (90 ± 30) |
| slip      | 0.1–4  | m |
| σᵢ (per dataset) | −5…5 | log₁₀(m) |

**Rotated-rectangular source** (`run_rotated_rectangular_source/`, posterior
function `posterior_single_rotated_rectangular_source` in
`geofme/rotated_rectangular_source.py`): `x_east`, `y_north`, `depth`,
`strike`, `dip`, `length_short`, `Δ` (long side = short side + Δ, Δ ≥ 0),
`θ ∈ [−90, 90]` (long side rotated counter-clockwise from strike, viewed
from the hanging wall), `rake`, `slip`, plus one σ (log₁₀) per dataset.

The rectangular example uses the data covariance matrices
(`insar_data_cov` / `gnss_data_cov` in `pre_posterior.py`); the
rotated-rectangular example sets them to `None` (diagonal noise model with
the σ hyperparameters), as in the paper's runs. The posterior rejects models
whose shallowest vertex rises above the ground surface, whose area
degenerates, or whose moment magnitude deviates from the Mw 6.5 prior by
more than ±1.

## Deviations from the original run scripts

The scripts are copies of the run scripts used for the paper's inversions
(`new_test_20260626/synthetic_test_inversion_scripts/run_simulatedEQ_a_*`),
with only these changes:

1. `python_path` now resolves the core modules relative to the script
   location (`../../geofme/`) instead of a hard-coded absolute path;
2. `sm_save_path` was renamed from the last scenario's output directory
   (`sample_scenario_04_th67p5_v2`) to `sample1`;
3. `num_cpu` was set to 8 (the paper's runs used 500 for the rectangular and
   200 for the rotated-rectangular source);
4. comments/docstrings were cleaned up (typos fixed, dead commented-out code
   blocks and unused imports removed).

Everything else — parameter bounds, data settings, Green's-function settings
(cutde elastic half-space, ν = 0.25), prior, and sampler configuration — is
unchanged.
