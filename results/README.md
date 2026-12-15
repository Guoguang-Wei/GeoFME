# Published inversion results — synthetic second-moment scenarios

This directory holds the posterior samples and summary figures of the five
synthetic scenarios of the paper

> Wei, G. (2026). *Refining Geodetic Focal Mechanism Estimates for
> Moderate-to-Strong Earthquakes Using Second-Degree Spatial Moments of Slip*,
> submitted.

Each scenario simulates an Mw 6.5 earthquake (true strike 45°, dip 30°) with
a slip distribution whose second-degree-moment principal direction is θ, and
was inverted with both the rectangular source and the rotated-rectangular
source (1,000 posterior samples each).

## Files per scenario (`scenario_XX/`)

| File | Content |
|------|---------|
| `rect_allsamples.csv`     | 1,000 posterior samples of the rectangular source (12 columns: x, y, depth, strike, dip, length, width, rake, slip, σ_ASC, σ_DESC, σ_GNSS) |
| `rot_rect_allsamples.csv` | 1,000 posterior samples of the rotated-rectangular source (13 columns: x, y, depth, strike, dip, length_short, Δ, θ, rake, slip, σ_ASC, σ_DESC, σ_GNSS) |
| `marginals_geo_combined_rect_vs_rot_rect.png` | Marginal posterior distributions of the geometric parameters, rectangular (blue) vs rotated-rectangular (orange) |
| `Datafit_comparison_rect_vs_rot_rect.png`      | Observed data / model prediction / residual for the two InSAR tracks and the GNSS data |

σ values are in log₁₀(m). All parameter estimates reported in the paper are
the medians of the corresponding marginal posteriors.

## Median estimates

**Rectangular source** (x, y in km UTM; strike/dip/rake in deg):

| Scenario | θ_true | x | y | depth | strike | dip | length | width | rake | slip |
|----------|--------|-------|-------|-------|--------|-------|--------|-------|------|------|
| scenario_01_th0    |   0.0° | 8.66 | −8.48 | 11.3 | 45.4 | 29.7 | 26.3 | 12.5 |  90.9 | 0.703 |
| scenario_02_th22p5 |  22.5° | 9.18 | −7.25 | 11.6 | 30.6 | 30.1 | 25.6 | 12.1 |  84.2 | 0.741 |
| scenario_03_th45   |  45.0° | 9.17 | −6.13 | 11.6 | 20.8 | 31.2 | 20.1 | 13.2 |  83.0 | 0.854 |
| scenario_04_th67p5 |  67.5° | 9.33 | −7.55 | 12.1 | 56.6 | 31.2 |  6.1 | 19.0 | 104.0 | 1.98  |
| scenario_05_th90   |  90.0° | 8.92 | −8.74 | 11.6 | 43.9 | 28.8 |  6.6 | 19.5 |  90.1 | 1.86  |

**Rotated-rectangular source** (strike/dip/θ/rake in deg):

| Scenario | θ_true | x | y | depth | strike | dip | length_short | Δ | θ (rec.) | rake | slip |
|----------|--------|-------|-------|-------|--------|-------|--------------|------|----------|------|------|
| scenario_01_th0    |   0.0° | 8.72 | −8.40 | 11.3 | 44.2 | 29.7 | 12.3 | 13.9 |  −1.9 | 90.2 | 0.710 |
| scenario_02_th22p5 |  22.5° | 8.81 | −8.03 | 11.4 | 41.1 | 29.8 | 12.1 | 14.2 |  16.0 | 89.5 | 0.720 |
| scenario_03_th45   |  45.0° | 8.64 | −7.85 | 11.2 | 39.4 | 30.4 | 11.1 | 12.3 |  36.8 | 89.2 | 0.879 |
| scenario_04_th67p5 |  67.5° | 8.64 | −8.73 | 11.4 | 40.1 | 29.2 |  8.2 | 12.3 |  64.0 | 86.9 | 1.42  |
| scenario_05_th90   |  90.0° | 8.90 | −8.83 | 11.6 | 42.8 | 28.7 |  6.6 | 13.1 |  88.4 | 88.9 | 1.86  |

While the rectangular-source strike degrades as θ grows (20.8° at θ = 45°),
the rotated-rectangular source keeps the strike close to the true 45° in all
scenarios and recovers θ ≈ θ_true.

## Provenance

Each `*_allsamples.csv` is a verbatim copy of the `allsamples` file of the
final SMC stage of the corresponding inversion run, stored under
`mine/AI_work/Synthetic_fault/synthetic_output_rotated_dip30/scenario_XX/`
(the local path of the paper's synthetic-experiment directory). The
rectangular-source samples were additionally verified byte-identical (MD5)
to the outputs of the rectangular inversion run directory
`new_test_20260626/synthetic_test_inversion_scripts/run_simulatedEQ_a_rectangular_source_synthetic_case0708_dip30/`
(`sample_scenario_XX/stageNN/allsamples`), confirming the copy chain
run directory → scenario directory → this repository:

| Scenario | Rectangular source (original path) | Rotated-rect. source (original path) |
|----------|------------------------------------|--------------------------------------|
| scenario_01_th0    | `sample_rect/sample_scenario_01_th0/stage28/allsamples`     | `sample_rot_rect/sample1/stage30/allsamples` |
| scenario_02_th22p5 | `sample_rect/sample_scenario_02_th22p5/stage28/allsamples`  | `sample_rot_rect/sample1/stage30/allsamples` |
| scenario_03_th45   | `sample _rect/sample_scenario_02_ccw45/stage27/allsamples`  | `sample_rot_rect/sample1/stage30/allsamples` |
| scenario_04_th67p5 | `sample_rect/sample_scenario_04_th67p5_v2/stage26/allsamples` | `sample_rot_rect/sample1/stage30/allsamples` |
| scenario_05_th90   | `sample_rect/sample_scenario_05_th90_v2/stage28/allsamples` | `sample_rot_rect/sample1/stage28/allsamples` |

Notes:

- `scenario_03_th45`'s rectangular run was performed under the previous
  scenario naming (`sample_scenario_02_ccw45`, "ccw45" = θ 45°). Its
  observation data were verified to be byte-identical (MD5) to
  `scenario_03_th45`'s, so the run is valid for this scenario. Its
  covariance matrices were likewise generated under the old naming and are
  published under `examples/synthetic_second_moments/data/scenario_03_th45/`.
- The rotated-rectangular run of `scenario_05_th90` converged at stage 28
  (final stage), hence `stage28` instead of `stage30`.
- The figures are copied verbatim from
  `<scenario>/result_compare/marginals_geo_combined_rect_vs_rot_rect.png`
  and `<scenario>/result_compare/Datafit_comparison_rect_vs_rot_rect.png`;
  they were produced with the plotting scripts in the same directory.

## Reproducing the marginals figure

`plot_marginals.py` (next to this file) regenerates the marginal-distribution
figure of any scenario from the published CSV files:

```bash
python plot_marginals.py scenario_01_th0 [output.png]
```

It is adapted from `plot_marginals_combined_rect_vs_rotrect.py` of the
paper's `result_compare` directories (rect panels blue `#0072BD`, 3×3;
rotated-rectangular panels orange `#D95319`, 2×5; medians marked by dashed
dark-red lines).
