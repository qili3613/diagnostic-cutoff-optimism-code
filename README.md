# Code for "Selection-induced optimism in diagnostic accuracy meta-analysis: asymptotic theory and aggregate-data correction"

This repository holds the code and stored results for the paper and its supplemental material. The method corrects pooled sensitivity and specificity when studies selected their cutoff in their own data, using only the published 2 by 2 tables.

No individual participant data were used. The PHQ-9 score counts come from Levis B, Bhandari PM, Neupane D, et al. (JAMA Network Open 2024, https://doi.org/10.1001/jamanetworkopen.2024.29630). The C-reactive protein tables come from the review by Etyang AK, Omuse G, Mukaindo AM and Temmerman M (2020).

## Requirements

- R 4.6.1 with lme4 2.0.1 and here 1.0.2 (see `R_versions.txt`)
- Python 3.12 with the packages in `requirements.txt`, for the checks of the theory and the figures

All paths are found from the repository root, so the folder can sit anywhere, on Windows, macOS or Linux. The figures use Helvetica Neue where it is installed and another sans-serif font otherwise.

## Quick start

Run from the repository root. These steps rebuild every table and figure from the stored results in a few seconds.

```
Rscript sim/summarise.R main
Rscript tables/supplement_tables.R
python figures/figures_python.py
python figures/figures_python_check.py
```

`summarise.R` also takes `mixed`, `review` or `healthy`. The last script reads the numbers back out of the drawn figures and compares them with the stored results.

## Rerunning the simulation

```
Rscript sim/run.R [repeats] [first setting] [last setting] [output folder]
```

The paper used 2,000 repeats. Settings 1 to 26 are the main simulation (stored in `sim/main`), 27 and 28 the mixed rules (`sim/mixed`), 29 to 32 the peak shapes and related study sizes (`sim/review`), and 33 and 34 the changed scores of people without the disease (`sim/healthy`). For example, this command runs the main simulation into a new folder.

```
Rscript sim/run.R 2000 1 26 new_main
```

The main simulation takes about 8 minutes on 10 cores. A setting that already has a file in the output folder is skipped. Every review has its own fixed seed, so a rerun gives the same results. Three environment variables change a run. `WORKERS` sets the number of processes. `RIVALS=no` leaves out the fitted comparison models. `SEED_SHIFT` gives a test its own random numbers.

## Files

| File | Purpose | Paper |
|---|---|---|
| `sim/core.R` | The correction, the two intervals and the comparison methods | Section 4 |
| `sim/settings.R` | All simulation settings | Table S2 and Sections S2.6 to S2.8 |
| `sim/one_review.R` | One simulated review with all methods | Section 5 |
| `sim/run.R` | Runs the simulation | Section 5 |
| `sim/summarise.R` | Summarises the results and applies the criteria | Section 5 |
| `sim/compare_ranges.R` | Comparison of the two intervals, from `sim/range_test` | Section S3 |
| `sim/threshold_models.R` | Forms of the threshold model compared before the main run | |
| `sim/fixed_point.R`, `sim/table_check.R` | The solution of equation 19, in the simulations and the examples | Section S1.9 |
| `sim/calibration_check.R` | The approximation in equation 22 | Section S1.10 |
| `sim/target_noise.R` | The random part of the target in the standard error | Section S1.10 |
| `sim/gain_share.py` | The two parts of the optimism, and an exact check of the sign of each expected error | Sections S1.2 and S1.12 |
| `sim/preset_all.R` | Uncorrected methods when every study presets or selects its cutoff | Section S2.4 |
| `sim/check.R` | Tests of each function against known answers | |
| `proof_check.py`, `proof_corner.py`, `proof_weights.py`, `discrete_check.py` | Numerical checks of the theory | Section S1 |
| `example-phq9/analysis.R` | PHQ-9 example | Section 6 |
| `example-crp/analysis.R`, `example-crp/check_data.R` | C-reactive protein example and checks of its data | Section 7 |
| `figures/figure1_data.py` | Simulated values in Figure 1 | Figure 1 |
| `figures/figures_python.py` | Draws the figures | Figures 1 to 4 |
| `tables/supplement_tables.R` | Tables of results | Supplemental tables |

The output of each script is stored next to it as a text file with the same name, or as `results.txt` for the two examples.

## Names used in the code

In the stored results the method `new, noise range` is the corrected estimate with the model-based interval, and `new` is the same estimate with the t interval. `equal weights, no correction` is the uncorrected average. The column `off` is the bias and `error` the root mean squared error, both in percentage points.

## Changes

Version 1.0.2 adds `sim/gain_share.py`. It also corrects the standard error used in one check of the PHQ-9 example, which changes two printed distances by 0.1. The method and all other results are the same as in version 1.0.1.

Version 1.0.1 changes two additional analyses of the C-reactive protein example, as the published tables rule out the earlier assumptions. The 90% sensitivity rule is applied only to the study that reports such a sensitivity, and a study with a Youden index below zero is not treated as having maximised it. The scripts `sim/target_noise.R` and `sim/preset_all.R` are new. The method and all other results are the same as in version 1.0.0.

## Licence

MIT. See `LICENSE`.

## Citation

See `CITATION.cff`.
