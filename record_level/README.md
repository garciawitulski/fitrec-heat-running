# Stata analysis of individual records

The six input files are prepared in R by [run_from_source.R](../run_from_source.R). Stata estimates the models, produces tables and text values, and exports the results read by the R figure script. [INPUTS.md](INPUTS.md) defines the variables. The panels derive from licensed FitRec records and are not distributed.

## Run

Use Stata 15 or later. No additional Stata packages are required.

```stata
global HEAT_REPO "/path/to/fitrec-heat-running"
global HEAT_IN "/path/to/rebuild/data/record_level"
global HEAT_RL_OUT "/path/to/rebuild/stata"
global HEAT_OUT "/path/to/rebuild/stata/reproduced"
do "$HEAT_REPO/run.do" source
```

For one group of models:

```stata
do "$HEAT_REPO/record_level/stata/run.do" sessions
```

| Part | Models |
|---|---|
| sessions | Timing, speed, duration, distance, the temperature gap, robustness checks and clock changes. |
| daily | Participation, recorded workout types and time-of-day windows. |
| lags | Distributed lags, leads and joint lead tests. |
| weekly | Weekly totals. |
| selection | Heart-rate recording and Lee-type point bounds. |
| render | Tables, text values, reference checks and figure inputs from completed model outputs. |
| compare | Numeric comparison with the released aggregate reference. |

Run all model groups before `render`. The selection calculations use the daily participation results. By default, `record_level/stata/run.do` runs the complete sequence.

## Estimator

[engine.do](stata/engine.do) implements the estimator described in the paper in Mata. It removes fixed effects and other controls, fits the temperature terms, and calculates runner-clustered score covariances with the correction `[G/(G-1)] [(n-1)/(n-k)]`. Inference uses Student's t with `G-1` degrees of freedom. Single-observation groups are retained.

The two-way checks combine the runner and date covariances and subtract their intersection, using each component's own finite-sample correction. Negative eigenvalues are set to zero in the full within-design, column-scaled coordinates. Weekly models use calendar week for the second clustering dimension. Runner-specific seasonal slopes are removed within runner and, like the runner intercepts, are treated as nested within the runner clusters in the rank correction.

The start-hour component of the temperature gap uses the covariance of the paired regressions' cluster scores. Restricted cubic spline contrasts and curves use the fixed knots and model-sample reference-bin averages. The tests of the share of a clock change followed by runners use the null specified in the contrast catalogue, including the tests against one.

## Outputs and checks

The model groups write `estimates_<part>.dta` and `.csv` under `HEAT_RL_OUT`. Rendering writes tables, text values, `estimates/contrasts.csv` and figure auxiliaries under `HEAT_OUT`. Run:

```sh
Rscript --vanilla run.R /path/to/rebuild/stata/reproduced
```

This draws figures from those Stata results. Table S1 and the other descriptive reference inputs identified in the repository README remain supplied references.

The native Stata implementation reproduces all 731 checked table cells and all 181 checked text values. The [numeric comparison](../validation/record_level_stata_vs_paper.csv) reports differences from the aggregate reference without releasing individual records. `input_checksums.csv` identifies the earlier reference panel files; local R reconstruction produces new file hashes because its pseudonymous runner codes and file encodings are generated locally.
