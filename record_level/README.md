# Analysis of individual records

Use these scripts if you have the prepared FitRec panels and want to refit the models, change the sample or the covariates, or resample runners. The [main README](../README.md) reproduces every estimate of the paper from the aggregate data without them.

The scripts read four panels, runs (`sessions`), runner-days (`runner_days`), runner-weeks (`runner_weeks`) and recorded runs with or without heart-rate data (`recorded_runs`), and two files for the clock-change models, the time zone of each run (`clock_zones`) and the dates of the switches to and from daylight saving time (`clock_changes`). The R scripts read them as Parquet and the Stata scripts as Stata files (format 118, readable by Stata 14 and later). Place them under `data/record_level/`, or point to another directory with the environment variable `FITREC_HEAT_INPUT_DIR` (R) or the global `HEAT_IN` (Stata). The [input guide](INPUTS.md) lists the variables, and [input_checksums.csv](input_checksums.csv) gives the SHA-256 checksums of the files used for the paper. The panels derive from the licensed FitRec records and are not distributed.

## R

You need the packages `data.table`, `fixest` and `arrow`. Each part of [01_models.R](R/01_models.R) fits one group of models and fits in the memory of a laptop. From the repository root:

```sh
Rscript --vanilla record_level/R/01_models.R sessions    # Tables 2, A1 and A2 (runs), weekend interaction, spline
Rscript --vanilla record_level/R/01_models.R daily       # same-day runs and workout types (Tables 3 and 4)
Rscript --vanilla record_level/R/01_models.R windows     # runs starting in each window of the day (Section 4.3)
Rscript --vanilla record_level/R/01_models.R lags        # distributed lags of days t-7 to t+3
Rscript --vanilla record_level/R/01_models.R weekly      # weekly totals
Rscript --vanilla record_level/R/01_models.R clock       # start times around the clock changes (Appendix B)
Rscript --vanilla record_level/R/01_models.R selection   # heart-rate recording, Lee-type bounds and rates by bin
```

With less than 8 GB of memory, run the daily part for a few outcomes at a time, for example `daily same_day_run` and then `daily any_sport,outdoor_cycling`; the last call should include `extras`. The selection part uses the same-day estimate and must run after the daily part. To fit only some specifications of a part, set the environment variable `FITREC_SPECS` to a comma-separated list of their names, for example `FITREC_SPECS=months,runner_season`; the part files then carry the list in their names, and later files replace earlier estimates of the same model. Each part writes the reported contrasts to `outputs/record_level/estimates_<part>.csv` and the moments of every model to `outputs/record_level/aggregate/` (set `FITREC_HEAT_OUTPUT` to change the directory). [maintainer/assemble_aggregate.py](../maintainer/assemble_aggregate.py) turns these files into `data/aggregate/`.

[00_setup.R](R/00_setup.R) holds the estimator. Fixed effects are removed by within-group demeaning, the other covariates are partialled out of the temperature terms and the outcome, and standard errors are clustered by runner with the factor $[G/(G-1)][(n-1)/(n-k)]$ and $t$ critical values on $G-1$ degrees of freedom, as in the paper. Two-way clustering by runner and date (calendar week for the weekly totals) sums the two one-way covariances and subtracts their intersection, each with its own small-sample factor, on the full within design in column-scaled coordinates, with negative eigenvalues set to zero. By the Frisch–Waugh–Lovell theorem the coefficients equal those of the regression with all covariates and fixed effects. In the check with runner-specific seasonal cycles, the demeaning also removes each runner's slopes on the four seasonal terms (`fixest::demean` with slope variables); like the runner intercepts, these slopes are nested within the runner clusters and are not counted in $k$.

## Stata

You need Stata 15 or later with `reghdfe` and `ftools`, which the setup installs from SSC if they are missing. From the repository root:

```stata
do record_level/stata/run.do            // all parts, then the comparison with the paper
do record_level/stata/run.do sessions   // one part: sessions, daily, lags, weekly, selection or compare
```

The do-files fit the same models with `reghdfe`, keeping singleton groups so that every run and runner-day counts as in the paper, and post each contrast with `lincom` or `test`. The sessions part also fits the clock-change models and the daily part the runs in each window of the day; the runner-specific seasonal cycles are absorbed as `runner_id##c.(season_sin1 season_cos1 season_sin2 season_cos2)`. In models with fixed effects the calendar-year indicators are absorbed as a second fixed effect, which leaves every estimate unchanged. Kept as regressors, they would make the variance matrix clustered by runner singular, because 2007 is observed for a single runner, and Stata's `ereturn post` sets such a matrix to zero for some outcomes. The start-hour component of the gap comes from stacking the two gap models in one regression with copy-specific coefficients and fixed effects, which gives their joint covariance. The results go to `outputs/record_level_stata/` (global `HEAT_RL_OUT`), and [06_compare.do](stata/06_compare.do) compares them with the contrasts of the paper recomputed from `data/aggregate/`. A full run takes about 30 minutes with Stata/MP on four cores.

Stata counts the constant in the small-sample factor, so standard errors clustered by runner differ from those of the paper by less than $10^{-4}$ in relative terms. Two-way clustered standard errors differ by up to 0.9%. For these, `reghdfe` applies the small-sample factor of the dimension with fewer clusters to all three terms and sets negative eigenvalues to zero on the covariance of the included regressors, whereas the paper uses each term's own factor and the full within design in column-scaled coordinates. In the check with runner-specific seasonal cycles, `reghdfe` counts the four slopes of each runner in the small-sample factor, which the paper treats, like the runner intercepts, as nested within the runner clusters; the standard errors are therefore larger by 0.3% for runner-days, 1.5% for runs and 2.1% for runner-weeks. For runs and for the distributed lags, its iterative absorption of the slopes also leaves differences of up to $8\times10^{-4}$ standard errors in the coefficients; for runs, the R estimates equal to within $2\times10^{-10}$ standard errors those obtained by solving each runner's projection directly. The Stata selection part computes the point bounds; the bootstrap intervals of the bounds are in the R scripts.

## Checks

[validation/record_level_vs_paper.csv](../validation/record_level_vs_paper.csv) compares the R estimates with the 710 contrasts saved by the paper's estimation code: the largest difference is $1.7\times10^{-12}$ in the coefficients and $4\times10^{-10}$ in relative terms in the standard errors. [validation/record_level_stata_vs_paper.csv](../validation/record_level_stata_vs_paper.csv), written by [06_compare.do](stata/06_compare.do), compares the 1,030 Stata contrasts with those of the paper recomputed from the aggregate data. Apart from the 33 contrasts of the check with runner-specific seasonal cycles (see above), the coefficients differ by less than $10^{-10}$ standard errors, the standard errors clustered by runner by at most $8.5\times10^{-5}$ in relative terms and the two-way clustered ones by at most $9.1\times10^{-3}$, and the F statistics of the 20 joint tests by at most $3\times10^{-4}$ ($5.8\times10^{-3}$ for the leads with runner-specific seasonal cycles). The Stata bounds and rates by bin equal those of the paper to within $10^{-12}$. Neither file reports counts, residual degrees of freedom or p values.
