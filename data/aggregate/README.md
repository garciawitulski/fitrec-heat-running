# Aggregate model inputs

These released reference files contain aggregate model information under the disclosure rule in the [data guide](../README.md). The optional Stata command `do run.do` reconstructs estimates from them. The main [source workflow](../../source_workflow/README.md) instead fits individual records in Stata and exports its new results directly to tables and R figures.

## Models

`models.csv` has one row per model. `model_id` reads `family/outcome/specification`, for example `session/start_minutes/c4`, with `spline/family/outcome` for the spline models, `lags/run/specification` for the distributed-lag models, `daily/window_<window>/c4` for the runs starting in each window of the day and `clock/start_minutes/<version>` for the clock-change models.

| Column | Meaning |
|---|---|
| `family` | `session` (runs), `daily` (runs on each runner-day), `sports` (workout types on each runner-day), `lags` (runs on days around a hot day), `weekly` (runner-weeks), `selection` (recorded runs with or without heart-rate data) or `clock` (runs around the switches to and from daylight saving time). |
| `specification` | `column 1` to `column 4` for the ladder of Tables 1 to 3, or the name of the check (see below). |
| `scale` | Scale of the displayed estimates: `level` (outcome units), `x100` (percentage points) or `pct` (percent change of a log outcome, $100[\exp(\beta)-1]$). |
| `terms` | Names of the temperature terms (the two jump terms in the clock-change models), in the order used by the matrices. |
| `observations_at_least` | Observations, rounded down to a multiple of ten. |
| `runners_at_least`, `runners_at_most` | Interval that contains the number of runners (clusters). |
| `second_clusters` | Number of calendar dates (or weeks) for the two-way clustered models. |
| `outcome_mean` | Mean outcome on the displayed scale. |
| `note` | The start-hour indicators of the gap models used for the start-hour component, or the model whose observations a model shares. |

The specifications are the four ladder columns (`c1` to `c4`; `c4` is the main specification), `noprecip` (column 4 without precipitation), `weather3` (with the day's mean wind speed and total solar radiation), `dew` (with the daily maximum dew point), `sun` (with the times of sunrise and sunset), `months` (indicators for each calendar month, separately by hemisphere, in place of the seasonal terms), `runner_season` (an annual and a semi-annual cycle for each runner, from runner fixed effects interacted with the four seasonal terms), `twoway` (clustered by runner and date, or runner and week), `cell` (runner-by-grid-cell fixed effects), `usual` (runs at the usual grid cell, or runners with at least 80% of their sessions there), `equal` (equal weight per runner), `weekend` (bins interacted with a weekend indicator; `weekend_twoway` with errors clustered by runner and date), `plags` (precipitation on days $t-7$ to $t+3$) and `c4_precipitation` (column 4, reporting the precipitation coefficient). The clock-change models come in three versions: `bins_precip`, with the bins, the daily precipitation and the day-of-week indicators of the main specification, `bins_noprecip`, the same model without precipitation on the same runs, and `spline`, with the restricted cubic spline and without precipitation.

For `weekly/runs/*`, the outcome is the number of days in a complete Monday-to-Sunday week with at least one run with heart-rate data, obtained by summing the daily `run` indicator. Multiple runs on one day contribute one day. The model identifier retains `runs`.

In the distributed-lag models, `leads_1_to_3_sum` sums the three lead coefficients for the top temperature bin. `leads_joint_test` tests all seven non-reference temperature bins in each of the three lead days jointly, giving 21 restrictions.

## Moments

`moments.csv` holds, for each model, the upper triangle of $A=\tilde X^\top\tilde X/n$ and $M=f\sum_g s_g s_g^\top/n^2$ and the vector $b=\tilde X^\top\tilde y/n$ (rows `matrix` = `A`, `M` and `b`; `row` and `col` name the terms). Here $\tilde X$ and $\tilde y$ are the temperature terms and the outcome after the fixed effects and the other covariates have been partialled out (Frisch–Waugh–Lovell), $s_g=\tilde X_g^\top\hat e_g$ is the score of runner $g$, and $f=[G/(G-1)][(n-1)/(n-k)]$ with $k$ the rank of the within design. The coefficients are $\hat\beta=A^{-1}b$ and their covariance $V=A^{-1}MA^{-1}$. For the two-way clustered models the file also gives `V`, the sum of the runner and date components minus their intersection, computed on the full within design and made positive semidefinite as in the paper.

`cross_moments.csv` gives $C=\sqrt{f_1f_2}\sum_g s_{1g}s_{2g}^\top/n^2$ for pairs of models fitted on the same runs: the gap below the daily maximum (`model_1`) and the same gap with indicators of the local start hour (`model_2`). The covariance of the two coefficient vectors is $A_1^{-1}CA_2^{-1}$, which gives the standard error of the start-hour component. The component is the gap coefficient without local start-hour indicators minus the coefficient with those indicators.

## Other files

| File | Contents |
|---|---|
| `spline_bins.csv` | For each spline model and 5 °C bin, the mean of the two spline basis columns (`mean_S1`, `mean_S2`) and of the daily maximum over the observations of the bin. The difference between a bin and the reference bin gives the weights of the spline averaged over the bins (Table S3), and the mean daily maximum places the bins in Figure S2. |
| `descriptives.csv` | Rates by bin used in the text: the share of runner-days with a run, the share with a run starting in each window of the day and the share of all runner-days (`runner_days`), and the shares of runs starting before 09:00 and at or after 19:00, the share of runs and the mean daily maximum (`sessions`). For the clock-change models (`clock`), the numbers of time zones and switches and the released counts of runs and runners. |
| `lee_bounds.csv` | Lee-type bounds on the start time, the gap and the speed. Outcomes are adjusted for runner and calendar-year effects, seasonal terms, weekday indicators and precipitation while retaining the temperature-bin effects (full-model residual plus fitted bin effects). The top or bottom of this adjusted outcome distribution is trimmed in the 15 to 20 °C reference bin, with the trimming share from the point estimate or the lower 95% limit of the same-day participation estimate, and bootstrap percentiles from 199 resamples of runners. |

The spline is the restricted cubic spline of the paper: with $x=(t-20)/10$ and knots at the 10th, 50th and 90th percentiles of the daily maximum (4.06, 15.40 and 27.64 °C), the basis is $x$ and one natural cubic term divided by $(k_3-k_1)^2$, both centred at 20 °C. The median and the 95th percentile are 15.40 and 30.51 °C.
