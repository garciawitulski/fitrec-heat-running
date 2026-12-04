# Adapting exercise to heat: timing, participation and activity choice among recreational runners

Christian García-Witulski

The paper links GPS-recorded runs from FitRec, a collection of Endomondo workouts, to hourly ERA5-Land weather and compares each runner's training on days with a maximum of 30 °C or more with days of 15 to 20 °C: when runners start, the temperature they meet, how fast and how far they run, whether they run on the hot day and the days around it, and which other workouts they log. The main specification uses indicators for 5 °C bins of the daily maximum with runner and calendar-year fixed effects, two pairs of seasonal terms, day-of-week indicators and daily precipitation, with standard errors clustered by runner.

The repository contains the aggregate data and the R and Stata code that reproduce every table, figure and number of the paper, and the code that fits the models from the individual records.

## Reproduce the paper from the aggregate data

### R

[run.R](run.R) recomputes from the moments of 294 models the 1,804 contrasts behind the tables, figures and text of the paper, writes the tables, draws the figures and checks every printed value. You need R 4.0 or later with the packages `data.table`, `ggplot2` and `patchwork`.

1. On GitHub, choose **Code → Download ZIP** and extract it, or clone the repository.
2. Open a terminal in the folder that contains `run.R` and run the command below. With `--install` the script installs the three packages into `.R-library/` if they are missing; if they are installed, the same command works offline.

   ```sh
   Rscript --vanilla run.R --install
   ```

3. When the terminal prints `Completed.`, open `outputs/reproduced/`. The run takes about a minute.

### Stata

[run.do](run.do) reproduces the tables and the numbers of the text in Stata 15 or later, with no user-written packages. Open Stata, change to the folder that contains `run.do` and type `do run.do`. The results go to `outputs/reproduced_stata/`. The figures are drawn only in R.

### What you get

| Where to look | Contents |
|---|---|
| `tables/` | Tables 1–3 and S1–S4 as HTML and CSV, with the layout of the paper. `table_cells.csv` holds every cell of the regression tables. |
| `figures/` | Figures 1–3 and S1–S4 as PDF and PNG (R only). The map of Figure S1 is copied as published, because it is drawn from the positions of the individual runs. |
| `estimates/contrasts.csv` | Each contrast with its estimate, clustered standard error, 95% confidence interval and p value, on the raw and the displayed scale. |
| `text/text_numbers.csv` | The 181 numbers quoted in the text that come from the models, the rates by bin, the released counts or the bounds, formatted as printed. |
| `validation/` | The comparison of every table cell (731) and every number (181) with the paper. Both the R and the Stata runs reproduce all of them. |

The run stops with an error if any reproduced value differs from the paper. [Guide to the outputs](outputs/README.md).

### What runs, in order

| Step | R script | Stata do-file | What it does |
|---|---|---|---|
| 1 | [estimates.R](scripts/R/estimates.R) | [estimates.do](scripts/stata/estimates.do) | Rebuilds each model from its moments and computes the contrasts listed in [contrasts.csv](scripts/spec/contrasts.csv). |
| 2 | [tables.R](scripts/R/tables.R) | [tables.do](scripts/stata/tables.do) | Fills Tables 1–3 and S2–S4 following [tables.csv](scripts/spec/tables.csv) and renders Table S1 from its printed values. |
| 3 | [figures.R](scripts/R/figures.R) | | Draws Figures 1–3 and S2–S4 with ggplot2 and copies the map of Figure S1. |
| 4 | [text_numbers.R](scripts/R/text_numbers.R) | [text_numbers.do](scripts/stata/text_numbers.do) | Evaluates the numbers of the text defined in [text_numbers.csv](scripts/spec/text_numbers.csv). |
| 5 | [checks.R](scripts/R/checks.R) | [checks.do](scripts/stata/checks.do) | Compares every table cell and number with the printed values in [data/published](data/published/README.md). |

Both languages read the same specification files, so the two runs compute the same contrasts. [How the specifications work](scripts/spec/README.md).

## How the estimates are rebuilt

For each model, the aggregate files hold three matrices for the temperature terms after the fixed effects and the other covariates have been partialled out: $A = \tilde X^\top\tilde X/n$, $b = \tilde X^\top\tilde y/n$ and the runner-clustered score covariance $M = f\sum_g s_g s_g^\top/n^2$, with $f = [G/(G-1)][(n-1)/(n-k)]$. The coefficients are $\hat\beta = A^{-1}b$ and their covariance is $V = A^{-1}MA^{-1}$, which gives the same estimates and clustered standard errors as the full regression. For the two-way clustered checks the files give $V$ directly. The start-hour component of the gap uses the covariance of the scores of the two gap models, and the spline contrasts weight the two spline coefficients by the basis evaluated at the temperatures being compared. [Guide to the data](data/README.md).

Counts of runs, runner-days and runners are released as lower bounds rounded down to a multiple of ten. Because the $t$ distribution depends on the number of runners, the scripts compute p values and confidence limits at both ends of the interval of runner counts consistent with each bound. No printed value depends on where in that interval the true count lies.

## Definitions used in the tables and text

- The weekly variable `runs` counts days with at least one recorded run with heart-rate data. It is the sum of the daily binary indicator `run`, and appears as **Days with a run** in Tables 2 and S2. The variable name and model identifiers are retained for reproducibility.
- The runner-day panel includes days with complete daily temperature data. The follow-up contains 526,243 runner-days; excluding 22,833 days without complete temperature data leaves 503,410. The panel definitions are in [record_level/INPUTS.md](record_level/INPUTS.md).
- The start-hour component is the difference between the temperature-bin coefficients of the gap models without and with local start-hour indicators. The approximate temperature increases of 12.9 and 12.2 °C use the descriptive difference in mean daily maxima between the top and reference bins, subtracting the estimated widening of the gap. The roughly 6% offset uses the increase with start-hour indicators as its denominator.
- The joint lead test includes all seven non-reference temperature bins in all three lead days (21 coefficients). The reported sum of the three lead coefficients concerns the top temperature bin.
- Lee-type bounds trim outcomes adjusted for runner and calendar-year effects, seasonal terms, weekday indicators and precipitation, retaining the temperature-bin effects. The [aggregate-data guide](data/aggregate/README.md) describes these inputs.

These definitions accompany the manuscript corrections of 4 December 2026. The model specifications, aggregate moments and numerical results are unchanged.

## Analyses with individual records

The [record-level scripts](record_level/README.md) fit the 294 models from the prepared panels of runs, runner-days, runner-weeks and recorded runs and from the time zones of the runs, in R ([record_level/R](record_level/R)) and in Stata with `reghdfe` ([record_level/stata](record_level/stata)). They also compute the Lee-type bounds and the descriptive rates by bin. The R estimates match those of the paper to within $2\times10^{-12}$ for the coefficients and $4\times10^{-10}$ in relative terms for the standard errors ([validation/record_level_vs_paper.csv](validation/record_level_vs_paper.csv)). The Stata coefficients match to within $10^{-10}$ standard errors and the standard errors clustered by runner to within $10^{-4}$ in relative terms, except where `reghdfe` departs from the paper's estimator. Two-way clustered standard errors differ by up to 0.9%, and in the check with runner-specific seasonal cycles the standard errors are 0.3% to 2.1% larger, because `reghdfe` counts each runner's slopes in the small-sample factor, while the coefficients differ by up to $10^{-3}$ standard errors ([validation/record_level_stata_vs_paper.csv](validation/record_level_stata_vs_paper.csv)). The panels derive from the licensed FitRec records and are not distributed. The [source scripts](source_workflow/README.md) rebuild the running cohort from the original FitRec files and prepare the weather requests.

Table S1 and the sample counts come from the descriptive analysis of the earlier version of this project, which also studied heart rate; its code and aggregate data remain available at the tag [`v1.0`](https://github.com/garciawitulski/fitrec-heat-running/tree/v1.0). The scripts render Table S1 from its printed values and do not recompute it, the sample counts or the few other descriptive statistics of the text that come directly from the individual records, such as the countries of the runs on days of 30 °C or more. The clock-change estimates of Section 4.6, Supplementary Section S3 and Table S4 are fitted from the individual records like the other models and reproduced from their moments.

## Data sources

The workout records come from [FitRec](https://cseweb.ucsd.edu/~jmcauley/datasets/fitrec.html) at UC San Diego ([Ni, Muhlstein and McAuley, 2019](https://doi.org/10.1145/3308558.3313643)), under the provider's academic-use conditions. Hourly weather comes from the Copernicus [ERA5-Land](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries) reanalysis. The aggregate files in this repository contain sums and means over many runners and no individual runs, runner identifiers, routes or timestamps.
