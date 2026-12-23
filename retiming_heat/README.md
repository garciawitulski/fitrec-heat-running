# How much heat does retiming exercise avoid? Evidence from recreational runners

Christian García-Witulski and Mariano Rabassa

Replication files. The analysis and the tables are written in **Stata**; the figures are drawn in **R**, which also prepares the two inputs that Stata cannot read.

## Quick start

From this folder, in Stata:

| Command | What it does | Private data |
|---|---|---|
| `do run.do published` | Writes the 29 tables and the 12 figures from the published estimates | No |
| `do run.do` | Prepares the inputs, estimates every model, writes tables and figures, and compares each estimate with the published one | Yes |
| `do run.do "03 04 06"` | Runs only the steps with those numbers | Yes |

Results go to `output/`: `tables/*.tex`, `figures/*.pdf` and `*.png`, `estimates.csv` and `comparison.csv`.

## Software

- Stata 15 or later. No user-written packages: the estimator (two sets of fixed effects, standard errors clustered by runner, combinations and ratios of coefficients) is in `code/stata/01_engine.do`.
- R 4.1 or later with `data.table`, `haven`, `ggplot2`, `patchwork` and `scales`. If `Rscript` is not on the path, set `HEAT_RSCRIPT` at the top of `run.do`.
- About 4 GB of free memory.

## Data

The running records come from [FitRec](https://mcauleylab.ucsd.edu/public_datasets/gdrive/fitrec/FitRec-Project.html) and the weather from [ERA5-Land](https://cds.climate.copernicus.eu). The terms of the FitRec data do not allow redistribution, so these files hold no record of an individual runner, run, day or week. [data/README.md](data/README.md) describes the inputs that the full run needs and where to put them.

`data/published/` holds the estimates behind every number of the tables and figures. `data/figures/` holds two inputs that this code does not rebuild: the mean hourly temperature profile by band of the daily maximum and the map of the runs.

## Code

| File | Content | Tables and figures |
|---|---|---|
| `code/R/01_inputs.R` | Local noon of every run in UTC (IANA time-zone rules) and hourly weather around it, from the numpy archives | |
| `code/stata/00_setup.do` | Paths, comparison days, bins, controls and fixed effects | |
| `code/stata/01_engine.do`, `02_thermal.do` | Estimator; temperature met by a run at any start time | |
| `03_prepare.do` | Runs, runner-days and runner-weeks | |
| `04_counterfactual.do` | **The routine counterfactual**: temperature of each run at the runner's routine start times | |
| `05_timing_participation.do` | Start times, daily participation, lags, weekly minutes | 2, 6, S4, S5 |
| `06_routine.do` | **Central estimates** and robustness | 3, 4, S1, S_reference |
| `07_selection.do` | Bounds for the runs that heat removes | 4 (panel D), S11, S_bounds; `figure_bounds` |
| `08_descriptives.do` | Samples and means | 1, S2; `figure_room`, `figureS_distribution` |
| `09_time_of_day.do` | **The time-of-day approach** | `table_method1`, S_method1; `figure_method1` |
| `10_take_up.do` | Response to the relief on offer; morning or evening | 7, S9, S12; `figure_timing` |
| `11_routine_year.do` | Routine of the previous 365 days; consecutive hot days | 5, S6, S7 |
| `12_clock_changes.do` | Clock changes | S3 |
| `13_climate_balance.do` | Climate of the runner, balance of the routine, placebo profile | S_climate, S_balance; `figure_placebo` |
| `14_wbgt.do` | Wet-bulb globe temperature (model of Liljegren et al.) | S_wbgt |
| `15_choice.do` | Choice of the start time | `table_choice`, `table_preference`, S_choice; `figure_choice` |
| `16_nonlinear.do` | Non-linear cost of heat | `table_nonlinear`, S_nonlinear; `figure_nonlinear` |
| `17_tables.do` | Fills the templates of `tables/templates/` | All tables |
| `18_compare.do` | Compares every estimate with the published one | |
| `code/R/02_figures.R` | Draws the figures | All figures |

The comparison days of every regression are days with a maximum of 10 to 25 °C, the days from which the routine is taken. The run repeats steps 03, 05, 06, 07, 09 and 14 with days of 15 to 20 °C, which Table S_reference reports.

In the templates each number of a table is an identifier of the estimate and a format, for example `<<central/season/runner_ym/avoided_season/D30plus|e2>>`. The same identifiers are used in `data/published/estimates.csv`, in `output/estimates.csv` and in the do-files. Some figures quoted in the notes below the tables are text and do not change with the run.

## Agreement with the paper

The published numbers were computed in R and Python. This code is a separate implementation in Stata, so the comparison that `18_compare.do` makes, estimate by estimate, checks both. The run of 23 December 2026 (Stata/MP 15, Windows) gives:

- **Estimates and analytical standard errors**: equal to the published ones in every step that was run (largest difference: 0.000005 and 0.00006 standard errors). The central estimate is 0.87 °C (standard error 0.21; 61,227 runs of 579 runners, 1,657 of them on days of 30 °C or more).
- **Hot runs in cells with variation, models with country × week effects** (Tables 4 and S11): the published counts are 4 to 7 runs too high, because a numerical residue of the original regressions passed for variation in cells that have none. The estimates do not change.

  | Sample and fixed effects | Published | This code |
  |---|---|---|
  | All runs, country × week | 1,421 | 1,417 |
  | All runs, runner × year-month and country × week | 1,349 | 1,342 |
  | First runs of the day, country × week | 1,162 | 1,158 |
  | First runs of the day, runner × year-month and country × week | 1,099 | 1,093 |

- **Bootstrap intervals and standard errors** (Table 4, panel D; `table_method1`, `table_preference`, S_bounds, S_reference): the random numbers of Stata are not those of the original run, so they agree only approximately. With 199 draws the limits of the intervals of the heat avoided move by up to 0.1 °C, and none of them changes side with respect to zero.
- **Not yet run in full**: `14_wbgt.do` (S_wbgt and one row of S_reference); its functions reproduce the original code to 0.0000001 °C in 5,000 test hours. The number of hot runs of S12 was added to the code after that run.

## Citation

See [CITATION.cff](CITATION.cff).
