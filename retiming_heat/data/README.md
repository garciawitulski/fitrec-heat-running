# Data

## Distributed with the repository

| File | Content |
|---|---|
| `published/estimates.csv` | One row per published estimate: `id`, `estimate`, `se`, `ci_low`, `ci_high`, `p_value`, `observations`, `runners`, `hot_runs` (runs on days of 30 °C or more), `hot_runs_var` (those in fixed-effect cells where the hot-day indicator varies) and `var_share` (share of the within-runner variance of the indicator left by the fixed effects). The mean of the only hot run that starts at 03:00 is left blank |
| `published/figure_data/start_hours.csv` | Share of runs by local start hour on days of 10 to 25 °C and of 30 °C or more, for the average runner with runs on both |
| `published/figure_data/temperature_met.csv` | Mean temperature during the runs by 2 °C of the daily maximum, groups with at least 100 runs and 10 runners |
| `published/figure_data/distribution.csv`, `placebo.csv` | Number of runs by quarter of a degree of heat avoided, with the mean and the shares quoted in the figures |
| `published/figure_data/bounds_curve.csv` | Bounds on the heat avoided by the share of runs that heat removes |
| `figures/hourly_profile.csv` | Mean hourly temperature and share of starts by local hour, for five bands of the daily maximum |
| `figures/figureS1.pdf`, `figureS1.png` | Map of the runs |

## Private inputs of the full run

The terms of the FitRec data do not allow redistribution. The files below hold individual records and stay on the user's computer: in `data/private/`, which git ignores, or in the locations given by the globals of `run.do` (or of a file `paths.do` next to `run.do`, also ignored).

| Global | File | Content |
|---|---|---|
| `HEAT_PANELS` | `sessions.dta` | 106,600 runs with GPS and heart-rate records: runner, date, start, duration, distance, speed, grid cell, daily weather |
| | `runner_days.dta` | Runner-days of the recording period with the weather of the usual cell, runs and workouts by type |
| | `runner_weeks.dta` | Monday-to-Sunday weeks of the runner |
| | `clock_zones.dta`, `clock_changes.dta` | IANA time zone of each run; dates of the clock changes of each zone |
| `HEAT_HOURLY` | `hourly_era5_land.npz` | Hourly ERA5-Land air temperature and dew point by grid cell, UTC |
| `HEAT_WBGT` | `wbgt_inputs_hourly.npz` | Hourly wind speed, surface pressure and solar radiation by grid cell, UTC |
| `HEAT_COUNTRY` | `cell_country.csv` | Country of each grid cell |
| `HEAT_ALLSPORT` | `weekly_allsport.csv` | Weekly minutes by sport from the workout summaries |

The code starts from these files. It does not download FitRec or ERA5-Land and does not build the panels.

### Format of the hourly archives

Both are numpy archives with one long series for each grid cell and period: `keys` (cell), `firsts` (UTC second of the first hour), `offsets` (position of each series in the flat arrays) and one array per variable. `hourly_era5_land.npz` has `t` and `d` in kelvin. `wbgt_inputs_hourly.npz` has `lat`, `lon`, and `ws` (m/s x 100), `sp` (hPa x 50) and `ssrd` (W/m² x 40, mean of the hour that ends at the stamp) as unsigned 16-bit integers, with 65535 for a missing value.

### Work files

The full run writes one row per run, day or week in `data/work/`, or in `HEAT_WORK`. Git ignores that folder; delete it when the run ends and do not share it.
