# Inputs for the record-level models

The four panels below are built from the FitRec records linked to hourly ERA5-Land weather (see the [source scripts](../source_workflow/README.md)), and [maintainer/export_record_level.py](../maintainer/export_record_level.py) writes each one as Parquet and as a Stata file. Two smaller files, written by [maintainer/export_clock_zones.py](../maintainer/export_clock_zones.py), give the time zone of each run and the dates of the switches to and from daylight saving time for the clock-change models. Runners carry integer codes in place of the FitRec user identifiers. [input_checksums.csv](input_checksums.csv) gives the SHA-256 checksums of the files used for the paper.

Temperatures are in °C, precipitation in millimetres per day, wind speed in metres per second at 10 m, solar radiation in MJ m⁻² per day, times of sunrise and sunset in local hours, speed in metres per second, duration in minutes and distance in kilometres. Logarithms are natural. The seasonal terms are two pairs of annual sine and cosine terms of the day of the year, and `dow` codes the day of the week.

## sessions (106,600 runs by 820 runners, 2006 to 2016)

One row per run. `runner_id`, `session_id`, `local_date`, `year_month`, `year`, `dow`, `weekend`; `cell_10km` (weather grid cell of the run) and `at_usual_cell` (the runner's usual cell); `day_max_c` (daily maximum at the run's cell), `a3_precip_mm`, `a3_wind_ms`, `a3_rad_mj`, `day_max_dew_c`, `sunrise_h`, `sunset_h`; `geo_mean_y` (mean latitude of the run's GPS positions, whose sign gives the hemisphere in the seasonal check); outcomes `start_minutes_local` (minutes after local midnight), `start_hour`, `start_before_09`, `start_after_19`, `gap_c` (daily maximum minus the mean hourly temperature over the hours of the run), `session_day_percentile` (rank of that temperature among the day's hourly values, 0 to 1), `gps_speed_median_m_s`, `log_duration`, `log_distance`, `duration_minutes`, `gps_distance_km`.

## runner_days (503,410 runner-days of 729 runners)

One row per runner and day with complete daily temperature data between the first and the last session at the runner's usual grid cell, with the weather of that cell. The follow-up window contains 526,243 runner-days; excluding 22,833 days without complete daily temperature data leaves 503,410 runner-days. `runner_id`, `date_key`, `year_month`, `year`, `dow`, `weekend`, `usual_runner` (at least 80% of the runner's sessions at the usual cell); `day_max_c`, `a3_precip_mm`, `a3_wind_ms`, `a3_rad_mj`, `day_max_dew_c`, `sunrise_h`, `sunset_h`; the daily maxima and precipitation of days $t-7$ to $t+3$ (`tmax_lag0` to `tmax_lag7`, `tmax_lead1` to `tmax_lead3`, `precip_lag0` to `precip_lag7`, `precip_lead1` to `precip_lead3`); outcomes `run` (an indicator of at least one run with heart-rate data on the day), `run_any_recorded` (a run with or without heart-rate data) and `sport_*`, indicators of at least one workout of each type from the workout summaries (any sport, outdoor running, treadmill running, outdoor cycling and its recreation and transport labels, indoor cycling, walking or hiking, swimming, indoor training and any indoor session).

## runner_weeks (71,278 runner-weeks)

One row per runner and Monday-to-Sunday week with all seven days of follow-up. `runner_id`, `week`, `year_month`, `year`, `usual_runner`, seasonal terms evaluated on the Thursday; `wbin_*`, the number of days in each 5 °C bin of the daily maximum; weekly means of daily precipitation, wind and radiation with the number of days observed (`days_a3_*`); outcomes `minutes` (total running minutes), `km` (total running kilometres), `runs` (the sum of the daily `run` indicator, counting days with at least one run with heart-rate data) and `any_workouts` (workouts in any sport). Multiple runs on a day contribute one day to `runs`; the code retains that variable name.

## recorded_runs (197,631 runs by 728 runners)

One row per run recorded by the runners of the daily panel, with or without heart-rate data. `runner_id`, `run_id`, `date_key`, `year`, `dow`, seasonal terms, `day_max_c`, `a3_precip_mm` and `has_hr_record`.

## clock_zones (one row per run matched to a time zone)

`session_id` (as in `sessions`) and `gps_iana_zone`, the IANA time zone at the median GPS position of the run, the zone used to convert the start time to local time. Runs are matched to the clock audit of the project by runner, local date and start time.

## clock_changes (switches to and from daylight saving time, October 2005 to March 2017)

One row per switch in each zone of `clock_zones`: `gps_iana_zone`, `change` (the first local date with the new offset from UTC at noon, `YYYY-MM-DD`) and `forward` (1 for the switch to summer time). The file holds only the public time-zone rules.
