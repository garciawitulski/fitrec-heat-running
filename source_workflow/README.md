# Reproduce the analysis from source data

The workflow uses R for source preparation and figures, and Stata for estimation, tables and text values. All individual files remain local. Run commands from the repository root.

## Software

Use R 4.1 or later and Stata 15 or later. `--install` installs missing R packages into `.R-library/`: data.table, jsonlite, digest, openssl, arrow, haven, geosphere, sf, clock, ncdf4, ecmwfr, ggplot2 and patchwork. System libraries needed to install sf, ncdf4 or arrow may be required on Linux; use the packages' installation instructions.

The Stata scripts use native Stata and Mata. R does not fit the models or format the tables. `run.R` reads the estimates exported by Stata.

## Data access

The two [FitRec archives](https://cseweb.ucsd.edu/~jmcauley/datasets/fitrec.html) total 3,083,644,980 compressed bytes. R verifies their SHA-256 hashes before reading them and never overwrites an existing original archive. FitRec prohibits redistribution of individual records.

Weather is downloaded through the native R package [ecmwfr](https://bluegreen-labs.github.io/ecmwfr/). Register with the [Climate Data Store](https://cds.climate.copernicus.eu/how-to-api), accept the ERA5-Land time-series terms, and use `ecmwfr::wf_set_key()` to configure your personal token outside the repository. The scripts never distribute a token. The first reconstruction requires thousands of requests; preserve the local weather cache for subsequent runs.

Time-zone boundaries are pinned to timezone-boundary-builder release 2026d. The downloaded archive, its checksum and source metadata remain in the local work directory.

## Complete preparation

```sh
Rscript --vanilla run_from_source.R --stage prepare --download --install
```

The default raw-data directory is `data/raw/`; the default work directory is `data/processed/local/rebuild/`. Both are ignored by Git. To use existing downloads and a different work directory:

```sh
Rscript --vanilla run_from_source.R --stage prepare --raw-dir /path/to/FitRec --weather-cache /path/to/data/external --work-dir /path/to/rebuild --download
```

`--weather-cache` uses the specified cache in place. Existing originals and their receipts are verified; enabling downloads adds missing responses. Without `--download`, absent required source files stop the run. Original weather payloads, request plans and all participant-linked locations remain local.

## Separate stages

Use the same `--work-dir` throughout, and the same `--weather-cache` on weather and panel stages when using an external cache.

```sh
Rscript --vanilla run_from_source.R --stage source --raw-dir /path/to/FitRec --work-dir /path/to/rebuild --download
Rscript --vanilla run_from_source.R --stage weather --work-dir /path/to/rebuild --download
Rscript --vanilla run_from_source.R --stage panels --work-dir /path/to/rebuild
```

| Stage | Work |
|---|---|
| source | Parse records; link metadata; reconstruct clocks; repair GPS geometry; select duplicate-event representatives; prepare workout history. |
| weather | Build requests, verify or download weather, assign grid cells and construct session/day weather. |
| panels | Build the six Stata input files, including lagged weather and weekly outcomes. |
| estimate | Run Stata models, tables, text values and reference checks. Requires `--stata`. |
| figures | Draw the figures from the Stata results. |
| prepare | Run source, weather and panels. |
| all | Run preparation, Stata estimation and R figures. Requires `--stata`. |

The source stage uses up to four workers (`--workers 1` selects serial execution). Each stage writes a receipt and the entry point records completion or failure in `reproduction.json`.

The weather reconstruction preserves the archived sample coverage, including one unavailable supplemental-weather response. Other missing responses stop the run. Boundary-hour weather contributes to lag/lead histories; it does not enlarge the primary session/day exposure sample. The historical HR-availability filter is preserved while HR means use valid observations between 40 and 220 bpm.

## Stata tables and R figures

After preparation, run in Stata:

```stata
global HEAT_REPO "/path/to/fitrec-heat-running"
global HEAT_IN "/path/to/rebuild/data/record_level"
global HEAT_RL_OUT "/path/to/rebuild/stata"
global HEAT_OUT "/path/to/rebuild/stata/reproduced"
do "$HEAT_REPO/run.do" source
```

Then draw figures:

```sh
Rscript --vanilla run.R /path/to/rebuild/stata/reproduced
```

The six individual inputs are `sessions`, `runner_days`, `runner_weeks`, `recorded_runs`, `clock_zones` and `clock_changes`, written in Stata and Parquet formats. See [the input definitions](../record_level/INPUTS.md).

To refit existing panels and draw figures in one command:

```sh
Rscript --vanilla run_from_source.R --stage all --input-dir /path/to/panels --work-dir /path/to/rebuild --stata /path/to/Stata
```

On Windows, quote the full executable path, for example `--stata "C:/Program Files/Stata/StataMP-64.exe"`. Stata is launched in batch; logs remain in the work directory. The installed Stata license is required.

## Output scope

Stata generates the model-based tables and text values, and exports the coefficients, confidence limits, spline coordinates and descriptive auxiliaries used by the R figures. Tables and text are checked against 731 and 181 published reference values respectively.

Table S1, the country map in Figure S1, the descriptive series in Figure 1 and text tokens of type `N` remain supplied reference inputs. No reconstruction of those descriptive inputs is claimed. Source data, local panels, weather requests, credentials and generated outputs are excluded from version control.
