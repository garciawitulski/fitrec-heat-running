This repository holds the replication files of two papers:

| Paper | Location |
|---|---|
| *Adapting exercise to heat: timing, participation and activity choice among recreational runners* | Root of the repository, described on this page |
| *How much heat does retiming exercise avoid? Evidence from recreational runners* (García-Witulski and Rabassa) | [`retiming_heat/`](retiming_heat/README.md) |

# Adapting exercise to heat: timing, participation and activity choice among recreational runners

Christian García-Witulski

Replication files for the paper *Adapting exercise to heat: timing, participation and activity choice among recreational runners*. The workflow downloads and prepares the original FitRec and ERA5-Land data in **R**, estimates the models and produces the tables in **Stata**, and draws the figures in **R**.

## Software and data

Use Stata 15 or later and R 4.1 or later. The R entry point can install its dependencies into a local `.R-library/` with `--install`. Stata uses its own commands and Mata; no additional Stata packages are required.

The two original FitRec archives occupy about 3.1 GB. They are downloaded from UC San Diego and checked against the study's SHA-256 hashes. FitRec permits academic use and prohibits redistribution, so individual records and analysis panels stay on the user's computer. Weather downloads require a personal Copernicus Climate Data Store account and acceptance of the [ERA5-Land dataset terms](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries). Configure the account with the native R package [`ecmwfr`](https://bluegreen-labs.github.io/ecmwfr/); keep the token outside this repository.

## Reproduce from the original records

Run these steps from the repository root.

**1. Download and prepare the data in R:**

```sh
Rscript --vanilla run_from_source.R --stage prepare --download --install
```

**2. Estimate the models and produce the tables in Stata:**

```stata
global HEAT_IN "data/processed/local/rebuild/data/record_level"
global HEAT_RL_OUT "data/processed/local/rebuild/stata"
global HEAT_OUT "data/processed/local/rebuild/stata/reproduced"
do run.do source
```

**3. Draw the figures in R:**

```sh
Rscript --vanilla run.R data/processed/local/rebuild/stata/reproduced
```

Alternatively, supply the Stata executable to run all three steps in sequence:

```sh
Rscript --vanilla run_from_source.R --stage all --stata /path/to/Stata --download --install
```

Use `--raw-dir`, `--weather-cache` and `--work-dir` to select existing original files, a compatible weather cache and another local work directory. The [step-by-step guide](source_workflow/README.md) describes separate stages and use of prepared panels.

## Results

Stata writes Tables 1–3 and S1–S4 as HTML and CSV, the estimates and confidence intervals in `estimates/contrasts.csv`, text values in `text/`, and comparisons with 731 table cells and 181 text values in `validation/`. R reads those Stata estimates and writes Figures 1–3 and S1–S4 as PDF and PNG.

Table S1, the country map in Figure S1, the descriptive series in Figure 1 and descriptive text tokens identified by `N` are supplied as published reference inputs. The workflow retains those inputs. Model-based tables, figures and text values use the newly estimated models.

[Panel definitions](record_level/INPUTS.md) · [Stata model guide](record_level/README.md) · [Data guide](data/README.md) · [Validation report](docs/reproducibility_report.md)

For a quick check using the released aggregate data, run `do run.do` in Stata, followed by `Rscript --vanilla run.R`. This optional route does not require the individual data.

## Sources

Workout records: [FitRec, UC San Diego](https://cseweb.ucsd.edu/~jmcauley/datasets/fitrec.html), described by [Ni, Muhlstein and McAuley (2019)](https://doi.org/10.1145/3308558.3313643). Weather: [ERA5-Land hourly time series, Copernicus Climate Data Store](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries). Time-zone boundaries: [timezone-boundary-builder, release 2026d](https://github.com/evansiroky/timezone-boundary-builder/releases/tag/2026d).
