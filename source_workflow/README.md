# Reproduce the analysis from source data

Run the commands from the repository root. [run_from_source.py](../run_from_source.py) connects source preparation, individual-record estimation and rendering. Each stage writes into the selected work directory, rather than changing the released reference data.

## Set up the environment and source access

Use Python 3.12 and R. Install the Python packages in a virtual environment and the R packages in your own R library:

```sh
python -m venv .venv
# Activate .venv using the command for your operating system.
python -m pip install -r source_workflow/requirements.txt
Rscript --vanilla -e "install.packages(c('data.table','fixest','arrow','ggplot2','patchwork'), repos='https://cloud.r-project.org')"
```

On Windows, activate with `.venv\Scripts\Activate.ps1` in PowerShell. On macOS or Linux, use `source .venv/bin/activate`.

FitRec is available for academic use from [UC San Diego](https://cseweb.ucsd.edu/~jmcauley/datasets/fitrec.html). The provider prohibits redistribution. The two original archives total 3,083,644,980 compressed bytes; the downloader checks their SHA-256 checksums before use. Individual records, location-linked weather requests and generated panels remain local.

For weather downloads, configure your own account following the [CDS API instructions](https://cds.climate.copernicus.eu/how-to-api) and accept the [ERA5-Land hourly time-series](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries) terms in the catalogue. Keep the token in your own CDS configuration, outside the repository. The code uses `cdsapi.Client()`; it does not contain or distribute a token.

The preparation obtains air temperature, dew point and the additional weather fields needed for precipitation, wind and radiation. Separate requests for boundary hours support the daily distributed-lag and lead models; they do not expand the main session exposure sample. Downloads run only when `--download` is supplied.

## Complete run

```sh
python -B run_from_source.py --download
```

The default original-data directory is `data/raw/`; the default work directory is `data/processed/local/rebuild/`. Both are excluded from Git. To select existing original files and another work directory:

```sh
python -B run_from_source.py --raw-dir /path/to/fitrec --work-dir /path/to/rebuild --download
```

The initial run reads both FitRec archives and may require thousands of weather requests. Keep the work directory so that subsequent stages can reuse successful downloads.

Use a new work directory for a new reconstruction. The workflow rejects unrelated existing files and verifies cached inputs before reuse. The original FitRec archives are never overwritten.

## Run one stage at a time

Start with an inventory; this command does not download data or write files:

```sh
python -B run_from_source.py --stage inspect --raw-dir /path/to/fitrec --work-dir /path/to/rebuild
```

Then run the stages in order, using the same work directory:

```sh
python -B run_from_source.py --stage source --raw-dir /path/to/fitrec --work-dir /path/to/rebuild --download
python -B run_from_source.py --stage weather --raw-dir /path/to/fitrec --work-dir /path/to/rebuild --download
python -B run_from_source.py --stage panels --raw-dir /path/to/fitrec --work-dir /path/to/rebuild
python -B run_from_source.py --stage estimate --work-dir /path/to/rebuild --resume
python -B run_from_source.py --stage render --work-dir /path/to/rebuild --resume
```

| Stage | Work performed |
|---|---|
| `source` | Read and link the original workout and metadata records; reconstruct clocks, resolve duplicate events and derive the recorded signals and workout history. |
| `weather` | Construct the request plans, obtain or validate the weather cache, link sessions to eligible grid cells and construct weather for local days and follow-up. |
| `panels` | Construct session, runner-day, complete runner-week and recorded-run panels, plus time zones and clock-change dates. |
| `estimate` | Fit the seven existing R model groups: sessions, daily outcomes, start-time windows, distributed lags, weekly totals, clock changes and selection. |
| `render` | Generate tables and model-derived figures and text values from the fresh fits, then compare them with the published reference values. |

`prepare` runs the first three stages. `all`, the default, then estimates and renders. `--dry-run` prints the selected commands without running them. `--rscript /path/to/Rscript` selects a particular R installation. Preparation uses four workers by default; `--workers 2` reduces parallel processing, and `--workers 1` reads weather files sequentially.

The `--resume` option applies to estimation and rendering. A completed stage is reused only when its input, code, package-version and output hashes still match its receipt. Missing or changed outputs are recomputed. Source preparation uses its own validated weather cache; `--resume` does not skip source preparation.

If you already have a compatible cache from this workflow, provide `--weather-cache /path/to/data/external` once to populate a new work directory. Continue subsequent stages with the same work directory, omitting `--weather-cache`. The workflow retains the weather coverage used in the archived analysis, including one unavailable supplemental-weather response. Without `--download`, any other missing weather response stops preparation. Missing responses are not imputed.

## Prepared panels and results

The panels are written to `WORK/data/record_level/` as Parquet and Stata files. [INPUTS.md](../record_level/INPUTS.md) defines the variables and sample units. To fit existing panels directly:

```sh
python -B run_from_source.py --input-dir /path/to/panels --work-dir /path/to/rebuild --resume
```

`WORK/reproduction.json` identifies the model outputs, rendering directory and receipts. Logs are under `WORK/logs/`. The rendering checks compare 731 table cells and 181 text numbers against the paper. The reference files under the repository's `data/aggregate/` and `data/published/` are not replaced.

The rendering stage uses fresh individual-record fits for the regression estimates. It retains Table S1, the Figure S1 map, the Figure 1 descriptive series and text tokens `N` as supplied reference inputs; those displays and descriptive values are not reconstructed by this stage. [Statistical implementation](../docs/statistical_implementation.md).

The source audits use local pseudonyms. Recreating them can change internal identifiers and the ordering of runner resamples, so panel file hashes and bootstrap-percentile outputs need not match a historical run byte for byte. The workflow records its own input and output hashes and checks the displayed model results.

## Code provenance

[pipeline/source_manifest.json](pipeline/source_manifest.json) identifies the original implementation files bundled with the preparation workflow and their checksums. [05_build_panels.py](05_build_panels.py) installs that code into the local work directory and [pipeline/prepare.py](pipeline/prepare.py) invokes the preparation functions used by this analysis. The historical project checkout and the manuscript source files are not required.

The earlier numbered scripts `01_get_fitrec.R` to `04_fetch_weather.py` remain available for the original source-count and initial-request checks. The complete entrypoint is `run_from_source.py`.
