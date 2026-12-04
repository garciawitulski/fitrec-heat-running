# Data for the replication

| Directory | Contents |
|---|---|
| [aggregate](aggregate/README.md) | Moments of the 294 models, cross-moments of the paired gap models, spline averages by bin, descriptive rates by bin and the Lee-type bounds. The scripts recompute every estimate of the paper from these files. |
| [published](published/README.md) | The printed values of the paper (table cells, Table S1 and the numbers of the text) used to check the reproduction, the aggregate series plotted in Figure 1 and the map of Figure S1. |
| `record_level/` | Individual panels, not distributed. The [source workflow](../source_workflow/README.md) builds these locally; `--input-dir` selects existing prepared panels. |

The files contain sums, means and cross-products over many runners. They hold no individual runs, runner identifiers, routes or timestamps. Every temperature term of every model is supported by at least 134 runners. Counts of observations are lower bounds rounded down to a multiple of ten, and runner counts are given as the interval between that bound and the smaller of the bound plus nine and the size of the parent cohort (820 runners with runs, also for the clock-change models, and 729 runners in the daily panel).

The original workout records come from [FitRec](https://cseweb.ucsd.edu/~jmcauley/datasets/fitrec.html) at UC San Diego under the provider's academic-use conditions, and the weather from the Copernicus [ERA5-Land](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries) reanalysis.
