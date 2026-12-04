# Adapting exercise to heat: timing, participation and activity choice among recreational runners

Christian García-Witulski

Replication code for the analysis of recreational running and other recorded workouts in FitRec, linked to hourly ERA5-Land weather. The source workflow prepares the records and fits the models used in the paper. Results are written separately from the reference files supplied with the repository.

## Data and software

Download the two original FitRec archives from UC San Diego through the preparation script. Together they occupy about 3.1 GB. FitRec permits academic use and prohibits redistribution, so the original records and individual analysis panels are not included here. Weather is obtained from the Copernicus Climate Data Store using your own account. Follow the [CDS API setup](https://cds.climate.copernicus.eu/how-to-api) and accept the dataset's terms before downloading.

Use Python 3.12 and R with `data.table`, `fixest`, `arrow`, `ggplot2` and `patchwork`. The preparation dependencies are recorded in [source_workflow/requirements.txt](source_workflow/requirements.txt). Install them in your own environment:

```sh
python -m pip install -r source_workflow/requirements.txt
Rscript --vanilla -e "install.packages(c('data.table','fixest','arrow','ggplot2','patchwork'), repos='https://cloud.r-project.org')"
```

## Run from the original records

From the repository root:

```sh
python -B run_from_source.py --download
```

The command prepares the source records and weather, constructs the session, daily and weekly panels, fits the models in R, and generates the model-based tables, figures and text values. Downloads and intermediate files stay in local, Git-ignored directories. Use `--resume` to reuse estimation and rendering stages whose inputs, code, package versions and outputs still match their saved receipts.

To use existing original files or a different work directory:

```sh
python -B run_from_source.py --raw-dir /path/to/fitrec --work-dir /path/to/rebuild --download --resume
```

[Step-by-step guide](source_workflow/README.md) · [Panel definitions](record_level/INPUTS.md) · [R and Stata model scripts](record_level/README.md)

## Results and checks

The default work directory is `data/processed/local/rebuild/`. Its `reproduction.json` records the locations of the fitted models, results, logs and validation receipts. The regression tables and model-derived figures and text values use the newly fitted models. They are compared with the paper's reference values: 731 table cells and 181 text numbers.

Table S1, the country map in Figure S1, the descriptive series in Figure 1 and descriptive text values identified by `N` in the specification files are supplied as published reference inputs. The rendering stage copies these inputs; it does not reconstruct them from the individual records.

| Output | Contents |
|---|---|
| `tables/` | Tables 1–3 and S1–S4, as HTML and CSV. |
| `figures/` | Figures 1–3 and S1–S4, as PDF and PNG. |
| `estimates/contrasts.csv` | Estimates, clustered standard errors, confidence limits and p values. |
| `text/text_numbers.csv` | Model-derived and referenced numbers used in the text. |
| `validation/` | Comparisons with the paper's printed values. |

## Other ways to run the code

With prepared panels, refit the models and render the results directly:

```sh
python -B run_from_source.py --input-dir /path/to/panels --work-dir /path/to/rebuild --resume
```

For a quick verification using the aggregate files already released with the repository, run `Rscript --vanilla run.R` or, in Stata 15 or later, `do run.do`. The [statistical implementation](docs/statistical_implementation.md) explains this route. The [record-level guide](record_level/README.md) also provides commands for fitting the individual-record models in Stata.

## Sources

Workout records: [FitRec, UC San Diego](https://cseweb.ucsd.edu/~jmcauley/datasets/fitrec.html), described by [Ni, Muhlstein and McAuley (2019)](https://doi.org/10.1145/3308558.3313643). Weather: [ERA5-Land hourly time series, Copernicus Climate Data Store](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries). See the [data guide](data/README.md) for the contents of the released files.
