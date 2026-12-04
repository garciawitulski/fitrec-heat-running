# Reproducibility

Validation date: 4 December 2026.

The workflow reconstructs the analysis data in R, estimates the models and produces the tables in Stata, and draws the figures in R. See the [replication guide](../README.md) and [source-data instructions](../source_workflow/README.md).

## Validation results

The reconstruction used the original FitRec archives and verified ERA5-Land downloads. Source records, clocks, event selection, weather assignments and the six analytical panels were compared with the data used for the paper. Missingness and nonnumeric values agreed; numerical differences were below an absolute tolerance of `1e-8`.

| Analytical panel | Observations |
|---|---:|
| Sessions | 106,600 |
| Runner-days | 503,410 |
| Runner-weeks | 71,278 |
| Recorded runs | 197,631 |
| Session time zones | 106,600 |
| Clock changes | 1,616 |

Stata estimated the 294 models in the [model catalogue](../data/aggregate/models.csv) from these rebuilt panels and exported 1,804 contrasts, including the derived timing components.

| Output check | Compared | Matched |
|---|---:|---:|
| Printed table cells | 731 | 731 |
| Calculated text values | 181 | 181 |
| Supplied descriptive text values | 46 | 46 |
| Supplied Table S1 cells | 98 | 98 |

The table cells and text values were checked directly against the paper's LaTeX sources, including significance marks. The model sample sizes also agreed with the paper.

R produced seven figures in PDF and PNG from the Stata results. The [numerical comparison](../validation/record_level_stata_vs_paper.csv) reports estimates, standard errors and joint tests. The largest absolute coefficient difference was `1.133e-6` in `lags/run/runner_season`; the largest relative standard-error difference was `2.337e-5` (approximately 0.00234%). Neither changed the checked printed results.

## Scope

Table S1, the Figure S1 map, the descriptive series in Figure 1 and the 46 descriptive text values are supplied reference inputs. The workflow reproduces the model-based results from individual records and retains these descriptive inputs. Their contents are documented in the [published-data guide](../data/published/README.md).

Weather validation used existing provider downloads with verified checksums. The download handler was tested with a provider archive and a simulated transfer; a new authenticated CDS download was not part of this validation.

## Software

Validation used R 4.6.1 on Windows and Stata 15 with native Mata routines. R package versions were data.table 1.18.4, jsonlite 2.0.0, digest 0.6.39, openssl 2.4.2, arrow 26.0.1.1, haven 2.5.5, geosphere 1.6.8, sf 1.1.1, clock 0.7.4, ncdf4 1.24, ecmwfr 2.0.3, ggplot2 4.0.3 and patchwork 1.3.2.

Each reconstruction stage records input, code and output checksums, software versions and execution status in the local work directory.
