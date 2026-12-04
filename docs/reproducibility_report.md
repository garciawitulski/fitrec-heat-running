# Native R and Stata reproducibility report

Validation date: 4 December 2026. Development baseline: commit `907d467`; the checks below concern the subsequent conversion on branch `r-stata-workflow`.

**Current status:** the native R/Stata workflow is complete, using the original FitRec archives and verified weather cache. The source intermediates and every field of the six rebuilt analysis panels passed comparison with the reference implementation. Stata estimation on those panels reproduced all 731 checked table cells and 181 checked text values. R produced seven PDF and seven PNG figures from the final Stata results.

## Implementation and execution coverage

[run_from_source.R](../run_from_source.R) prepares the original records and weather in R. [run.do](../run.do) runs the individual-record models, tables, text values and numerical checks in native Stata and Mata. [run.R](../run.R) draws the figures from the Stata exports. The registered specifications and released reference data are retained.

The completed comparisons used the original FitRec archives and the verified, previously acquired weather cache. The native CDS response handler was tested with an original provider archive and a mocked HTTP transfer. A new authenticated CDS download was **not** executed during these checks; no claim of testing a fresh remote acquisition is made.

## Complete source-record reconstruction

The source stage read the original FitRec archives, completed all 250 running-signal chunks, and finished successfully. The comparison aligned pseudonymous records across implementations and checked the following files:

| Intermediate file | Rows | Fields compared |
|---|---:|---:|
| HR-record audit | 253,020 | 17 |
| Metadata records | 962,190 | 18 |
| Metadata workout history | 962,190 | 10 |
| Running-session records | 117,902 | 32 |
| Running-session clocks | 117,902 | 20 |

All checked fields had identical missingness. Nonnumeric values agreed exactly, and no numerical difference exceeded the comparison's absolute tolerance of `1e-8`. The largest differences in the HR audit were `3.568e-11` km for GPS distance and `2.829e-9` m/s for median GPS speed. Event classifications, keep flags, source ordering and clock decisions agreed. The aggregate comparison is recorded locally in `native_source_comparison.json`.

## Complete weather and analysis-panel reconstruction

The weather and panel stages completed successfully using the source records reconstructed above and the verified provider cache. All six analysis files were compared with the approved panels after aligning pseudonyms and ordering observations by the panel keys. Row counts, column names and missingness agreed; nonnumeric fields agreed exactly. Every numeric difference was below the absolute comparison tolerance of `1e-8`.

| Final panel | Rows | Columns | Largest absolute numeric difference |
|---|---:|---:|---|
| Sessions | 106,600 | 32 | `2.474e-9` m/s, median GPS speed |
| Runner-days | 503,410 | 53 | `9.281e-14` hours, sunrise |
| Runner-weeks | 71,278 | 26 | `6.906e-11` km, total running distance |
| Recorded runs | 197,631 | 12 | `1.110e-16`, seasonal terms |
| Session time zones | 106,600 | 2 | Zero |
| Clock changes | 1,616 | 3 | Zero |

The local evidence is `native_panel_comparison.json`, the completed source/weather/panel receipts, and the corresponding execution logs. These results verify the native R path from the original FitRec archives and cached weather responses through the six analytical inputs.

## Completed component comparisons

The following earlier component checks used existing intermediate data and reference outputs.

| Component | Observed result |
|---|---|
| Source signal and clock functions | Compared fields had identical missingness, event decisions and clock values. GPS distances differed by at most `2.208e-11` km in the checked source chunk. |
| Event selection and metadata history | Event classes, keep flags and ordering agreed for 117,902 running records; the checked metadata-history fields agreed. |
| Time-zone assignment | All 117,902 assignments agreed. |
| Weather assignment | Assignment status, selected cells, temperatures, dew points and missingness agreed. Differences in computed assignment distances were at floating-point precision. |
| Additional weather | Precipitation and radiation agreed exactly; the largest wind-speed difference was `3.553e-15` m/s, with identical missingness. |
| Behavioural panels and weather history | Local-day boundaries and daily maxima agreed. The 575,342-row daily history agreed in values and missingness. |
| Six analysis-file exports | Row counts, column names, missingness and nonnumeric values agreed. All numeric differences were below `1e-10`; the largest was `2.274e-13` in weekly running minutes. |

The earlier export comparison used the same six panel row counts reported above. Its inputs were existing intermediates; the complete native reconstruction was checked separately.

Local evidence records include `source_unit_comparison.json`, `source_rule_comparison.json`, `timezone_comparison.json`, the weather comparison summaries, `panel_check/validation.json` and the behaviour/history summaries. They contain aggregate comparison results; individual records and location-linked requests are not released.

## Stata estimation and R figures from rebuilt panels

Stata was run in batch by model group on the six panels reconstructed above. The completed model groups were followed by Stata rendering and numerical comparison, then R figure generation. The [model catalogue](../data/aggregate/models.csv) contains 294 registered models. The final exported comparison contains 1,804 contrasts across those models and seven derived timing-component identifiers.

| Output check | Compared | Matched |
|---|---:|---:|
| Printed table cells | 731 | 731 |
| Printed text values | 181 | 181 |

R generated seven PDF and seven PNG figures from these final Stata results. The completed figure receipt was verified against all four input files and fourteen figure outputs, with no hash differences. Table S1, the Figure S1 map, the Figure 1 descriptive series and text tokens of type `N` remain supplied reference inputs, as described in the [source guide](../source_workflow/README.md).

The [final numerical comparison](../validation/record_level_stata_vs_paper.csv) retains the differences before display rounding. The largest absolute coefficient difference was `1.133e-6` on the probability scale in the distributed-lag model with runner-specific seasonal terms (`lags/run/runner_season`, day 6). The largest relative standard-error difference was `2.337e-5`, or approximately 0.00234%, in the same model at day 7. These differences did not change any of the 731 checked table cells or 181 checked text values.

## Software and provenance

The checks used R 4.6.1 on Windows. The Stata scripts specify version 15 and use native commands and Mata. The recorded R packages were data.table 1.18.4, jsonlite 2.0.0, digest 0.6.39, openssl 2.4.2, arrow 26.0.1.1, haven 2.5.5, geosphere 1.6.8, sf 1.1.1, clock 0.7.4, ncdf4 1.24, ecmwfr 2.0.3, ggplot2 4.0.3 and patchwork 1.3.2.

Local receipts and `reproduction.json` record stage-specific code, input and output hashes, software versions and execution status. The source, weather, panel, estimation and figure stages are complete. The estimation receipt documents the Stata batch execution by model group; the final reproduction record reports completion of the figure stage.
