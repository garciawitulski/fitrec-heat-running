# Source preparation implementation

`../05_build_panels.py` installs this implementation in the requested local work directory. `prepare.py` is the adapter; `project/` preserves the relative layout expected by the original functions. No other project checkout, saved estimate or physiological cohort is read.

`source_manifest.json` records the SHA-256 of every distributed implementation file. Where code was extracted or configuration was reduced, it also records the original SHA-256 and the exact kind of change. Technical parameter values and analytical transformations are retained.

| Stage | Inputs | Transformation | Local outputs |
|---|---|---|---|
| Source | Original FitRec HR and metadata archives | Parse the source records; join workout identifiers; apply the original clock resolution, signal repair and duplicate-event rules; retain original metadata row order | HR/metadata audits, clock records, running records, metadata history |
| Weather selection | Running records and clock audit | Apply the original calendar/span, geography, clock and event rules | 115,036 weather-history sessions from 862 runners |
| Weather linkage | ECMWF mask and ERA5-Land hourly temperature/dewpoint | Original land-aware cell selection and acquisition phases; original run-hour exposure and complete local-calendar-day rules | Linked sessions and runner-day panel |
| Daily history | Main sessions, base ERA5-Land and separately acquired boundary hours | Original usual-cell and usual-zone tie rules; local calendar days from 14 days before the first main-session anchor to the last anchor | Daily temperature series used for leads and lags |
| Other weather | Original temperature-request windows | Original precipitation, wind and radiation validation, timestamp convention and local-day aggregation | Session/day weather controls |
| Analysis inputs | Linked sessions, daily panel and metadata history | Original solar-time, complete-week, recorded-run, workout-type and clock-change transformations; existing record-level exporters | Six Parquet files and six Stata files under `data/record_level/` |

The main session and runner-day panels use the original base temperature windows. Extra boundary hours enter the daily history only. The unused 0.25-degree ERA5 sensitivity is not acquired: its legacy internal temperature fields remain missing and do not enter SSM sample filters or exported variables.

Behavioral eligibility uses the historical presence of recorded HR readings, represented by nonmissing `hr_min` in the source audit. Its availability agrees exactly with the original cohort criterion for all 253,020 source records. The corrected `hr_mean` still uses admissible 40–220 beats/min readings; missing corrected HR does not remove otherwise eligible sessions from the behavioral sample.

The archived extra-weather release contains one unavailable response. The adapter verifies the whole request-plan fingerprint and the complete availability-vector fingerprint, for either the archived plan or its SSM subset. It does not accept an arbitrary missing response.

Every stage writes local counts and a receipt under `data/metadata/source_workflow/`. Receipts record code, inputs, outputs and package versions; weather receipts also record plan and acquisition-receipt hashes. Later stages reject changed upstream inputs. Raw archives and provider payloads are read-only; mutable receipt/cache metadata is copied into the workspace.

NetCDF reads use up to four independent processes, with at most twice that many requests pending. Each process runs the original temperature or A3 reader; the original index/store assembler consumes results in receipt/request-plan order and applies its unchanged checks and cache writing. `--workers 1` uses the original serial functions.

The source audit records observed raw field types and missingness. No numerical value is recoded as missing merely because it resembles a missing-value code. For final variable definitions and estimation inputs, see the repository's record-level data documentation.
