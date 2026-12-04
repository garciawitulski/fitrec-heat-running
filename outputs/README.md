# Outputs

The direct R and Stata commands below write their results here. Nothing in this directory is tracked except this file. The source-data entrypoint `run_from_source.py` instead writes to its selected work directory (by default `data/processed/local/rebuild/`); `reproduction.json` identifies the current result paths.

| Location | Written by | Contents |
|---|---|---|
| `reproduced/` | `Rscript --vanilla run.R` | Tables (HTML and CSV), figures (PDF and PNG), contrasts, numbers of the text and the comparison with the paper (`validation/`). Set `FITREC_HEAT_OUTPUT` to write elsewhere. |
| `reproduced_stata/` | `do run.do` | The same tables, contrasts, numbers and comparison from Stata, and the log `run_log.txt`. |
| `record_level/` | `record_level/R/01_models.R` | Contrasts and moments of every model fitted from the individual records. |
| `record_level_stata/` | `record_level/stata/run.do` | Contrasts fitted in Stata, the bounds, the rates by bin, the comparison with the paper and the logs. |
