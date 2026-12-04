# Generated outputs

Generated outputs are excluded from Git. The source-data entry point `run_from_source.R` writes to its selected work directory, by default `data/processed/local/rebuild/`.

| Location | Written by | Contents |
|---|---|---|
| `WORK/stata/` | Stata individual-record models | Model contrasts, descriptive auxiliaries and logs. |
| `WORK/stata/reproduced/` | Stata rendering | Tables, text values, contrasts and validation. |
| `WORK/stata/reproduced/figures/` | R figure script | Seven PDF and seven PNG figures. |
| `outputs/reproduced_stata/` | `do run.do` | Optional verification using the released aggregate files. |

`Rscript --vanilla run.R [Stata results directory]` writes figures into the supplied results directory. Without an argument it reads `outputs/reproduced_stata/`. Set `FITREC_HEAT_OUTPUT` to select a different figure destination.
