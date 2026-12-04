# Maintainer scripts

These scripts support panel export and the assembly of model outputs. The [source-data entrypoint](../run_from_source.py) calls aggregate assembly automatically after fitting the individual-record models, using the released reference values for validation; it does not require manuscript source files.

| Script | Purpose |
|---|---|
| [export_record_level.py](export_record_level.py) | Writes the four record-level panels (Parquet and Stata) from the prepared analysis files, with integer runner codes. |
| [export_clock_zones.py](export_clock_zones.py) | Writes the time zone of each run and the dates of the switches to and from daylight saving time (Parquet and Stata) for the clock-change models. |
| [assemble_aggregate.py](assemble_aggregate.py) | Builds `data/aggregate/` from the outputs of `record_level/R/01_models.R`, applying the disclosure rule, and extracts the printed values of the paper into `data/published/`. |
| [build_specs.py](build_specs.py) | Writes `scripts/spec/contrasts.csv`, `tables.csv` and `text_numbers.csv`, and checks the panel and row labels of `tables.csv` against the printed cells. |
| [compare_with_paper_outputs.py](compare_with_paper_outputs.py) | Compares the R record-level contrasts with those saved by the paper's estimation code (`validation/record_level_vs_paper.csv`). |
