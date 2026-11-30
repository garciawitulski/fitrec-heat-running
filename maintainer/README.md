# Maintainer scripts

These scripts prepared the files of this repository from the private analysis panels. A researcher reproducing the paper does not need them.

| Script | Purpose |
|---|---|
| [export_record_level.py](export_record_level.py) | Writes the four record-level panels (Parquet and Stata) from the prepared analysis files, with integer runner codes. |
| [assemble_aggregate.py](assemble_aggregate.py) | Builds `data/aggregate/` from the outputs of `record_level/R/01_models.R`, applying the disclosure rule, and extracts the printed values of the paper into `data/published/`. |
| [build_specs.py](build_specs.py) | Writes `scripts/spec/contrasts.csv`, `tables.csv` and `text_numbers.csv`. |
| [compare_with_paper_outputs.py](compare_with_paper_outputs.py) | Compares the R record-level contrasts with those saved by the original estimation code (`validation/record_level_vs_paper.csv`). |
