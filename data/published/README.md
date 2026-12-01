# Printed values and figure series

These files hold what the paper prints, so that the scripts can check the reproduction against it, the aggregate series plotted in Figure 1 and the map of Figure S1.

| File | Contents |
|---|---|
| `table_cells.csv` | Every cell of Tables 1 to 3 and S2 to S4 as printed: table, panel, row, column, kind (`estimate` or `se`), the printed value and the significance stars. Empty cells of Table S3 mark checks that do not apply. |
| `tableS1_cells.csv` | Table S1 as printed (descriptive statistics of the runners, the runs and the daily panel). |
| `numbers.csv` | Every number of the text as printed (`macro`, `printed`). The models and the aggregate files reproduce the 181 numbers defined in [scripts/spec/text_numbers.csv](../../scripts/spec/text_numbers.csv); the other 46 are sample counts and descriptive statistics. |
| `figures/figure1_hourly.csv` | Mean hourly temperature (°C) and share of runs starting in each local hour, for five bands of the daily maximum (Figure 1b and 1c). |
| `figures/figure1_session_temperature.csv` | Mean daily maximum and mean temperature during runs in 2 °C bins of the daily maximum, with the number of runs (Figure 1d). |
| `figures/figure1_daily_runs.csv` | Share of runner-days with a recorded run in 2 °C bins, for weekdays and weekends (Figure 1e). |
| `figures/figure_S1_map.pdf`, `figure_S1_map.png` | The map of Figure S1 as published: sessions per region and the share of sessions on days of 25 °C or more, for regions with at least 100 sessions and 10 runners. It is drawn from the positions of the individual runs, so the scripts copy it rather than redraw it. |

Figure 1a uses the shares of runs and runner-days by 5 °C bin in [data/aggregate/descriptives.csv](../aggregate/descriptives.csv). Each cell of the Figure 1 series contains at least 10 runners and 100 runs or runner-days. Minus signs are the Unicode character U+2212, as printed.
