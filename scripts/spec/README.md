# Specification files

These released specification files identify the contrasts, table cells and text values used by the Stata scripts. R reads the resulting Stata exports to draw the figures. The specifications correspond to the analysis reported in the paper.

## contrasts.csv

One row per contrast, with identifier `model|quantity`. `type` is

- `linear`: the combination $\sum_j w_j\hat\beta_j$ of the coefficients named in `terms`, with the weights in `weights`;
- `joint`: a Wald test that the coefficients in `terms` are jointly zero ($F$ with $q$ and $G-1$ degrees of freedom);
- `timing`: the same combination in `model_id` minus that in `model_2`, using the cross-moment of the two models; this gives the start-hour component of the gap.

The p value of a linear contrast tests that it equals `null_value`, or zero when `null_value` is empty.

Bin contrasts have weight one on a bin indicator (`bin_30plus` is the coefficient on 30 °C or more relative to 15 to 20 °C). Distributed-lag sums add the coefficients of several days. Spline contrasts weight the two spline coefficients by the difference between the basis at two temperatures (`spline_P95`: the 95th percentile against the median), by the difference between the average basis in a bin and in the reference bin (`spline_bin_30plus`), or by the basis along a grid of temperatures relative to the reference bin (`curve_ref_*`, Figure S2). The clock-change models (Supplementary Section S3) report the two jump coefficients and the share of the clock change that carries over to start times, (forward jump − backward jump)/120 minutes, which is tested against zero (`share_of_clock_shift_followed`) and against one (`share_of_clock_shift_followed_vs_one`).

## tables.csv

The cells of Tables 1 to 3 and S2 to S4: table, panel, row order and label, column, contrast and number of decimals. `kind` is `cell` for a coefficient and its standard error, `p` for the rows that print a p value, `plt` for p values printed as <0.001 below that threshold, and `desc` for the counts of Table S4, read from [descriptives.csv](../../data/aggregate/descriptives.csv) with `contrast_id` = `table/bin/quantity`. The scripts print each coefficient on the displayed scale of its model with stars from the two-sided $t$ test ($p<0.01$, $0.05$, $0.10$) and, below it, the standard error in parentheses (delta method for percent changes of log outcomes).

## text_numbers.csv

Each number of the text as an expression. Before evaluation the scripts replace

- `{E:id}`, `{L:id}`, `{H:id}` and `{P:id}` by the estimate, the lower and upper 95% limits and the p value of contrast `id` on the displayed scale;
- `{M:model}` by the mean outcome of a model;
- `{D:table/bin/quantity}` by a value of [descriptives.csv](../../data/aggregate/descriptives.csv);
- `{B:outcome/basis/field}` by a value of [lee_bounds.csv](../../data/aggregate/lee_bounds.csv);
- `{N:macro}` by a descriptive number printed in the paper.

`style` is `num` (one number with `digits` decimals), `ci` (two expressions printed as "low to high") or `pval` ("< 0.001" or "= 0.xxx").

## table_meta.csv

Titles, column headers, fixed-effect rows and notes of the HTML tables.
