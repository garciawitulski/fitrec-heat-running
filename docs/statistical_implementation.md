# Statistical implementation

## Aggregate verification

For each model, the aggregate files hold three matrices for the temperature terms after the fixed effects and the other covariates have been partialled out: $A = \tilde X^\top\tilde X/n$, $b = \tilde X^\top\tilde y/n$ and the runner-clustered score covariance $M = f\sum_g s_g s_g^\top/n^2$, with $f = [G/(G-1)][(n-1)/(n-k)]$. The coefficients are $\hat\beta = A^{-1}b$ and their covariance is $V = A^{-1}MA^{-1}$, which gives the same estimates and clustered standard errors as the full regression. For the two-way clustered checks the files give $V$ directly. The start-hour component of the gap uses the covariance of the scores of the two gap models, and the spline contrasts weight the two spline coefficients by the basis evaluated at the temperatures being compared. [Guide to the data](../data/README.md).

Counts of runs, runner-days and runners are released as lower bounds rounded down to a multiple of ten. Because the $t$ distribution depends on the number of runners, the scripts compute p values and confidence limits at both ends of the interval of runner counts consistent with each bound. No printed value depends on where in that interval the true count lies.

## Definitions used in the tables and text

- The weekly variable `runs` counts days with at least one recorded run with heart-rate data. It is the sum of the daily binary indicator `run`, and appears as **Days with a run** in Tables 2 and S2. The variable name and model identifiers are retained for reproducibility.
- The runner-day panel includes days with complete daily temperature data. The follow-up contains 526,243 runner-days; excluding 22,833 days without complete temperature data leaves 503,410. The panel definitions are in [record_level/INPUTS.md](../record_level/INPUTS.md).
- The start-hour component is the difference between the temperature-bin coefficients of the gap models without and with local start-hour indicators. The approximate temperature increases of 12.9 and 12.2 °C use the descriptive difference in mean daily maxima between the top and reference bins, subtracting the estimated widening of the gap. The roughly 6% offset uses the increase with start-hour indicators as its denominator.
- The joint lead test includes all seven non-reference temperature bins in all three lead days (21 coefficients). The reported sum of the three lead coefficients concerns the top temperature bin.
- Lee-type bounds trim outcomes adjusted for runner and calendar-year effects, seasonal terms, weekday indicators and precipitation, retaining the temperature-bin effects. The [aggregate-data guide](../data/aggregate/README.md) describes these inputs.

These definitions accompany the manuscript corrections of 4 December 2026. The model specifications, aggregate moments and numerical results are unchanged.
