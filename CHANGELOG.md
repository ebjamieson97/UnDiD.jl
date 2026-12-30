# Changelog

## 1.0.0

The package was written anew. It gives the same results as version 4.0.0 of the R package
[undidR](https://github.com/ebjamieson97/undidR), version 3.0.0 of the Stata package [undid](https://github.com/ebjamieson97/undid) and
version 1.0.0 of the Python package undidpy, and its CSV files can be mixed with theirs. The arguments and results have the same names as
theirs. Code written for earlier versions has to be changed.

### Estimates

- **Common adoption:** the ATT comes from one regression of the mean outcomes on silo and time fixed effects, instead of from one difference
  per silo. Every silo only creates its trends data file.
- **Staggered adoption:** every ATT(r,t) is computed first, and the other ATTs are averages of these. Before, the differences of all silos
  were pooled.
- **Covariates:** the new `implementation = "region"` in `create_diff_df()` estimates one effect per covariate and silo. The results are those of
  `ccc = "region"` in DiDInt.jl.
- **Dates** are matched to periods as in DiDInt.jl.
- **Aggregations** are those of DiDInt.jl: `"cohort"`, `"region"`, `"simple"`, `"rgt"`, `"time"`, `"calendar"` and `"policy"` with its variants.
- **Inference:** the standard errors are HC1 by default (`hc` for others), the jackknife is centered at its mean and needs two treated and two
  control silos, and the randomization inference p-values count the actual assignment and are kernel-smoothed if there are few permutations.

### Interface

- The package is now called `UnDiD` instead of `Undid`: write `using UnDiD`.
- `undid_stage_two()`: the date format is only needed if the dates are strings (`silo_date_format`), and covariates can be categorical
  (`factor`). The argument `renaming_dictionary` was removed: rename the columns instead.
- `undid_stage_three()` returns an `UnDiDResult` with the tables `agg`, `sub` and `att_rt`. New arguments: `hc`, `only`, `omit`, `notyet`,
  `implementation`, `treated_policies`, `combine_policies`, `policy_weighting` and `ri_kernel_cutoff`. The arguments `interpolation` and
  `save_diff_data` were removed, `use_pre_controls` is now `notyet`, and `weighting` is now `weights`.
- New: `plot(result)` with a Makie backend, `coef()`, `stderror()`, `coefnames()` and `undid_date_formats()`.
