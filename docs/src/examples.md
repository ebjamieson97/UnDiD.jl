# Examples

This page shows how to use **UnDiD.jl** at each of its three stages, for both staggered and common adoption. The formulas are on the [Under the Hood](@ref) page.

The example data are individual-level survey data on college attendance (`coll`) in U.S. states from 1989 to 2000, some of which adopted a merit scholarship. Every state is a silo.

```@setup undid
using CairoMakie
```

```@example undid
using UnDiD, CSV, DataFrames

# The folder with the example data of the package
example_data = joinpath(pkgdir(UnDiD), "test", "merit")
nothing # hide
```

## 1. Stage One: Initialize

When calling `create_init_csv()` silo names must be specified along with their corresponding treatment times. Consequently, the `silo_names` vector must be the same length as the `treatment_times` vector.

All dates must be entered in the same date format. To see valid date formats within the **UnDiD.jl** package call `undid_date_formats()`.

Covariates may be specified when calling either `create_init_csv()` or `create_diff_df()` via the `covariates` argument.

The choice of weights is also set during the initialization stage. The options of weights are one of: `"none"`, `"diff"`, `"att"`, or `"both"` (the default). The `"diff"` option weights the control silos of each ATT(r,t) by their numbers of observations. The `"att"` option weights the ATT(r,t)'s by the numbers of treated observations when they are averaged. See [Weighting](@ref) for the formulas.

The `implementation` argument of `create_diff_df()` sets how the silos adjust for covariates under staggered adoption. With `"blended"` (the default), each silo estimates the effects of the covariates separately for every pair of periods. With `"region"`, each silo estimates one effect per covariate from all of its periods, as the **DiDInt.jl** package does with `ccc = "region"`. With `"both"`, the silos compute both, and the choice is made in stage three. Without covariates, the two are the same.

### 1.1 Common Treatment Time (Stage One)

```@example undid
# First, an initializing CSV is created detailing the silos
# and their treatment times. Control silos (here, 73 and 46)
# should be labelled with "control".
init = create_init_csv(["73", "46", "71", "58"], "1989", "2000",
                       ["control", "control", "1991", "1991"])
```

```@example undid
# After the initializing CSV file is created, `create_diff_df()`
# can be called. This creates the empty differences data frame which
# will then be filled out at each individual silo for its respective portion.
init_filepath = joinpath(tempdir(), "init.csv")
empty_diff_df = create_diff_df(init_filepath, "yyyy", "yearly"; weights = "both")
```

### 1.2 Staggered Adoption (Stage One)

```@example undid
# The initializing CSV for staggered adoption is created in the same way.
# When `create_diff_df()` is run, it will automatically detect whether or not
# the initial setup is for a common adoption or staggered adoption scenario.
init = create_init_csv(["73", "46", "54", "23", "86", "32",
                        "71", "58", "64", "59", "85", "57"],
                       "1989", "2000",
                       [fill("control", 6);
                        "1991"; "1993"; "1996"; "1997"; "1997"; "1998"])
```

```@example undid
# Creating the empty differences data frame and associated CSV file is
# the same for the case of staggered adoption as it is for common adoption.
empty_diff_df = create_diff_df(init_filepath, "yyyy", "yearly"; weights = "both",
                               covariates = ["asian", "black", "male"])
first(empty_diff_df, 4)
```

## 2. Stage Two: Silos

The second stage function, `undid_stage_two()`, creates two CSV files. The first is the filled portion of the differences data frame for the respective silo. The second captures the mean of the outcome variable (and, with covariates, the covariate-adjusted time effects) from the start time to the end time in intervals of `freq`. In the case of common adoption, or if only `implementation = "region"` was chosen, the second CSV file is all that is needed, so the first one is not created. See [What the Silos Share](@ref) for the contents of the files.

These are returned from `undid_stage_two()` as `diff_df` and `trends_data`, respectively.

In order to accommodate silos that might have very stringent data sharing policies, there is an option of `anonymize_weights` (defaults to `false`) during the second stage. If selected, it will round the counts in the `n` and `n_t` columns to the closest multiple of `anonymize_size` (which defaults to 5).

The `undid_stage_two()` function looks for covariates based on how they are spelled in the `empty_diff_df.csv` file. This means that silos may have to rename their covariate columns.

Covariates may be numeric or categorical. Text and categorical covariates are automatically converted into dummy variables, omitting one reference category: the first level of a categorical column, or otherwise the first category after sorting. Categorical covariates that are stored as numeric codes (e.g. an education variable coded `1`, `2`, `3`) can be declared with the `factor` argument, such as `factor = ["educ", "race"]`.

Rows with missing values in the time, outcome, or covariate columns are dropped with a warning that reports how many values were missing in each column. Values that are empty or contain only whitespace are treated as missing.

### 2.1 Common Treatment Time (Stage Two)

```@example undid
# The time column can have dates, numeric years (as here), or strings. With
# strings, their format is given with `silo_date_format`, such as "yyyy".
silo_data = CSV.read(joinpath(example_data, "silo71.csv"), DataFrame)
empty_diff_filepath = joinpath(example_data, "common", "empty_diff_df.csv")
stage2 = undid_stage_two(empty_diff_filepath, "71", silo_data, "year", "coll")
first(stage2.trends_data, 4)
```

### 2.2 Staggered Adoption (Stage Two)

```@example undid
# Here we can see that calling `undid_stage_two()` for staggered adoption
# is no different than calling `undid_stage_two()` for common adoption.
# It also returns the filled differences data frame.
empty_diff_filepath = joinpath(example_data, "staggered", "empty_diff_df.csv")
stage2 = undid_stage_two(empty_diff_filepath, "71", silo_data, "year", "coll")
first(stage2.diff_df, 4)
```

```@example undid
first(stage2.trends_data, 4)
```

## 3. Stage Three: Analysis

The third stage of **UnDiD.jl** produces the aggregate ATT estimate, its standard errors, and its p-values, as well as group level ATT estimates for staggered adoption.

In the case of staggered adoption, the first step is ATT(r,t), the effect on treated silo r in period t. It is the change in the silo's outcome since the period before treatment, minus the average change of its control silos. The group level ATTs are averages of these. They can be grouped by treatment time (`agg = "cohort"`), by silo (`agg = "region"`), by treatment time and period (`agg = "simple"`), by time since treatment (`agg = "time"`), or by period (`agg = "calendar"`). `agg = "rgt"` shows each ATT(r,t). The aggregate ATT is the average of the group level ATTs.

If the silos adopted different policies, `agg = "policy"` computes one ATT per policy. The policies are given with `treated_policies`, for example `Dict("71" => "A", "58" => "B")`. See [`undid_stage_three`](@ref) for all options.

In the case of common adoption only the aggregate ATT is computed. It is the coefficient on the treatment indicator in a regression of the time effects of every silo (from the trends data) on silo and time fixed effects, weighted by the number of observations of each silo and period.

`undid_stage_three()` returns an [`UnDiDResult`](@ref), which prints a summary when displayed. Its tables are `agg` (the aggregate ATT), `sub` (the group level ATTs) and `att_rt` (the ATT(r,t)'s). `diff` and `trends` hold the contents of the CSV files. `coef()`, `stderror()` and `coefnames()` return the estimates as vectors, and `plot()` draws the plots. It needs a [Makie](https://docs.makie.org) backend, such as CairoMakie.

### 3.1 Common Treatment Time (Stage Three)

```@example undid
# `undid_stage_three()`, given a `dir_path`, will search that folder
# for all CSV files that begin with "filled_diff_df_" (not needed
# for common adoption) or "trends_data_" and stitch them together in order
# to compute the ATTs, standard errors and p-values.
results = undid_stage_three(joinpath(example_data, "common"); covariates = false,
                            nperm = 399, seed = 1234)
```

```@example undid
using CairoMakie
figure = plot(results)
save("examples_common.png", figure; px_per_unit = 1.5) # hide
nothing # hide
```

![Parallel trends under common adoption](examples_common.png)

### 3.2 Staggered Adoption (Stage Three)

```@example undid
# When calling `undid_stage_three()` for staggered adoption it is
# important to specify the aggregation method, `agg`.
results = undid_stage_three(joinpath(example_data, "staggered"); agg = "region",
                            covariates = true, nperm = 399, seed = 1234)
```

```@example undid
first(results.att_rt, 4)
```

```@example undid
figure = plot(results; title = "My Parallel Trends Plot")
save("examples_conditional.png", figure; px_per_unit = 1.5) # hide
nothing # hide
```

![Parallel trends under staggered adoption](examples_conditional.png)

```@example undid
figure = plot(results; plot_type = "event", ci = 0.9, event_window = (-2, 5),
              title = "My Event Study Plot")
save("examples_event.png", figure; px_per_unit = 1.5) # hide
nothing # hide
```

![Event study plot](examples_event.png)

```@example undid
figure = plot(results; plot_type = "conditional2", treated_silos = "71")
save("examples_conditional2.png", figure; px_per_unit = 1.5) # hide
nothing # hide
```

![Changes of silo 71 and its control silos since the period before treatment](examples_conditional2.png)

### 3.3 Same Results as DiDInt.jl

If the data can be pooled, `didint()` from [DiDInt.jl](https://github.com/ebjamieson97/DiDInt.jl) can be used instead. With `implementation = "region"`, **UnDiD.jl** gives the same results as `didint()` with `ccc = "region"`, although no silo shares its data. This example repeats [the first example of DiDInt.jl](https://ebjamieson97.github.io/DiDInt.jl/stable/examples/#Running-didint%28%29), which uses all 51 silos.

Here, the silos compute both implementations (`implementation = "both"` in stage one), and `implementation` in stage three sets which one is used. Run it in a new folder, because stage three reads all files of the silos in the folder.

```julia
using UnDiD, CSV, DataFrames, Downloads

url = "https://raw.githubusercontent.com/ebjamieson97/DiDInt.jl/main/test/data/merit.csv"
merit = CSV.read(Downloads.download(url), DataFrame)
treated = Dict(71 => 1991, 58 => 1993, 64 => 1996, 59 => 1997, 85 => 1997, 57 => 1998, 72 => 1998, 61 => 1999, 34 => 2000, 88 => 2000)
silos = unique(merit.state)

# Stage one
create_init_csv(silos, 1989, 2000, [get(treated, silo, "control") for silo in silos]; filepath = ".")
create_diff_df("init.csv", "yyyy", "year"; covariates = ["male", "asian", "black"], implementation = "both", filepath = ".")

# Stage two, which every silo would run on its own data
for silo in silos
    undid_stage_two("empty_diff_df.csv", silo, merit[merit.state .== silo, :], "year", "coll"; filepath = ".")
end

# Stage three
result = undid_stage_three("."; covariates = true, implementation = "region", nperm = 399, seed = 1234)
```

```text
UNDID results
  Adoption:        staggered
  Aggregation:     cohort
  Weights:         both
  Covariates:      male, asian, black
  Implementation:  region
  Controls:        never-treated silos
  Periods:         1 year, from 1989 to 2000
  Standard errors: HC1
  Permutations:    399 (seed 1234)

                    ATT        SE   p-value  Jackknife SE  Jackknife p-value  RI p-value
----------------------------------------------------------------------------------------
Aggregate ATT    0.0462    0.0077    0.0010        0.0124             0.0005      0.1225

Treatment Time       ATT        SE   p-value  Jackknife SE  Jackknife p-value  RI p-value    Weight
---------------------------------------------------------------------------------------------------
1991              0.0553    0.0222    0.0343                                       0.4400    0.2018
1993              0.0504    0.0162    0.0169                                       0.5300    0.1915
1996              0.0424    0.0256    0.1725                                       0.5750    0.0757
1997              0.0607    0.0236    0.0370        0.0329             0.0708      0.2675    0.3211
1998              0.0398    0.0407    0.3725        0.0813             0.6266      0.5400    0.1086
1999              0.0017    0.0035    0.7073                                       0.9875    0.0355
2000             -0.0253    0.0333    0.5862        0.0971             0.7953      0.7525    0.0658
```

The estimates and standard errors are those in the DiDInt.jl example, also for each treatment time. The RI p-values differ a little, because the two packages draw different permutations.

| | ATT | Standard error | Jackknife standard error |
|---|---|---|---|
| `didint()` with `ccc = "region"` | 0.0462414 | 0.0076988 | 0.0123516 |
| `undid_stage_three()` with `implementation = "region"` | 0.0462414 | 0.0076988 | 0.0123516 |

`implementation = "blended"` uses the same files and gives an aggregate ATT of 0.0429.

## References

- Karim, S., Webb, M. D., Austin, N., & Strumpf, E. (2026). [Difference-in-Differences with Unpoolable
  Data](https://arxiv.org/abs/2403.15910).
- Karim, S., & Webb, M. D. (2026). [Good Controls Gone Bad: Difference-in-Differences with
  Covariates](https://arxiv.org/abs/2412.14447).
- MacKinnon, J. G., & Webb, M. D. (2020). [Randomization inference for difference-in-differences with few treated
  clusters](https://doi.org/10.1016/j.jeconom.2020.04.024). *Journal of Econometrics*.
