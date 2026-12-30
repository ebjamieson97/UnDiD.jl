# Undid.jl

Difference-in-differences with unpoolable data (UN-DID).

**Undid.jl** estimates the average effect of treatment on the treated (ATT) when the data of the silos (for example, provinces or
hospitals) cannot be combined. Every silo computes summary statistics on its own data and only shares those, in CSV files. The
package supports common and staggered adoption and covariates, and reports heteroskedasticity-robust and jackknife standard errors
and randomization inference p-values. See [Karim, Webb, Austin & Strumpf (2026)](https://arxiv.org/abs/2403.15910).

It gives the same results as the R package [undidR](https://github.com/ebjamieson97/undidR) (version 4.0.0 or later) and the Stata
package [undid](https://github.com/ebjamieson97/undid) (version 3.0.0 or later). The CSV files are the same as well, so one silo can
use Julia and another one R or Stata.

Changes between versions are listed in the [changelog](CHANGELOG.md).

## Installation

```
using Pkg
Pkg.add(url = "https://github.com/ebjamieson97/Undid.jl")
```

## The three stages

| Stage | Who | Function | Creates |
|---|---|---|---|
| One | the coordinator | `create_init_csv()` | `init.csv` |
| One | the coordinator | `create_diff_df()` | `empty_diff_df.csv`, which is sent to every silo |
| Two | every silo | `undid_stage_two()` | `filled_diff_df_{silo}.csv` and `trends_data_{silo}.csv`, which are sent back |
| Three | the coordinator | `undid_stage_three()` | the results |

Files are saved in a temporary folder unless `filepath` gives another one. The example uses the current folder, `filepath = "."`.

The example uses individual-level data on college attendance in U.S. states, some of which adopted a merit scholarship. Every state
is a silo.

### Stage one: create the file for the silos

```julia
using Undid, CSV, DataFrames, Downloads

treated = Dict(71 => 1991, 58 => 1993, 64 => 1996, 59 => 1997, 85 => 1997, 57 => 1998, 72 => 1998, 61 => 1999, 34 => 2000, 88 => 2000)
controls = [11, 12, 13, 14, 15, 16, 21, 22, 23, 31, 32, 33, 35]
silos = [sort(collect(keys(treated))); controls]

create_init_csv(silos, 1989, 2000, [get(treated, silo, "control") for silo in silos]; filepath = ".")
create_diff_df("init.csv", "yyyy", "year"; covariates = ["asian", "black", "male"], filepath = ".")
```

All dates in the `init.csv` must have the same format. `undid_date_formats()` lists the formats that can be used.

`create_diff_df()` has the argument `implementation`, which sets how covariates enter under staggered adoption:

- `"blended"` (the default): every silo estimates the effects of the covariates separately for each pair of periods.
- `"region"`: every silo estimates one effect per covariate from all of its periods. The results are the same as those of
  `ccc = "region"` in [DiDInt.jl](https://github.com/ebjamieson97/DiDInt.jl). Every silo then only creates its trends data file.
- `"both"`: every silo computes both, and the choice is made in stage three.

### Stage two: every silo runs this on its own data

A real silo runs `undid_stage_two()` once. Here, a loop does it for all of them.

```julia
url = "https://raw.githubusercontent.com/ebjamieson97/DiDInt.jl/main/test/data/merit.csv"
merit = CSV.read(Downloads.download(url), DataFrame)
for silo in silos
    silo_data = merit[merit.state .== silo, :]
    undid_stage_two("empty_diff_df.csv", silo, silo_data, "year", "coll"; filepath = ".")
end
```

The time column can have dates, years as numbers, or strings (then also give `silo_date_format`). Covariates that are not numbers are
turned into dummy variables. For numbers that stand for categories, use `factor`, such as `factor = ["educ"]`. With
`anonymize_weights = true`, the numbers of observations are rounded to multiples of `anonymize_size`.

Under common adoption, every silo only creates its trends data file. This is all that stage three needs.

### Stage three: compute the results

```julia
result = undid_stage_three("."; covariates = true, seed = 1234)
```

```text
OUTPUT1
```

ATT(r,t) is the effect of treatment on silo r in period t: the silo's change since the period before treatment, minus the average
change of its control silos. The other ATTs are averages of these. Under common adoption, there is only an aggregate ATT, which comes
from one regression of the mean outcomes on silo and time fixed effects.

`agg` sets how the ATT(r,t)'s are averaged:

| `agg` | One ATT for each |
|---|---|
| `"cohort"` (the default) | treatment time |
| `"region"` | treated silo |
| `"simple"` | treatment time and period |
| `"rgt"` | treated silo and period |
| `"time"` | number of periods since treatment |
| `"calendar"` | period |
| `"policy"` | policy |
| `"policy_cohort"`, `"policy_gt"`, `"policy_time"`, `"policy_calendar"` | policy, and within it as for `"cohort"`, `"simple"`, `"time"` and `"calendar"` |

The policy options are for treated silos that adopted different policies:

```julia
policies = Dict(71 => "A", 58 => "A", 64 => "A", 59 => "A", 85 => "B", 57 => "B", 72 => "B", 61 => "B", 34 => "B", 88 => "B")
by_policy = undid_stage_three("."; agg = "policy", treated_policies = policies, combine_policies = true, covariates = true, seed = 1234)
```

See `?undid_stage_three` for all arguments, such as `notyet = true`, which also uses silos that are treated later as controls.

The results are DataFrames:

```julia
result.agg        # the aggregate ATT, or the ATT of each policy
result.sub        # the ATT of each treatment time (or silo, period, ...)
result.att_rt     # the ATT of each treated silo and period
result.specs      # the settings
coef(result)      # the ATTs as a vector; level = :sub for the subaggregate ones
stderror(result; type = :jackknife)
```

### Same results as DiDInt.jl

If the data can be pooled, `didint()` from [DiDInt.jl](https://github.com/ebjamieson97/DiDInt.jl) can be used instead. With
`implementation = "region"`, Undid.jl gives the same results as `didint()` with `ccc = "region"`, although no silo shares its data. This
example repeats [the first example of DiDInt.jl](https://ebjamieson97.github.io/DiDInt.jl/stable/examples/#Running-didint()), which uses
all 51 silos.

Here, the silos compute both implementations (`implementation = "both"` in stage one), and `implementation` in stage three sets which
one is used. Run it in a new folder, because stage three reads all files of the silos in the folder.

```julia
silos = unique(merit.state)

create_init_csv(silos, 1989, 2000, [get(treated, silo, "control") for silo in silos]; filepath = ".")
create_diff_df("init.csv", "yyyy", "year"; covariates = ["male", "asian", "black"], implementation = "both", filepath = ".")
for silo in silos
    undid_stage_two("empty_diff_df.csv", silo, merit[merit.state .== silo, :], "year", "coll"; filepath = ".")
end

result = undid_stage_three("."; covariates = true, implementation = "region", nperm = 399, seed = 1234)
```

```text
OUTPUT2
```

The estimates and standard errors are those in the DiDInt.jl example, also for each treatment time. The RI p-values differ a little,
because the two packages draw different permutations.

| | ATT | Standard error | Jackknife standard error |
|---|---|---|---|
| `didint()` with `ccc = "region"` | 0.0462414 | 0.0076988 | 0.0123516 |
| `undid_stage_three()` with `implementation = "region"` | 0.0462414 | 0.0076988 | 0.0123516 |

`implementation = "blended"` uses the same files and gives an aggregate ATT of 0.0429.

## Plots

`plot(result)` draws three kinds of plots with [Makie](https://docs.makie.org). It needs a Makie backend, such as CairoMakie. With
covariates, the plots show covariate-adjusted outcomes. `?UndidResult` lists the arguments.

**Parallel trends**: the mean outcome of every silo.

```julia
using CairoMakie
plot(result)
```

![Parallel trends plot](figures/conditional.png)

**Changes since the pre-treatment period**: every treated silo next to its control silos (only for staggered adoption). If the trends
were parallel, the lines should be close to each other before treatment.

```julia
plot(result; plot_type = "conditional2", treated_silos = [71, 58, 64])
```

![Changes since the pre-treatment period](figures/conditional2.png)

**Event study**: the mean outcome of the treated silos by period relative to treatment. Confidence intervals are only drawn for
estimates from at least three silos.

```julia
plot(result; plot_type = "event", event_window = (-5, 5))
```

![Event study plot](figures/event.png)

## References

- Karim, S., Webb, M. D., Austin, N., & Strumpf, E. (2026). [Difference-in-Differences with Unpoolable
  Data](https://arxiv.org/abs/2403.15910).
- Karim, S., & Webb, M. D. (2026). [Good Controls Gone Bad: Difference-in-Differences with
  Covariates](https://arxiv.org/abs/2412.14447).
- MacKinnon, J. G., & Webb, M. D. (2020). [Randomization inference for difference-in-differences with few treated
  clusters](https://doi.org/10.1016/j.jeconom.2020.04.024). *Journal of Econometrics*.
