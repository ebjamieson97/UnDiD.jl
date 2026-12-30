# Functions

```@docs
UnDiD
```

## Stage One: Initialize

The coordinator creates the CSV file that is sent to every silo.

```@docs
create_init_csv
create_diff_df
undid_date_formats
```

## Stage Two: Silos

Every silo runs this function on its own data and sends the CSV files back.

```@docs
undid_stage_two
```

## Stage Three: Analysis

The coordinator computes the results from the CSV files of all silos.

```@docs
undid_stage_three
```

## Results and Plots

`undid_stage_three()` returns its results as an `UnDiDResult`, which prints a summary when displayed, stores the estimates as tables, and is
drawn with `plot` once a [Makie](https://docs.makie.org) backend such as CairoMakie is loaded.

```@docs
UnDiDResult
```

The estimates, their standard errors and their labels can also be extracted as vectors:

```@docs
coef(::UnDiDResult)
stderror(::UnDiDResult)
coefnames(::UnDiDResult)
```
