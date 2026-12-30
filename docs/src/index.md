# Undid.jl

The **Undid.jl** package provides the framework for implementing difference-in-differences with unpoolable data (UNDID) developed in [Karim, Webb, Austin, and Strumpf (2026)](https://arxiv.org/abs/2403.15910). UNDID is designed to estimate the average treatment effect on the treated (ATT) in settings where data from different silos cannot be pooled together (potentially for reasons of confidentiality). The package supports both common and staggered adoption scenarios, as well as the optional inclusion of covariates. Additionally, **Undid.jl** incorporates a randomization inference (RI) procedure, based on [MacKinnon and Webb (2020)](https://doi.org/10.1016/j.jeconom.2020.04.024), for calculating p-values for the UNDID ATT.

See the image below for an overview of the **Undid.jl** framework:

![Schematic of the UNDID framework](assets/undid_schematic.png)

The syntax of the functions is on the [Functions](functions.md) page, the methods are on the [Details](details.md) page, and longer examples are on the [Examples](examples.md) page. Changes between versions are listed in the [changelog](changelog.md).

**Undid.jl** gives the same results as the R package [undidR](https://ebjamieson97.github.io/undidR/) and the Stata package [undid](https://github.com/ebjamieson97/undid). The CSV files are the same as well, so one silo can use Julia and another one R or Stata.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/ebjamieson97/Undid.jl")
```

## Basic Examples

The following code shows some basic examples of using **Undid.jl** at each of its three stages. The package comes with example data on college attendance in U.S. states, where every state is a silo.

### Stage One: `create_init_csv()` & `create_diff_df()`

```@example home
using Undid, CSV, DataFrames

init = create_init_csv(["73", "46", "54", "23", "86", "32",
                        "71", "58", "64", "59", "85", "57"],
                       "1989", "2000",
                       [fill("control", 6);
                        "1991"; "1993"; "1996"; "1997"; "1997"; "1998"])
```

```@example home
empty_diff_df = create_diff_df(joinpath(tempdir(), "init.csv"), "yyyy", "yearly";
                               covariates = ["asian", "black", "male"])
first(empty_diff_df, 4)
```

### Stage Two: `undid_stage_two()`

```@example home
example_data = joinpath(pkgdir(Undid), "test", "merit")
silo_data = CSV.read(joinpath(example_data, "silo71.csv"), DataFrame)
stage2 = undid_stage_two(joinpath(example_data, "staggered", "empty_diff_df.csv"),
                         "71", silo_data, "year", "coll")
first(stage2.diff_df, 4)
```

```@example home
first(stage2.trends_data, 4)
```

### Stage Three: `undid_stage_three()`

```@example home
results = undid_stage_three(joinpath(example_data, "staggered");
                            agg = "cohort", covariates = true, nperm = 399,
                            hc = "hc0", verbose = nothing, seed = 1234)
```

`plot()` needs a [Makie](https://docs.makie.org) backend, such as CairoMakie:

```@setup home
using CairoMakie
```

```@example home
using CairoMakie
figure = plot(results)
save("home_conditional.png", figure; px_per_unit = 1.5) # hide
nothing # hide
```

![Parallel trends plot](home_conditional.png)

```@example home
figure = plot(results; plot_type = "event", ci = 0.9, event_window = (-2, 5),
              title = "My Event Study Plot")
save("home_event.png", figure; px_per_unit = 1.5) # hide
nothing # hide
```

![Event study plot](home_event.png)
