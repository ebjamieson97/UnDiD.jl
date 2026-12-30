# Simulated data with 40 observations of each silo in each year
const PANEL = let rng = Xoshiro(1), data = DataFrame([(silo = silo, year = year) for silo in ["a", "b", "c"] for year in 2000:2007 for _ in 1:40])
    data.x1 = randn(rng, nrow(data))
    data.group = rand(rng, 1:3, nrow(data))
    data.y = 0.5 .* data.x1 .+ 0.2 .* data.group .+ 0.1 .* (data.year .- 2000) .+ randn(rng, nrow(data))
    data
end

function new_folder()
    folder = mktempdir()
    quiet(() -> create_init_csv(["a", "b", "c"], "2000", "2007", ["2003", "2005", "control"]; filepath = folder))
    quiet(() -> create_diff_df(joinpath(folder, "init.csv"), "yyyy", "year"; covariates = ["x1", "group"], implementation = "both", filepath = folder))
    return folder
end

function stage_two(folder, data = PANEL; silo = "a", time = "year", outcome = "y", file = "empty_diff_df.csv", options...)
    return undid_stage_two(joinpath(folder, file), silo, data[data.silo .== silo, :], time, outcome; filepath = folder, options...)
end

with_column(name, values) = (data = copy(PANEL); data[!, name] = values; data)

@testset "Kinds of dates and categories give the same files" begin
    folder, before = new_folder(), copy(PANEL)
    expected = quiet(() -> stage_two(folder; factor = "group"))
    for values in (string.(PANEL.year), Date.(PANEL.year), DateTime.(PANEL.year), Float64.(PANEL.year), Vector{Any}(PANEL.year),
                   categorical(string.(PANEL.year)), Vector{Union{Missing, Int}}(PANEL.year))
        result = quiet(() -> stage_two(folder, with_column("when", values); time = :when, factor = "group", silo_date_format = "yyyy"))
        @test isequal(result.diff_df, expected.diff_df) && isequal(result.trends_data, expected.trends_data)
    end
    for values in ("g" .* string.(PANEL.group), categorical(PANEL.group), categorical("g" .* string.(PANEL.group)))
        @test isequal(quiet(() -> stage_two(folder, with_column("group", values))).diff_df, expected.diff_df)
    end
    # The first level of a categorical column is the one that is left out, which does not change the estimates
    reversed = categorical(PANEL.group; levels = [3, 2, 1])
    @test quiet(() -> stage_two(folder, with_column("group", reversed))).diff_df.diff_estimate_covariates ≈ expected.diff_df.diff_estimate_covariates
    @test PANEL == before
end

@testset "Estimates are those of the regressions" begin
    folder = new_folder()
    result = quiet(() -> stage_two(folder))
    own = PANEL[PANEL.silo .== "a", :]
    @test result.trends_data.mean_outcome ≈ [mean(own.y[own.year .== year]) for year in 2000:2007]
    @test result.trends_data.n == fill(40, 8)

    # `region`: the period effects of one regression with all periods
    design = [own.year .== (2000:2007)' own.x1 own.group]
    @test result.trends_data.lambda_covariates ≈ (design \ own.y)[1:8]

    # `blended`: a regression with only the two periods of the difference, and its HC1 variance
    row = result.diff_df[findfirst(==("2004;2002"), result.diff_df.diff_times), :]
    two = own[in((2002, 2004)).(own.year), :]
    for (x, estimate, variance) in ((zeros(80, 0), row.diff_estimate, row.diff_var), ([two.x1 two.group], row.diff_estimate_covariates, row.diff_var_covariates))
        design = [ones(80) two.year .== 2004 x]
        coefficients = design \ two.y
        bread = inv(design' * design)
        meat = design' * Diagonal((two.y - design * coefficients) .^ 2) * design
        @test coefficients[2] ≈ estimate
        @test (bread * meat * bread)[2, 2] * 80 / (80 - size(design, 2)) ≈ variance
    end
end

@testset "Options" begin
    folder = new_folder()
    result = quiet(() -> stage_two(folder; anonymize_weights = true, anonymize_size = 25))
    @test all(==(50), result.trends_data.n) && all(==(25), result.trends_data.anonymize_size)
    result = quiet(() -> stage_two(folder; consider_covariates = false))
    @test all(ismissing, result.trends_data.lambda_covariates) && !any(ismissing, result.trends_data.mean_outcome)

    # Only the trends data for `region`
    folder = new_folder()
    quiet(() -> create_diff_df(joinpath(folder, "init.csv"), "yyyy", "year"; implementation = "region", filepath = folder, filename = "region.csv"))
    @test occursin("This is the only file needed from this silo", printed(() -> stage_two(folder; file = "region.csv")))
    @test isnothing(quiet(() -> stage_two(folder; file = "region.csv")).diff_df)
    @test !isfile(joinpath(folder, "filled_diff_df_a.csv")) && isfile(joinpath(folder, "trends_data_a.csv"))
end

@testset "Warnings" begin
    folder = new_folder()
    with_first(value) = with_column("x1", [i <= 5 ? value : x for (i, x) in enumerate(PANEL.x1)])
    @test gives_warning(() -> stage_two(folder, with_first(missing)), "Dropped 5 row(s) with missing values")
    @test gives_warning(() -> stage_two(folder, with_first(NaN)), "Dropped 5 row(s) with missing values")
    @test gives_warning(() -> stage_two(folder, with_first(Inf)), "Infinite values")
    @test gives_warning(() -> stage_two(folder, with_column("group", [i <= 5 ? " " : "g$g" for (i, g) in enumerate(PANEL.group)])), "group: 5 (5 empty)")
    @test gives_warning(() -> stage_two(folder, PANEL[PANEL.year .!= 2002, :]), "No obs found for: 2002")
    @test gives_warning(() -> stage_two(folder; factor = "z"), "are not covariates")
    @test gives_warning(() -> stage_two(folder, with_column("group", fill("g", nrow(PANEL)))), "only one category")
    quiet(() -> create_diff_df(joinpath(folder, "init.csv"), "yyyy", "year"; covariates = ["x1", "x2"], filepath = folder))
    @test gives_warning(() -> stage_two(folder, with_column("x2", 2 .* PANEL.x1)), "Collinear covariates were dropped")
end

@testset "Text columns as CSV.jl reads them" begin
    folder = new_folder()
    file = joinpath(folder, "silo.csv")
    CSV.write(file, with_column("date", string.("1/1/", PANEL.year)))
    data = CSV.read(file, DataFrame)
    options = (time = "date", silo_date_format = "mm/dd/yyyy")
    @test isequal(quiet(() -> stage_two(folder, data; options...)), quiet(() -> stage_two(folder)))
end

@testset "Errors" begin
    folder = new_folder()
    text = with_column("text", string.(PANEL.year))
    for (data, options, message) in ((text, (time = "text",), "'silo_date_format' must be specified"),
                                     (text, (time = "text", silo_date_format = "yyyy-mm-dd"), "does not match the date format"),
                                     (PANEL, (anonymize_weights = true, anonymize_size = 0), "'anonymize_size' must be"),
                                     (PANEL, (silo = "z",), "is not in the empty_diff_df.csv"), (PANEL, (outcome = "none",), "there is no column"),
                                     (text, (outcome = "text",), "must be numeric"), (PANEL[!, Not(:x1)], (;), "Could not find the covariates"))
        @test gives_error(() -> stage_two(folder, data; options...), message)
    end
    quiet(() -> create_init_csv(["a", "b"], "2000", "2007", ["2003", "control"]; filepath = folder))
    quiet(() -> create_diff_df(joinpath(folder, "init.csv"), "yyyy", "year"; filepath = folder))
    @test gives_error(() -> stage_two(folder, PANEL[PANEL.year .> 2004, :]), "at least one observation before")
end
