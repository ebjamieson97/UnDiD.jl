import CairoMakie

layout(result; options...) = Undid.plot_layout(result; options...)
merit(folder = STAGGERED; options...) = quiet(() -> undid_stage_three(folder; nperm = 1, options...))

@testset "Conditional" begin
    shown = layout(merit())
    names_of(role) = unique(shown.lines.line[shown.lines.role .== role])
    @test length(names_of(:control)) == 6 && names_of(:treated) == ["71", "58", "64", "59", "85", "57"]
    @test shown.treatment == [[3, 5, 8, 9, 10]] && shown.dates == string.(1989:2000)
    # A silo keeps its colour when only some are shown
    subset = layout(merit(); treated_silos = 58)
    @test unique(subset.lines.color[subset.lines.line .== "58"]) == [2]
end

@testset "The gap of conditional2 is the ATT" begin
    for notyet in (false, true), weights in ("both", "none")
        result = merit(; covariates = true, implementation = "region", notyet = notyet, weights = weights)
        for own in groupby(result.att_rt, :silo_name)
            change = Undid.changes_since_treatment(result.trends, own.silo_name[1], notyet, weights == "both")
            g = parse(Int, own.g[1]) - 1988
            @test change.treated[g:end] - change.average[g:end] ≈ own.att atol = 1e-12
            @test change.treated[g - 1] == 0 && change.average[g - 1] == 0
        end
    end
    @test layout(merit(); plot_type = "conditional2").panels[1] == "71 (treated 1991)"
end

@testset "Event study" begin
    result = merit(; covariates = true)
    treated = unique(result.trends[result.trends.first_treated .> 0, [:silo_name]])
    estimates = Undid.event_study(result.trends, treated, true, "hc1", (-2, 6), 0.95, 3)
    @test estimates.time_since_treatment == -2:6
    rows = result.trends[isequal.(result.trends.time_since_treatment, 1), :]
    att, se, _ = Undid.mean_estimate(rows.y, rows.n, "hc1")
    row = estimates[estimates.time_since_treatment .== 1, :]
    @test [row.y; row.se; row.ci_upper .- row.y] ≈ [att, se, 2.5705818356 * se]
    @test .!isnan.(estimates.ci_lower) == (estimates.n_silos .>= 3)
    @test layout(result; plot_type = "event").interval_label == "95% confidence interval"
    @test layout(result; plot_type = "event", ci = 0).interval_label == ""
end

@testset "Errors" begin
    result = merit()
    for (options, message) in (((plot_type = "trends",), "'plot_type' must be one of"), ((treated_silos = "73",), "not treated silos"),
                               ((controls = "all",), "'controls' must be one of"), ((ci = 1,), "'ci' must be"),
                               ((plot_type = "event", event_window = 3), "two numbers"), ((plot_type = "event", event_window = (50, 60)), "No observations"))
        @test gives_error(() -> layout(result; options...), message)
    end
    @test gives_error(() -> layout(merit(COMMON); plot_type = "conditional2"), "only available for staggered")
end

@testset "Figures" begin
    for (folder, options) in ((STAGGERED, (;)), (COMMON, (;)), (STAGGERED, (plot_type = "event", event_window = (-5, 5))), (STAGGERED, (plot_type = "conditional2",)),
                              (STAGGERED, (plot_type = "conditional2", controls = "separate", treated_silos = [71, "58"], title = "Mine", size = (700, 400))))
        figure = CairoMakie.plot(merit(folder); options...)
        @test figure isa CairoMakie.Figure
        file = joinpath(mktempdir(), "plot.png")
        CairoMakie.save(file, figure)
        @test filesize(file) > 10_000
    end
end
