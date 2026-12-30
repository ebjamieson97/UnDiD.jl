###########################################################################################
# plots.jl: the numbers behind the plots of an UndidResult                                #
#                                                                                         #
# plot_layout() decides what a plot shows. Drawing it needs Makie, and is done in         #
# ext/UndidMakieExt.jl. The arguments are documented under UndidResult.                   #
###########################################################################################

# What a plot shows. `lines` has one row per point, with the panel, the name of the line it belongs to, what the line is (`role`:
# :treated, :control, :average or :estimate), the number of its colour, its label in the legend, and the ends of its confidence interval
# (NaN for none).
struct PlotLayout
    lines::DataFrame
    panels::Vector{String}                                              # the titles of the panels ("" for a single one)
    treatment::Vector{Vector{Int}}                                      # the first treated periods of every panel
    dates::Union{Vector{String}, Nothing}                               # the labels of the periods, or nothing for an event study
    xlabel::String
    ylabel::String
    title::String
    interval_label::String
end

new_lines() = DataFrame(panel = Int[], line = String[], role = Symbol[], color = Int[], label = String[], x = Int[], y = Float64[],
                        lower = Float64[], upper = Float64[])

function plot_layout(result::UndidResult; plot_type = "conditional", treated_silos = nothing, controls = "average", weights = nothing,
                     event_window = nothing, ci = 0.95, groupmin = 3, title = nothing)

    plot_type = check_option(plot_type, "plot_type", ("conditional", "conditional2", "event"))
    controls = check_option(controls, "controls", ("average", "separate"))
    0 <= ci < 1 || error("'ci' must be a number from 0 (no confidence intervals) to below 1.")
    specs = result.specs
    if isnothing(weights)
        weights = specs.weights in (plot_type == "conditional2" ? ("diff", "both") : ("diff", "att", "both"))
    end
    isnothing(result.trends) && error("The plots need the trends data CSV files.")
    trends = result.trends[.!isnan.(result.trends.y), :]

    # The treated silos, by treatment time
    treated = sort(unique(trends[trends.first_treated .> 0, [:first_treated, :silo_name, :treatment_time]], :silo_name), [:first_treated, :silo_name])
    treated.color = 1:nrow(treated)
    shown = treated
    if !isnothing(treated_silos)
        chosen = label.(as_vector(treated_silos))
        unknown = setdiff(chosen, treated.silo_name)
        isempty(unknown) || error("The following are not treated silos in the data: $(join(unknown, ", "))")
        shown = treated[in(chosen).(treated.silo_name), :]
    end

    outcome = "mean outcome" * (isempty(specs.covariates) ? "" : " (covariate-adjusted)")
    if plot_type == "conditional"
        return conditional_layout(trends, shown, outcome, title)
    elseif plot_type == "event"
        return event_layout(event_study(trends, shown, weights, specs.hc, event_window, ci, groupmin), outcome, ci, title)
    end
    if specs.adoption == "common"
        error("plot_type = \"conditional2\" is only available for staggered adoption. The ATT under common adoption is not a comparison with " *
              "the period before treatment.")
    end
    return changes_layout(trends, shown, specs.notyet, weights, controls, outcome, title)
end

function period_labels(trends)

    # The dates of the periods
    labels = fill("", maximum(trends.period))
    labels[trends.period] = trends.time_label
    return labels
end

function conditional_layout(trends, shown, outcome, title)

    # One line for each silo: the treated silos in colour, the control silos in grey. Every silo keeps its colour when only some of the
    # treated silos are shown.
    lines = new_lines()
    for row in eachrow(sort(trends[trends.first_treated .== 0, :], :period))
        push!(lines, (1, row.silo_name, :control, 0, "Control silos", row.period, row.y, NaN, NaN))
    end
    for silo in eachrow(shown), row in eachrow(sort(trends[trends.silo_name .== silo.silo_name, :], :period))
        push!(lines, (1, silo.silo_name, :treated, silo.color, "$(silo.silo_name) ($(silo.treatment_time))", row.period, row.y, NaN, NaN))
    end
    return PlotLayout(lines, [""], [unique(shown.first_treated)], period_labels(trends), "Period", uppercasefirst(outcome),
                      something(title, "Parallel trends: $outcome by period"), "")
end

function changes_since_treatment(trends, silo, notyet, weights)

    # The changes since the period before treatment: of a treated silo, of its control silos (period by silo, NaN where a silo is not a
    # control), and the average change of the controls. The control silos are those of undid_stage_three().
    silos, T = unique(trends.silo_name), maximum(trends.period)
    y, n = fill(NaN, T, length(silos)), fill(NaN, T, length(silos))
    own_g = zeros(Int, length(silos))
    for row in eachrow(trends)
        j = findfirst(==(row.silo_name), silos)
        y[row.period, j], n[row.period, j], own_g[j] = row.y, weights ? row.n : 1.0, row.first_treated
    end
    own = findfirst(==(silo), silos)
    g = own_g[own]
    change = y .- y[g - 1:g - 1, :]

    # Controls: never-treated silos and, with `notyet`, silos that are treated later than both this silo and the period
    is_control = [own_g[j] == 0 || (notyet && own_g[j] > max(t, g)) for t in 1:T, j in eachindex(silos)]
    controls = ifelse.(is_control, change, NaN)
    average = mean_of_defined(controls, n .+ n[g - 1:g - 1, :])
    return (treated = change[:, own], controls = controls, average = average, silos = silos)
end

function changes_layout(trends, shown, notyet, weights, controls, outcome, title)

    # One panel for each treated silo that is observed in the period before its treatment
    lines, panels, treatment = new_lines(), String[], Vector{Int}[]
    for silo in eachrow(shown)
        change = changes_since_treatment(trends, silo.silo_name, notyet, weights)
        all(isnan, change.treated) && continue
        push!(panels, "$(silo.silo_name) (treated $(silo.treatment_time))")
        push!(treatment, [silo.first_treated])
        function add_line(name, role, label, values)
            for t in findall(!isnan, values)
                push!(lines, (length(panels), name, role, 1, label, t, values[t], NaN, NaN))
            end
        end
        if controls == "average"
            add_line("average", :average, "Average of the control silos", change.average)
        else
            for (j, name) in enumerate(change.silos)
                add_line("control " * name, :control, "Control silos", change.controls[:, j])
            end
        end
        add_line("treated", :treated, "Treated silo", change.treated)
    end
    isempty(panels) && error("None of the treated silos is observed in the period before its treatment.")
    return PlotLayout(lines, panels, treatment, period_labels(trends), "Period", "Change in $outcome",
                      something(title, "Parallel trends: changes since the pre-treatment period"), "")
end

function event_study(trends, shown, weights, hc, event_window, ci, groupmin)

    # The mean of the treated silos in every period relative to treatment, with its confidence interval
    treated = trends[in(shown.silo_name).(trends.silo_name), :]
    if !isnothing(event_window)
        length(event_window) == 2 || error("'event_window' must have two numbers, such as (-5, 5).")
        treated = treated[first(event_window) .<= treated.time_since_treatment .<= last(event_window), :]
        nrow(treated) == 0 && error("No observations within the 'event_window'.")
    end
    if weights && all(isnan, trends.n)
        @warn "The trends data CSV files have no numbers of observations 'n'. Setting weights = false."
        weights = false
    end
    weights && (treated = treated[.!isnan.(treated.n), :])
    estimates = DataFrame(time_since_treatment = Int[], y = Float64[], se = Float64[], ci_lower = Float64[], ci_upper = Float64[], n_silos = Int[])
    for own in groupby(sort(treated, :time_since_treatment), :time_since_treatment)
        n = nrow(own)
        y, se, _ = mean_estimate(own.y, weights ? own.n : ones(n), hc)
        margin = ci > 0 && n >= max(groupmin, 2) ? quantile(TDist(n - 1), (1 + ci) / 2) * se : NaN
        push!(estimates, (own.time_since_treatment[1], y, se, y - margin, y + margin, n))
    end
    return estimates
end

function event_layout(estimates, outcome, ci, title)

    # The means by event time
    lines = new_lines()
    for row in eachrow(estimates)
        push!(lines, (1, "estimate", :estimate, 0, "Mean of the treated silos", row.time_since_treatment, row.y, row.ci_lower, row.ci_upper))
    end
    percent = 100 * ci
    interval = all(isnan, estimates.ci_lower) ? "" : "$(isapprox(percent, round(percent)) ? round(Int, percent) : round(percent; digits = 2))% confidence interval"
    return PlotLayout(lines, [""], [[0]], nothing, "Periods since treatment", uppercasefirst(outcome),
                      something(title, "Event study: $outcome of the treated silos"), interval)
end
