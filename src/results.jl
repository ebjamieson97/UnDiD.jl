###########################################################################################
# results.jl: the object that undid_stage_three() returns                                 #
#                                                                                         #
#   Section 1: UndidResult                                                                #
#   Section 2: Building it                                                                #
#   Section 3: Display                                                                    #
#   Section 4: Accessors (coef, stderror, coefnames)                                      #
###########################################################################################


###########################################################################################
# Section 1: UndidResult                                                                  #
###########################################################################################

"""
    UndidResult

The results of [`undid_stage_three`](@ref). Displaying it prints a summary. Its fields are:

- `agg::DataFrame`: the aggregate ATT or, for the policy options of `agg`, the ATT of each policy (after the pooled ATT if
  `combine_policies = true`).
- `sub::DataFrame`: the subaggregate ATTs, one row for each `group`. `weight` is the weight of each of them in the aggregate ATT (or in the
  ATT of its policy). It is `missing` if all have the same weight. The table is empty if there are no subaggregate ATTs.
- `att_rt::DataFrame`: the ATT(r,t) of each treated silo (`silo_name`) and period (`t`), with the silo's treatment time `g` and the number
  of control silos behind it. It is empty under common adoption.
- `specs::NamedTuple`: the settings, such as `specs.adoption` (`"staggered"` or `"common"`) and `specs.nperm`.
- `diff`, `trends`: the contents of the CSV files that were used (`nothing` if they were not).

In `agg` and `sub`, the estimate is in `att`, its standard error and p-value in `se` and `pval`, the jackknife standard error and p-value in
`jknife_se` and `jknife_pval`, and the randomization inference p-value in `ri_pval`. Entries that could not be computed are `missing`.

# Methods
- `coef(result; level = :agg)`, `stderror(result; level = :agg, type = :hc)` and `coefnames(result; level = :agg)` return the estimates, their
  standard errors (`type = :hc` or `:jackknife`) and their labels as vectors, for the aggregate ATT (`level = :agg`) or the subaggregate ATTs
  (`level = :sub`).
- `plot(result; plot_type = "conditional")` draws a plot (see below).

# Plots
`plot(result; ...)` returns a Makie `Figure`. It needs a Makie backend, such as CairoMakie (`using CairoMakie`). The plots show the silos' mean
outcomes, which come from the trends data CSV files. Its arguments are:

- `plot_type`:
    - `"conditional"` (the default): parallel trends, the mean outcome of every silo in every period.
    - `"conditional2"`: parallel trends as changes since the period before treatment, one panel for each treated silo, next to its control
      silos. Only for staggered adoption.
    - `"event"`: event study, the mean outcome of the treated silos by period relative to treatment.
- `treated_silos`: the treated silos to show. Defaults to all of them.
- `controls`: for `"conditional2"`, show the `"average"` of the control silos (the default) or a line for each of them (`"separate"`).
- `weights`: whether averages across silos are weighted by their numbers of observations. Defaults to what `undid_stage_three()` used.
- `event_window`: for `"event"`, the first and the last period relative to treatment, such as `(-5, 5)`.
- `ci`: for `"event"`, the level of the confidence intervals (default 0.95). 0 for none.
- `groupmin`: for `"event"`, confidence intervals are only drawn for estimates from at least this number of treated silos (default 3).
- `size`: the width and height of the figure in pixels.
- `title`: a title that replaces the default one.

With covariates, the plots show the covariate-adjusted mean outcomes (`lambda_covariates` in the trends data), which are the estimates behind
`implementation = "region"`. In the plot `"conditional2"`, both lines are zero in the period before treatment. With
`implementation = "region"`, or without covariates, the gap between them is ATT(r,t) in every treated period. Before treatment, the gap should
be close to zero if the trends were parallel.
"""
struct UndidResult
    agg::DataFrame
    sub::DataFrame
    att_rt::DataFrame
    specs::NamedTuple
    diff::Union{DataFrame, Nothing}
    trends::Union{DataFrame, Nothing}
end


###########################################################################################
# Section 2: Building it                                                                  #
###########################################################################################

const ESTIMATE_COLUMNS = ["att", "se", "pval", "jknife_se", "jknife_pval", "ri_pval"]

function build_result(results, specs, prepared, diff_df, trends)

    # Arrange the matrices that the estimation returns as tables
    by_policy = is_policy_agg(specs.agg)
    estimates(matrix) = DataFrame([with_missing(column) for column in eachcol(matrix)], ESTIMATE_COLUMNS)
    if by_policy
        agg = insertcols!(estimates(results.agg), 1, :policy => results.policies)
        if !isnothing(results.pooled)
            pooled = insertcols!(estimates(permutedims(results.pooled)), 1, :policy => "Pooled")
            agg = vcat(pooled, agg)
            agg.policy_weight = [missing; results.omega]
        end
    else
        agg = estimates(results.agg)
    end

    sub, att_rt = DataFrame(), DataFrame()
    if specs.adoption == "staggered"
        dates = format_dates(prepared.dates, specs.date_format)
        if specs.agg != "policy"
            sub = estimates(results.sub)
            insertcols!(sub, 1, :group => [group_label(key, specs.agg, dates) for key in results.groups])
            by_policy && insertcols!(sub, 1, :policy => String[first(key) for key in results.groups])
            sub.weight = with_missing(results.sub_weight)
        end
        att_rt = rename(results.att_rt, :silo => :silo_name)
        att_rt.g, att_rt.t = dates[att_rt.g], dates[att_rt.t]
        for name in ("se", "pval", "n_t")
            att_rt[!, name] = with_missing(att_rt[!, name])
        end
        by_policy || select!(att_rt, Not(:policy))
    end
    return UndidResult(agg, sub, att_rt, specs, diff_df, trends)
end

function group_label(key, agg, dates)

    # The name of a subaggregate ATT. The first element of its key is its policy.
    texts = [kind in (:g, :t) ? dates[value] : string(value) for (kind, value) in zip(AGGREGATIONS[agg][1], Base.tail(key))]
    text = agg == "rgt" ? "$(texts[1]): $(texts[2]);$(texts[3])" : join(texts, ";")
    return is_policy_agg(agg) ? "$(first(key)): $text" : text
end


###########################################################################################
# Section 3: Display                                                                      #
###########################################################################################

const HEADERS = Dict("att" => "ATT", "se" => "SE", "pval" => "p-value", "jknife_se" => "Jackknife SE", "jknife_pval" => "Jackknife p-value",
                     "ri_pval" => "RI p-value", "weight" => "Weight", "policy_weight" => "Weight")

# Number of subaggregate ATTs printed in the summary; the rest are in `sub`
const MAX_ROWS_SHOWN = 30

Base.show(io::IO, result::UndidResult) = print(io, "UndidResult(", result.specs.adoption, " adoption, agg = \"", result.specs.agg, "\")")

function Base.show(io::IO, ::MIME"text/plain", result::UndidResult)

    # The settings, the aggregate results and the subaggregate results
    specs = result.specs
    println(io, "UNDID results")
    println(io, "  Adoption:        ", specs.adoption)
    println(io, "  Aggregation:     ", specs.agg)
    println(io, "  Weights:         ", specs.weights)
    println(io, "  Covariates:      ", isempty(specs.covariates) ? "none" : join(specs.covariates, ", "))
    if specs.adoption == "staggered"
        isempty(specs.covariates) || println(io, "  Implementation:  ", specs.implementation)
        println(io, "  Controls:        never-treated", specs.notyet ? " and not-yet-treated" : "", " silos")
    end
    println(io, "  Periods:         ", specs.period, ", from ", specs.start_date, " to ", specs.end_date)
    println(io, "  Standard errors: ", uppercase(specs.hc))
    println(io, "  Permutations:    ", ismissing(specs.nperm) ? "none" : "$(specs.nperm) (seed $(specs.seed))")
    println(io)
    by_policy = "policy" in names(result.agg)
    print_table(io, by_policy ? result.agg.policy : ["Aggregate ATT"], by_policy ? "Policy" : "", result.agg)
    if nrow(result.sub) > 0
        shown = first(result.sub, MAX_ROWS_SHOWN)
        println(io, "\n")
        print_table(io, shown.group, AGGREGATIONS[specs.agg][2], shown)
        nrow(result.sub) > MAX_ROWS_SHOWN && print(io, "\n... and ", nrow(result.sub) - MAX_ROWS_SHOWN, " more in the table `sub`")
    end
end

function print_table(io, row_names, title, table)

    # A table as text: the names of the rows, and numbers with four decimals
    columns = filter(in(keys(HEADERS)), names(table))
    width = maximum(textwidth, [row_names; title])
    widths = [max(8, length(HEADERS[name])) for name in columns]
    header = rpad(title, width) * "  " * join(lpad.(getindex.(Ref(HEADERS), columns), widths), "  ")
    print(io, header, "\n", "-"^textwidth(header))
    for (name, row) in zip(row_names, eachrow(table[!, columns]))
        cells = [lpad(ismissing(value) ? "" : @sprintf("%.4f", value), w) for (value, w) in zip(row, widths)]
        print(io, "\n", rstrip(rpad(name, width) * "  " * join(cells, "  ")))
    end
end


###########################################################################################
# Section 4: Accessors (coef, stderror, coefnames)                                        #
###########################################################################################

function estimates_table(result::UndidResult, level)

    # The aggregate (:agg) or the subaggregate ATTs (:sub)
    level in (:agg, :sub) || error("'level' must be :agg or :sub.")
    level == :agg && return result.agg
    return isempty(result.sub) ? DataFrame([name => Union{Missing, Float64}[] for name in ESTIMATE_COLUMNS]) : result.sub
end

"""
    coef(result::UndidResult; level = :agg)

The aggregate ATT (or the ATT of each policy) or, with `level = :sub`, the subaggregate ATTs, as a vector.
"""
StatsAPI.coef(result::UndidResult; level::Symbol = :agg) = copy(estimates_table(result, level).att)

"""
    stderror(result::UndidResult; level = :agg, type = :hc)

The standard errors of `coef(result; level = level)`: heteroskedasticity-consistent (`type = :hc`) or jackknife (`type = :jackknife`).
"""
function StatsAPI.stderror(result::UndidResult; level::Symbol = :agg, type::Symbol = :hc)
    type in (:hc, :jackknife) || error("'type' must be :hc or :jackknife.")
    table = estimates_table(result, level)
    return copy(type == :hc ? table.se : table.jknife_se)
end

"""
    coefnames(result::UndidResult; level = :agg)

The labels of the estimates that `coef(result; level = level)` returns.
"""
function StatsAPI.coefnames(result::UndidResult; level::Symbol = :agg)
    table = estimates_table(result, level)
    level == :sub && return isempty(result.sub) ? String[] : copy(table.group)
    return "policy" in names(table) ? copy(table.policy) : ["ATT"]
end
