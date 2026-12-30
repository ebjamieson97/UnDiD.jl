###########################################################################################
# stage_three.jl: undid_stage_three(), which combines the silos' CSV files into ATTs      #
#                                                                                         #
#   Section 1: undid_stage_three()                                                        #
#   Section 2: Checks of the arguments                                                    #
#   Section 3: Checks of the CSV files                                                    #
###########################################################################################


###########################################################################################
# Section 1: undid_stage_three()                                                          #
###########################################################################################

"""
    undid_stage_three(dir_path; agg = "cohort", weights = nothing, covariates = false, notyet = false,
                      nperm = 999, verbose = 500, seed = rand(1:1000000), check_anon_size = false, hc = "hc1",
                      only = nothing, omit = nothing, ri_kernel_cutoff = 99, implementation = nothing,
                      treated_policies = nothing, combine_policies = false, policy_weighting = "equal")

Compute the average effect of treatment on the treated (ATT) from the CSV files of all silos. Returns an [`UnDiDResult`](@ref).

# Arguments
- `dir_path`: the folder with the `filled_diff_df_*.csv` and `trends_data_*.csv` files of all silos.
- `agg`: how ATTs are aggregated under staggered adoption. The options and their subaggregate ATTs are:
    - `"cohort"`: one for each treatment time
    - `"region"`: one for each treated silo
    - `"simple"`: one for each treatment time and period
    - `"rgt"`: one for each treated silo and period, i.e. the ATT(r,t)'s
    - `"time"`: one for each number of periods since treatment
    - `"calendar"`: one for each period
    - `"policy"`: none, but one ATT for each policy (see `treated_policies`)
    - `"policy_cohort"`, `"policy_gt"`, `"policy_time"`, `"policy_calendar"`: one ATT for each policy, with the subaggregate ATTs of
      `"cohort"`, `"simple"`, `"time"` and `"calendar"` within each policy
  Under common adoption there are no subaggregate ATTs, and the policy options all give one ATT for each policy.
- `weights`: `"diff"` weights the control silos of each ATT(r,t) by their numbers of observations, `"att"` weights the ATT(r,t)'s by the
  numbers of treated observations, `"both"` does both, and `"none"` neither. Under common adoption, every option other than `"none"`
  weights by the number of observations of each silo and period. Defaults to the choice made in [`create_diff_df`](@ref).
- `covariates`: whether to use the estimates that adjust for the covariates.
- `notyet`: if `true`, silos that are treated later are used as controls before their treatment, in addition to the never-treated silos.
- `nperm`: the number of assignments of the treatment times for the randomization inference. If there are fewer, all are used.
- `verbose`: print the progress of the randomization inference once every `verbose` permutations. `nothing` or `false` for no messages.
- `seed`: the seed of the random numbers for the randomization inference.
- `check_anon_size`: if `true`, print the `anonymize_size` of the silos.
- `hc`: the heteroskedasticity-consistent covariance matrix estimator: `"hc0"`, `"hc1"`, `"hc2"`, `"hc3"` or `"hc4"`, or the number.
- `only`, `omit`: the silos to use, or to leave out.
- `ri_kernel_cutoff`: the randomization inference p-values are kernel-smoothed if fewer than this number of permutations are used.
  `nothing`, `false` or `0` for no smoothing.
- `implementation`: `"blended"` or `"region"`, how the covariates enter under staggered adoption, see [`create_diff_df`](@ref). Defaults to
  the choice made there (`"blended"` if it was `"both"`).
- `treated_policies`: for the policy options of `agg`, the policy of every treated silo, such as `Dict(71 => "A", 58 => "B")`.
- `combine_policies`: for the policy options of `agg`, if `true`, also compute a pooled ATT, the average of the ATTs of the policies.
- `policy_weighting`: the weights of the policies in the pooled ATT: `"equal"`, or their numbers of treated observations
  (`"treated_obs"`), of ATT(r,t)'s (`"treated_cells"`) or of treated silos (`"treated_regions"`).

# Staggered adoption
For every treated silo r and every period t from its treatment on, ATT(r,t) is the change in the silo's outcome since the period before
treatment, minus the average change of its control silos. The subaggregate ATTs chosen with `agg` are averages of ATT(r,t)'s, and the
aggregate ATT is an average of the subaggregate ATTs. See Karim, Webb, Austin & Strumpf (2026) and Karim & Webb (2026).

# Common adoption
The aggregate ATT is the coefficient on the treatment indicator in a regression of the mean outcomes of every silo and period on silo and
time fixed effects. See Section 5.1 of Karim, Webb, Austin & Strumpf (2026). This is also used if all silos for which an ATT can be
computed have the same treatment time.

# Inference
The jackknife leaves out one silo at a time. It needs at least two treated and two control silos, also for each subaggregate ATT. The
randomization inference p-value is the share of assignments of the treatment times (counting the actual one) with an estimate at least as
large as the actual estimate in absolute value (MacKinnon & Webb 2020). It is kernel-smoothed (Racine & MacKinnon 2007) if there are few
assignments. The standard error of a single ATT(r,t) is not defined for `"hc2"`, `"hc3"` and `"hc4"`. Estimates that cannot be computed are
`missing`.

# Example
```julia
result = undid_stage_three("folder with the files"; covariates = true, seed = 1)
result          # prints a summary
result.sub      # the subaggregate ATTs as a DataFrame
```
"""
function undid_stage_three(dir_path::AbstractString; agg::AbstractString = "cohort", weights::Union{AbstractString, Nothing} = nothing,
                           covariates::Bool = false, notyet::Bool = false, nperm::Real = 999, verbose::Union{Real, Nothing} = 500,
                           seed::Integer = rand(1:1000000), check_anon_size::Bool = false, hc::Union{AbstractString, Integer} = "hc1",
                           only = nothing, omit = nothing, ri_kernel_cutoff::Union{Real, Nothing} = 99,
                           implementation::Union{AbstractString, Nothing} = nothing, treated_policies::Union{AbstractDict, Nothing} = nothing,
                           combine_policies::Bool = false, policy_weighting::AbstractString = "equal")

    agg = parse_agg(agg)
    hc = check_option(hc isa Integer ? "hc$hc" : hc, "hc", ("hc0", "hc1", "hc2", "hc3", "hc4"))
    nperm = check_count(nperm, "nperm")
    verbose = isnothing(verbose) || verbose == 0 ? nothing : check_count(verbose, "verbose")
    ri_kernel_cutoff = parse_cutoff(ri_kernel_cutoff)
    isnothing(implementation) || (implementation = check_option(implementation, "implementation", ("blended", "region")))
    isnothing(weights) || (weights = check_option(weights, "weights", WEIGHTS))
    policy_weighting = check_option(policy_weighting, "policy_weighting", ("equal", "treated_obs", "treated_cells", "treated_regions"))
    if !combine_policies && policy_weighting != "equal"
        error("'policy_weighting' only applies with combine_policies = true.")
    end

    # Read and combine the CSV files
    diff_df, trends = combine_diff_data(dir_path), combine_trends_data(dir_path, covariates)
    isnothing(diff_df) && isnothing(trends) && error("No filled diff_df or trends data CSV files found in: $dir_path")
    treated_silos = isnothing(diff_df) ? String[] : diff_df.silo_name[diff_df.treat .== 1]
    isnothing(trends) || (treated_silos = [treated_silos; trends.silo_name[trends.first_treated .> 0]])
    treated_silos = unique(treated_silos)
    silos = unique([isnothing(diff_df) ? String[] : diff_df.silo_name; isnothing(trends) ? String[] : trends.silo_name])
    only, omit = match_silos(only, "only", silos), match_silos(omit, "omit", silos)
    diff_df, trends = select_silos(diff_df, only, omit), select_silos(trends, only, omit)
    if (isnothing(diff_df) || nrow(diff_df) == 0) && (isnothing(trends) || nrow(trends) == 0)
        error("No data remaining after applying 'only' and 'omit'. Check that the silo names match those in the data.")
    end

    # Which estimates of the silos to use. Under common adoption, there are only the trends data.
    source = isnothing(trends) ? diff_df : trends
    if isnothing(implementation)
        chosen = "implementation" in names(source) ? String(first(split(source.implementation[1], ";"))) : "NA"
        implementation = chosen == "region" ? "region" : "blended"
    end
    one_treatment_time = isnothing(trends) || length(unique(skipmissing(trends.treatment_date))) <= 1
    use_trends = isnothing(diff_df) || implementation == "region"
    if use_trends
        check_trends(trends, covariates, dir_path)
        if implementation == "blended" && !one_treatment_time
            error("No filled diff_df CSV files found in: $dir_path. They are needed for implementation = \"blended\". " *
                  "implementation = \"region\" only needs the trends data.")
        end
    end

    check_same_periods(trends)
    if use_trends
        warn_missing_files(diff_df, trends, "filled_diff_df", "trends_data")
    else
        warn_missing_files(trends, diff_df, "trends_data", "filled_diff_df")
    end

    # Policies, and the weights that can be used
    by_policy = is_policy_agg(agg)
    policies = parse_policies(treated_policies, treated_silos, by_policy)
    pool = by_policy && combine_policies ? policy_weighting : nothing
    if isnothing(weights)
        # (trends data from undidR 3 do not have the choice of stage one)
        chosen = !isnothing(trends) && "weights" in names(trends) ? trends : diff_df
        weights = check_option(chosen.weights[1], "weights", WEIGHTS)
    end
    date_format = check_date_format(source.date_format[1], "date_format")

    # The differences of the silos under staggered adoption
    prepared = nothing
    if !use_trends
        weights = available_weights(weights, diff_df)
        needed = [["diff"]; weights in ("diff", "both") ? ["n"] : []; weights in ("att", "both") || pool == "treated_obs" ? ["n_t"] : []]
        differences, dates = blended_differences(diff_df, covariates)
        prepared = prepare_differences(differences, dates, notyet, needed, format_dates(dates, date_format))
    elseif !one_treatment_time
        differences, dates = region_differences(trends)
        prepared = prepare_differences(differences, dates, notyet, ["diff", "n", "n_t"], format_dates(dates, date_format))
    end
    # Treated silos without an ATT are left out. If this leaves a single treatment time, it is common adoption, which needs the trends data.
    if !isnothing(prepared) && !isnothing(trends) && "lambda_covariates" in names(trends) && length(unique(prepared.own_g[prepared.own_g .> 0])) == 1
        trends = trends[(trends.first_treated .== 0) .| in(Set(prepared.silos)).(trends.silo_name), :]
        check_trends(trends, covariates, dir_path)
        prepared = nothing
    end
    if check_anon_size
        println("The anonymize_size of every silo:")
        for row in eachrow(unique(source[!, ["silo_name", "anonymize_size"]]))
            println("  ", row.silo_name, ": ", csv_text(row.anonymize_size))
        end
    end

    # A generator of its own, which leaves Julia's global random numbers alone
    rng = Xoshiro(seed)
    if isnothing(prepared)
        if notyet
            @warn "'notyet' is not applicable to a common treatment time."
            notyet = false
        end
        adoption, agg = "common", by_policy ? "policy" : "none"
        cells = common_adoption_cells(trends, weights, policies)
        results = common_adoption_compute(cells, by_policy, pool, nperm, hc, ri_kernel_cutoff, rng)
    else
        if agg == "none"
            @warn "'agg' cannot be \"none\" for staggered adoption. Setting agg to \"cohort\"."
            agg = "cohort"
        end
        adoption = "staggered"
        results = staggered_compute(prepared, agg, weights, hc, notyet, policies, pool, nperm, ri_kernel_cutoff, verbose, rng)
    end

    first_date, last_date = isnothing(trends) ? (diff_df.start_time[1], diff_df.end_time[1]) : format_dates(extrema(trends.time), date_format)
    specs = (agg = agg, adoption = adoption, implementation = implementation, weights = weights,
             covariates = covariates ? used_covariates(source) : String[], notyet = notyet, hc = hc, period = source.freq[1],
             start_date = first_date, end_date = last_date, nperm = results.nperm, seed = seed, combine_policies = !isnothing(pool),
             policy_weighting = policy_weighting, date_format = date_format)
    return build_result(results, specs, prepared, use_trends ? nothing : diff_df, trends)
end


###########################################################################################
# Section 2: Checks of the arguments                                                      #
###########################################################################################

function parse_agg(agg)

    # The aggregation, with other names for some of them
    agg = lowercase(strip(agg))
    agg = get(Dict("g" => "cohort", "gt" => "simple", "silo" => "region", "sgt" => "rgt"), agg, agg)
    agg == "none" && return agg
    haskey(AGGREGATIONS, agg) || error("'agg' must be one of: cohort, region, simple, rgt, time, calendar, policy, policy_gt, policy_cohort, " *
                                       "policy_calendar, policy_time.")
    return agg
end

function parse_cutoff(ri_kernel_cutoff)
    isnothing(ri_kernel_cutoff) && return 0
    if ri_kernel_cutoff === true || !(ri_kernel_cutoff >= 0)
        error("'ri_kernel_cutoff' must be a non-negative number, or nothing for no smoothing.")
    end
    return Real(ri_kernel_cutoff)
end

function parse_policies(treated_policies, treated_silos, by_policy)

    # The policy of every treated silo. Without `treated_policies` all have the same policy.
    (isnothing(treated_policies) || !by_policy) && return Dict{String, String}(silo => "1" for silo in treated_silos)
    policies = Dict{String, String}(label(silo) => label(policy) for (silo, policy) in treated_policies)
    unknown = sort(setdiff(collect(keys(policies)), treated_silos))
    isempty(unknown) || error("'treated_policies' names silos that are not treated silos in the data: $(join(unknown, ", "))")
    without = [silo for silo in treated_silos if get(policies, silo, "") == ""]
    isempty(without) || error("'treated_policies' has no policy for the following treated silos: $(join(without, ", "))")
    return policies
end


###########################################################################################
# Section 3: Checks of the CSV files                                                      #
###########################################################################################

function match_silos(names, argument, silos)

    # The names in `only` or `omit` as text, with a warning about names that are not in the data
    isnothing(names) && return nothing
    names = label.(as_vector(names))
    unknown = setdiff(names, silos)
    isempty(unknown) || @warn "The following names in '$argument' are not silos in the data: $(join(unknown, ", "))"
    return names
end

function select_silos(table, only, omit)

    # The rows of the silos in `only` and not in `omit`
    isnothing(table) && return nothing
    isnothing(only) || (table = table[in(only).(table.silo_name), :])
    isnothing(omit) || (table = table[.!in(omit).(table.silo_name), :])
    return table
end

function check_trends(trends, covariates, folder)

    # Do the trends data have what the estimates need?
    if isnothing(trends) || !("lambda_covariates" in names(trends))
        error("The trends data CSV files in $folder are missing or come from an earlier version of undidR, undid or UnDiD.jl. The silos need " *
              "to run stage two with a current version.")
    end
    if covariates
        without = setdiff(trends.silo_name, trends.silo_name[.!isnan.(trends.lambda_covariates)])
        if !isempty(without)
            error("No values of lambda_covariates found in the trends data of: $(join(without, ", ")). These silos need to run " *
                  "undid_stage_two() with covariates, or set covariates = false.")
        end
    end
    if !issubset(skipmissing(trends.treatment_date), trends.time)
        error("No period in the trends data CSV files starts at the treatment time. The silos need to run stage two with a current version.")
    end
end

function check_same_periods(trends)

    # Were the files of all silos made with the same empty_diff_df.csv? They then have the same length of a period, and the same periods
    # between the first and the last one that they share. (Files from undidR 3 are not compared.)
    (isnothing(trends) || !("implementation" in names(trends))) && return nothing
    trends = trends[trends.implementation .!= "NA", :]
    silos = unique(trends.silo_name)
    isempty(silos) && return nothing
    periods = map(silos) do silo
        rows = trends[trends.silo_name .== silo, :]
        (rows.freq[1], sort(unique(rows.time)))
    end
    usual_freq, usual = argmax(own -> count(==(own), periods), periods)
    function differs((freq, own))
        shared(time) = max(first(own), first(usual)) <= time <= min(last(own), last(usual))
        return freq != usual_freq || filter(shared, own) != filter(shared, usual)
    end
    different = silos[differs.(periods)]
    if !isempty(different)
        error("The files of the following silos were made with another empty_diff_df.csv than those of the other silos, as they have other " *
              "periods: $(join(different, ", ")). All silos need to run undid_stage_two() with the same empty_diff_df.csv.")
    end
end

function warn_missing_files(table, used, name, used_name)

    # Silos that have only one of the two kinds of files, and not the one that is used
    isnothing(table) && return nothing
    absent = setdiff(table.silo_name, used.silo_name)
    if !isempty(absent)
        @warn "The following silos have a $name CSV file but no $used_name CSV file in the folder, so they are left out: $(join(absent, ", "))"
    end
end

function used_covariates(source)

    # The covariates, from a silo that ran stage two with covariates
    listed = filter(!in(("none", "NA", "")), source.covariates)
    return isempty(listed) ? String[] : String.(split(listed[1], ";"))
end

function available_weights(weights, diff_df)

    # The weights that can be used, given which numbers of observations are in the filled diff_df CSV files
    levels = Dict("none" => String[], "diff" => ["n"], "att" => ["n_t"], "both" => ["n", "n_t"])
    absent = [name for name in levels[weights] if all(isnan, diff_df[!, name])]
    isempty(absent) && return weights
    chosen = findfirst(==(setdiff(levels[weights], absent)), levels)
    @warn "The weights \"$weights\" need values for $(join(absent, " and ")), but all of these are missing. Setting weights to \"$chosen\"."
    return chosen
end
