###########################################################################################
# stage_two.jl: undid_stage_two(), which every silo runs on its own data                  #
#                                                                                         #
#   Section 1: undid_stage_two()                                                          #
#   Section 2: The silo's data: missing values, dates and categorical covariates          #
#   Section 3: Filling the CSV files                                                      #
###########################################################################################


###########################################################################################
# Section 1: undid_stage_two()                                                            #
###########################################################################################

"""
    undid_stage_two(empty_diff_filepath, silo_name, silo_df, time_column, outcome_column;
                    silo_date_format = nothing, consider_covariates = true, filepath = tempdir(),
                    anonymize_weights = false, anonymize_size = 5, factor = nothing)

Compute what the analysis needs from the data of one silo.

Creates `filled_diff_df_{silo_name}.csv`, with the differences in mean outcomes between periods, and `trends_data_{silo_name}.csv`,
with the mean outcome of every period. The silo sends them back for [`undid_stage_three`](@ref). Under common adoption, and if only
`implementation = "region"` was chosen in [`create_diff_df`](@ref), only the trends data are needed, and only that file is created.

Returns a named tuple with the contents of the files, `diff_df` (`nothing` if it is not needed) and `trends_data`.

# Arguments
- `empty_diff_filepath`: the path of the `empty_diff_df.csv`.
- `silo_name`: the name of the silo, as in the `empty_diff_df.csv`.
- `silo_df`: the data of the silo as a DataFrame, one row per observation. Covariates must have the names used in the
  `empty_diff_df.csv`.
- `time_column`: the column with the dates: dates, strings in the format `silo_date_format`, or years as numbers.
- `outcome_column`: the column with the outcome.
- `silo_date_format`: the format of the dates in `time_column`, such as `"yyyy-mm-dd"`. Only needed if they are strings.
  [`undid_date_formats`](@ref) lists the formats.
- `consider_covariates`: if `false`, nothing is computed with covariates.
- `filepath`: the folder to save the CSV files in (by default, a temporary folder).
- `anonymize_weights`: if `true`, the numbers of observations in the CSV files are rounded to multiples of `anonymize_size`.
- `anonymize_size`: see `anonymize_weights`. It is also the smallest number that is reported.
- `factor`: covariates whose numbers stand for categories.

# Details
Covariates with text or categorical values, and those named in `factor`, are turned into dummy variables, leaving out the first
category (in the order of the levels of a categorical column, and sorted otherwise).

Rows with missing or infinite values in the columns used are left out, with a warning. Empty text is missing. Covariates that are
collinear with earlier ones are left out as well, with a warning.

The column `lambda_covariates` of the trends data holds the covariate-adjusted mean outcome of every period.

# Example
```julia
undid_stage_two("empty_diff_df.csv", 71, data, "year", "coll")
```
"""
function undid_stage_two(empty_diff_filepath::AbstractString, silo_name, silo_df::AbstractDataFrame, time_column, outcome_column;
                         silo_date_format::Union{AbstractString, Nothing} = nothing, consider_covariates::Bool = true,
                         filepath::AbstractString = tempdir(), anonymize_weights::Bool = false, anonymize_size::Real = 5, factor = nothing)

    isfinite(anonymize_size) && round(anonymize_size) >= 1 || error("'anonymize_size' must be a positive integer.")
    anonymize_size = round(Int, anonymize_size)
    silo_name = label(silo_name)
    diff_path = output_path(filepath, "filled_diff_df_$silo_name.csv")
    trends_path = output_path(filepath, "trends_data_$silo_name.csv")

    diff_df = read_diff_df(empty_diff_filepath)
    silos = unique(diff_df.silo_name)
    diff_df = diff_df[diff_df.silo_name .== silo_name, :]
    nrow(diff_df) == 0 && error("The silo_name \"$silo_name\" is not in the empty_diff_df.csv, which has: $(join(silos, ", "))")
    own = diff_df[1, :]
    common_adoption = "common_treatment_time" in names(diff_df)
    date_format = check_date_format(own.date_format, "date_format")

    # The data
    covariates = !consider_covariates || own.covariates in ("none", "", "NA") ? String[] : unique(String.(split(own.covariates, ";")))
    y, time, columns = silo_columns(silo_df, string(time_column), string(outcome_column), covariates)
    x, x_names = expand_covariates(covariates, columns, factor_covariates(factor, covariates), length(y))
    dates = silo_dates(time, time_column, silo_date_format)

    # Match the dates of the silo to the periods of the analysis
    start, stop = parse_dates([own.start_time, own.end_time], date_format)
    if common_adoption
        treatment_times = parse_dates(unique(diff_df.common_treatment_time), date_format)
    elseif "treatment_times" in names(diff_df)
        treatment_times = parse_dates(split(own.treatment_times, ";"), date_format)
    else
        treatment_times = sort(unique(diff_df.g))
    end
    starts = analysis_periods(start, stop, own.freq, treatment_times)
    periods = format_dates(starts, date_format)
    warn_after_end(dates, starts, stop)
    period = match_dates(dates, starts, stop, treatment_times)
    used = period .> 0
    any(used) || error("The silo has no observations within the periods of the analysis.")
    data = demean_by_period(y[used], x[used, :], period[used], length(starts))
    any(==(0), data.n) && @warn "No obs found for: $(join(periods[data.n .== 0], ", "))"

    # The period from which the silo is treated
    if common_adoption
        g = match_treatment_times(treatment_times, starts)[1]
        if sum(data.n[1:g - 1]) == 0 || sum(data.n[g:end]) == 0
            error("The silo needs at least one observation before and one from the treatment time ($(periods[g])).")
        end
        treatment_time = own.treat == 1 ? periods[g] : "control"
    else
        own = diff_df[findfirst(==(0), diff_df.RI), :]
        treatment_time = own.treat == 1 ? format_date(own.g, date_format) : "control"
    end

    # The number of observations, rounded if this was requested
    count(n) = !anonymize_weights || n == 0 ? n : max(anonymize_size, anonymize_size * round(Int, n / anonymize_size))

    implementation = split(own.implementation, ";")
    anonymized = anonymize_weights ? anonymize_size : missing
    trends = fill_trends_data(data, x_names, common_adoption, common_adoption || "region" in implementation)
    trends = DataFrame(silo_name = silo_name, treatment_time = treatment_time, time = periods, mean_outcome = with_missing(trends.mean_outcome),
                       lambda_covariates = with_missing(trends.lambda_covariates),
                       covariates = isempty(covariates) ? "none" : join(covariates, ";"), date_format = date_format, freq = own.freq,
                       n = count.(data.n), diff_var = with_missing(trends.diff_var), diff_var_covariates = with_missing(trends.diff_var_covariates),
                       weights = own.weights, anonymize_size = anonymized, implementation = own.implementation)
    if common_adoption || !("blended" in implementation)
        write_csv(trends, trends_path)
        reason = common_adoption ? "under common adoption" : "for implementation \"region\""
        println("This is the only file needed from this silo $reason. There is no filled_diff_df_$silo_name.csv.")
        return (diff_df = nothing, trends_data = trends)
    end

    fill_diff_df!(diff_df, data, x_names, starts, count)
    diff_df.anonymize_size .= anonymized
    select!(diff_df, Not([:g, :t, :pre]))
    write_csv(diff_df, diff_path)
    write_csv(trends, trends_path)
    return (diff_df = diff_df, trends_data = trends)
end


###########################################################################################
# Section 2: The silo's data: missing values, dates and categorical covariates            #
###########################################################################################

is_blank(value) = value isa AbstractString && all(isspace, value)
is_missing(value) = ismissing(value) || (value isa AbstractFloat && !isfinite(value)) || is_blank(value)

function silo_columns(silo_df, time_column, outcome_column, covariates)

    # The outcome, the dates and the covariates (a vector of columns), without the rows that have missing values in any of them
    for (name, argument) in ((time_column, "time_column"), (outcome_column, "outcome_column"))
        name in names(silo_df) || error("'$argument': there is no column \"$name\" in the data of the silo.")
    end
    absent = setdiff(covariates, names(silo_df))
    if !isempty(absent)
        error("Could not find the covariates $(join(absent, ", ")) in the data of the silo. Rename the columns to match the " *
              "empty_diff_df.csv, or set consider_covariates = false.")
    end
    column_names = [outcome_column; time_column; covariates]
    columns = [silo_df[!, name] for name in column_names]

    # Infinite values and empty text count as missing
    infinite, notes = String[], String[]
    keep = trues(nrow(silo_df))
    for (name, column) in zip(column_names, columns)
        values = DataAPI.unwrap.(column)
        n_infinite = count(value -> value isa AbstractFloat && isinf(value), values)
        n_infinite > 0 && push!(infinite, "$n_infinite in $name")
        missing_here = is_missing.(values)
        blank = count(is_blank, values)
        any(missing_here) && push!(notes, "$name: $(count(missing_here))" * (blank > 0 ? " ($blank empty)" : ""))
        keep .&= .!missing_here
    end
    isempty(infinite) || @warn "Infinite values are treated as missing values. Found: $(join(infinite, ", "))"
    if !all(keep)
        @warn "Found missing values in the following columns: $(join(notes, ", ")). Dropped $(count(!, keep)) row(s) with missing values. " *
              "$(count(keep)) row(s) remain."
        any(keep) || error("No rows remain after dropping rows with missing values.")
    end
    y = identity.(columns[1][keep])
    eltype(y) <: Real || error("'outcome_column': the column \"$outcome_column\" must be numeric.")
    return Float64.(y), identity.(columns[2][keep]), [column[keep] for column in columns[3:end]]
end

function factor_covariates(factor, covariates)

    # The covariates named in `factor`
    named = String[string(name) for name in as_vector(factor)]
    ignored = setdiff(named, covariates)
    if !isempty(ignored)
        @warn "The following columns named in 'factor' are not covariates being considered and are ignored: $(join(ignored, ", "))"
    end
    return intersect(named, covariates)
end

function expand_covariates(covariates, columns, factors, n)

    # The covariates as a matrix, with one dummy variable for every category but the first of a categorical covariate, and their
    # names. `n` is the number of observations.
    x, x_names, single = Vector{Float64}[], String[], String[]
    for (name, column) in zip(covariates, columns)
        # (a categorical column of numbers has categorical values as its elements, not numbers)
        values = identity.(DataAPI.unwrap.(column))
        if !(name in factors) && all(value -> value isa Real, column)
            push!(x, Float64.(values))
            push!(x_names, name)
            continue
        end
        if !(name in factors) && eltype(values) <: TimeType
            error("The covariate \"$name\" has dates. Covariates must be numbers, booleans or categories.")
        end
        present = Set(values)
        categories = [category for category in DataAPI.unwrap.(DataAPI.levels(column)) if category in present]
        length(categories) < 2 && push!(single, name)
        for category in categories[2:end]
            push!(x, Float64.(values .== category))
            push!(x_names, name * "_" * label(category))
        end
    end
    isempty(single) || @warn "The following covariates have only one category in this silo and were dropped: $(join(single, ", "))"
    return isempty(x) ? zeros(n, 0) : reduce(hcat, x), x_names
end

function silo_dates(column, name, date_format)

    # The dates of the observations
    column = identity.(DataAPI.unwrap.(column))
    eltype(column) <: Union{Date, DateTime} && return Date.(column)
    if eltype(column) <: Real
        years = label.(column)
        all(contains(r"^\d{4}$"), years) || error("'time_column': the numbers in the column \"$name\" must be years with 4 digits.")
        return parse_dates(years, "yyyy")
    end
    eltype(column) <: AbstractString || error("'time_column': the column \"$name\" must have dates, strings, or years as numbers.")
    isnothing(date_format) && error("'silo_date_format' must be specified, as the dates in the column \"$name\" are strings.")
    return parse_dates(column, check_date_format(date_format, "silo_date_format"))
end

function warn_after_end(dates, starts, stop)

    # Observations that are after the end time but still within the length of the last period may be an oversight
    last_start = maximum(filter(<=(stop), starts))
    n = count(date -> stop < date < last_start + maximum(diff(starts)), dates)
    if n > 0
        @warn "$n observation(s) shortly after the end time ($stop) are not used. If they should be, the end time in the init.csv has to be later."
    end
end


###########################################################################################
# Section 3: Filling the CSV files                                                        #
###########################################################################################

function fill_diff_df!(diff_df, data, x_names, starts, count)

    # The difference between the two periods of every row, without and with covariates, its variance, and its numbers of
    # observations
    if !issubset(diff_df.pre, starts) || !issubset(diff_df.t, starts)
        error("The diff_times in the empty_diff_df.csv are not periods of the analysis. Create the file again with create_diff_df().")
    end
    weights = diff_df.weights[1]
    plain = without_covariates(data)
    collinear = [String[] for _ in x_names]
    undefined = (estimate = NaN, variance = NaN)

    # Rows with the same pair of periods have the same difference
    results = Dict{Tuple{Int, Int}, NTuple{6, Float64}}()
    for row in eachrow(diff_df)
        pre, post = searchsortedfirst(starts, row.pre), searchsortedfirst(starts, row.t)
        if !haskey(results, (pre, post)) && data.n[pre] > 0 && data.n[post] > 0
            difference = two_period_difference(plain, pre, post)
            adjusted = isempty(x_names) ? undefined : two_period_difference(data, pre, post)
            for j in get(adjusted, :collinear, Int[])
                push!(collinear[j], row.diff_times)
            end
            results[(pre, post)] = (difference.estimate, difference.variance, adjusted.estimate, adjusted.variance,
                                    weights in ("diff", "both") ? count(data.n[pre] + data.n[post]) : NaN,
                                    weights in ("att", "both") ? count(data.n[post]) : NaN)
        end
    end
    rows = [get(results, (searchsortedfirst(starts, pre), searchsortedfirst(starts, t)), ntuple(_ -> NaN, 6)) for (pre, t) in zip(diff_df.pre, diff_df.t)]
    for (j, name) in enumerate(("diff_estimate", "diff_var", "diff_estimate_covariates", "diff_var_covariates", "n", "n_t"))
        diff_df[!, name] = with_missing(getindex.(rows, j))
    end
    warn_collinear(x_names, collinear, "blended")
end

function fill_trends_data(data, x_names, common_adoption, warn_dropped)

    # The estimates in the trends data: one row per period
    n_periods = length(data.n)
    lambda_covariates, diff_var, diff_var_covariates = (fill(NaN, n_periods) for _ in 1:3)
    if !isempty(x_names)
        lambda_covariates, dropped = time_effects(data)
        warn_dropped && warn_collinear(x_names, [j in dropped ? [""] : String[] for j in eachindex(x_names)], "region")
    end

    # With two silos and two periods, the standard error of the ATT under common adoption comes from the variances of the silos'
    # differences
    observed = findall(>(0), data.n)
    if common_adoption && length(observed) == 2
        diff_var = fill(two_period_difference(without_covariates(data), observed...).variance, n_periods)
        isempty(x_names) || (diff_var_covariates = fill(two_period_difference(data, observed...).variance, n_periods))
    end
    return (mean_outcome = data.y_mean, lambda_covariates = lambda_covariates, diff_var = diff_var, diff_var_covariates = diff_var_covariates)
end
