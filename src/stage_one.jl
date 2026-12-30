###########################################################################################
# stage_one.jl: the CSV files that the silos receive                                      #
#                                                                                         #
#   Section 1: create_init_csv()                                                          #
#   Section 2: create_diff_df()                                                           #
###########################################################################################

const INIT_COLUMNS = ["silo_name", "start_time", "end_time", "treatment_time"]
const WEIGHTS = ("none", "diff", "att", "both")


###########################################################################################
# Section 1: create_init_csv()                                                            #
###########################################################################################

"""
    create_init_csv(silo_names, start_times, end_times, treatment_times;
                    covariates = nothing, filename = "init.csv", filepath = tempdir())

Create the `init.csv`, which lists the silos with their start, end and treatment times. Returns its contents as a DataFrame.

# Arguments
- `silo_names`: the names of the silos.
- `start_times`, `end_times`: when the analysis starts and ends, one value for all silos (or a vector with the same value for every
  silo).
- `treatment_times`: the treatment time of every silo, in the order of `silo_names`. Use `"control"` for silos that are never treated.
- `covariates`: the names of the covariates, if any.
- `filename`, `filepath`: the name of the CSV file and the folder to save it in (by default, a temporary folder).

All dates must be written in the same date format. [`undid_date_formats`](@ref) lists the formats.

# Example
```julia
create_init_csv([71, 58, 73, 46], 1989, 2000, [1991, 1993, "control", "control"]; covariates = ["asian", "black", "male"])
```
"""
function create_init_csv(silo_names, start_times, end_times, treatment_times;
                         covariates = nothing, filename::AbstractString = "init.csv", filepath::AbstractString = tempdir())

    path = output_path(filepath, filename)
    silos = String[label(name) for name in as_vector(silo_names)]
    treatments = String[lowercase(label(time)) for time in as_vector(treatment_times)]
    starts, ends = map((start_times, end_times)) do times
        texts = String[label(time) for time in as_vector(times)]
        length(texts) == 1 ? repeat(texts, length(silos)) : texts
    end
    if !(length(silos) == length(treatments) == length(starts) == length(ends))
        error("'silo_names' and 'treatment_times' must have the same length ($(length(silos)) and $(length(treatments))), and " *
              "'start_times' and 'end_times' either one value or as many as 'silo_names'.")
    end
    init = DataFrame(silo_name = silos, start_time = starts, end_time = ends, treatment_time = treatments)
    covariates = as_vector(covariates)
    isempty(covariates) || (init.covariates .= join(covariates, ";"))
    check_init(init)
    write_csv(init, path)
    return init
end

function check_init(init)

    # The checks of the init.csv
    absent = setdiff(INIT_COLUMNS, names(init))
    isempty(absent) || error("The init.csv must have the columns $(join(INIT_COLUMNS, ", ")). Not found: $(join(absent, ", ")).")
    nrow(init) < 2 && error("There must be at least two silos.")
    any(name -> any(in(("", "missing")), init[!, name]), INIT_COLUMNS) && error("There are missing values in the names or the times of the silos.")
    repeated = [name for name in unique(init.silo_name) if count(==(name), init.silo_name) > 1]
    isempty(repeated) || error("The following silos are listed more than once: $(join(repeated, ", "))")
    for name in ("start_time", "end_time")
        allequal(init[!, name]) || error("The $name must be the same for all silos.")
    end
    is_control = init.treatment_time .== "control"
    any(is_control) || error("At least one treatment time must be \"control\".")
    all(is_control) && error("At least one treatment time must be a date instead of \"control\".")

    slashes = filter(contains(r"[/\\]"), init.silo_name)
    isempty(slashes) || error("The following silo names have a slash: $(join(slashes, ", ")). The names are used as file names, so they " *
                              "cannot contain / or \\.")

    # Dates in the same format have the same separators. Days and months can have one or two digits, such as 1/1/2000.
    dates = [init.start_time[1]; init.end_time[1]; init.treatment_time[.!is_control]]
    pattern(date) = replace(replace(date, r"(?<!\d)\d{1,2}(?!\d)" => "0"), r"\d" => "0", r"[A-Za-z]" => "a")
    allequal(pattern.(dates)) || error("All dates must be written in the same date format.")
end


###########################################################################################
# Section 2: create_diff_df()                                                             #
###########################################################################################

"""
    create_diff_df(init_filepath, date_format, freq;
                   covariates = nothing, freq_multiplier = nothing, weights = "both",
                   filename = "empty_diff_df.csv", filepath = tempdir(), implementation = "blended")

Create the `empty_diff_df.csv`, which tells the silos what to compute. It is sent to every silo. Returns its contents as a DataFrame.

# Arguments
- `init_filepath`: the path of the `init.csv`.
- `date_format`: the format of the dates in the `init.csv`, such as `"yyyy"`. [`undid_date_formats`](@ref) lists the formats.
- `freq`: the length of a period: `"year"`, `"month"`, `"week"` or `"day"`.
- `covariates`: the names of the covariates. Defaults to those in the column `covariates` of the `init.csv`, separated by semicolons.
- `freq_multiplier`: the number of years, months, weeks or days in a period, if it is more than one. For example, `freq = "year"` with
  `freq_multiplier = 2` gives periods of two years.
- `weights`: the weights that [`undid_stage_three`](@ref) uses by default. `"diff"` weights the control silos of each ATT(r,t) by their
  numbers of observations, `"att"` weights the ATT(r,t)'s by the numbers of treated observations, `"both"` does both, and `"none"`
  neither.
- `filename`, `filepath`: the name of the CSV file and the folder to save it in (by default, a temporary folder).
- `implementation`: how the covariates enter under staggered adoption: `"blended"`, `"region"` or `"both"` (see below).

# Implementation
With `"blended"`, every silo estimates the effects of the covariates separately for every pair of periods. With `"region"`, every silo
estimates one effect per covariate from all of its periods. The results are then the same as those of `ccc = "region"` in DiDInt.jl,
and the silos only create trends data CSV files. With `"both"`, the silos compute both, and the choice is made in
`undid_stage_three()`. Without covariates, and under common adoption, all of them give the same results.

# Periods
The periods start at the start time. If a treatment time falls inside a period, the observations from the treatment time on belong to
the next period, which is then the first treated period. Observations after the end time are not used. A year such as 2000 stands for
January 1 of that year, so if the silos have daily dates, write the end time with a day, such as 2000-12-31.

Silos that are treated at or before the start time are left out, and silos that are treated after the end time are used as controls,
both with a warning.

# Example
```julia
create_diff_df("init.csv", "yyyy", "year")
```
"""
function create_diff_df(init_filepath::AbstractString, date_format::AbstractString, freq::AbstractString;
                        covariates = nothing, freq_multiplier = nothing, weights::AbstractString = "both",
                        filename::AbstractString = "empty_diff_df.csv", filepath::AbstractString = tempdir(), implementation = "blended")

    path = output_path(filepath, filename)
    date_format = check_date_format(date_format, "date_format")
    weights = check_option(weights, "weights", WEIGHTS)
    implementation = parse_implementation(implementation)
    freq = freq_text(freq, freq_multiplier)

    init = read_csv(init_filepath)
    "treatment_time" in names(init) && (init.treatment_time = lowercase.(init.treatment_time))
    check_init(init)
    start, stop = parse_dates([init.start_time[1], init.end_time[1]], date_format)
    start >= stop && error("The start time must be earlier than the end time.")
    init.treatment = Union{Missing, Date}[time == "control" ? missing : parse_date(time, date_format) for time in init.treatment_time]
    init = check_treatment_times(init, start, stop)

    # The periods, and the period from which every silo is treated (0 for control silos)
    is_treated = .!ismissing.(init.treatment)
    treatment_times = sort(unique(skipmissing(init.treatment)))
    starts = analysis_periods(start, stop, freq, treatment_times)
    g = zeros(Int, nrow(init))
    g[is_treated] = match_treatment_times(init.treatment[is_treated], starts)
    warn_shared_period(init.silo_name, init.treatment, g)

    covariates = isnothing(covariates) ? ("covariates" in names(init) ? covariate_list(init.covariates[1]) : "") : join(as_vector(covariates), ";")
    periods = format_dates(starts, date_format)
    if length(unique(g[is_treated])) == 1
        # Under common adoption, every treated silo is treated in the same period
        table = DataFrame(silo_name = init.silo_name, treat = Int.(is_treated),
                          common_treatment_time = format_date(first(treatment_times), date_format))
    else
        table = staggered_rows(init.silo_name, g, periods)
    end
    n_rows = nrow(table)
    empty_column() = Vector{Union{Missing, Float64}}(missing, n_rows)
    insertcols!(table, :start_time => format_date(start, date_format), :end_time => format_date(stop, date_format), :weights => weights,
                :diff_estimate => empty_column(), :diff_var => empty_column(), :diff_estimate_covariates => empty_column(),
                :diff_var_covariates => empty_column(), :covariates => covariates in ("", "NA") ? "none" : covariates,
                :date_format => date_format, :freq => freq, :n => empty_column(), :n_t => empty_column(), :anonymize_size => empty_column())
    if "gvar" in names(table)
        table.treatment_times .= join(format_dates(treatment_times, date_format), ";")
    end
    table.implementation .= implementation
    write_csv(table, path)
    return table
end

function covariate_list(text)

    # The covariates in an init.csv, which can be separated by semicolons or by commas, as "a;b"
    return join(filter(!isempty, strip.(split(text, occursin(";", text) ? ";" : ","))), ";")
end

function parse_implementation(implementation)

    # The implementations as they are written to the CSV file, separated by semicolons
    chosen = [lowercase(strip(string(name))) for name in as_vector(implementation)]
    chosen in (["both"], ["all"]) && (chosen = ["blended", "region"])
    if isempty(chosen) || !issubset(chosen, ("blended", "region"))
        error("'implementation' must be \"blended\", \"region\", or \"both\".")
    end
    return join(unique(chosen), ";")
end

function check_treatment_times(init, start, stop)

    # Silos that are treated from the start are left out, and silos that are treated after the end are controls
    always = coalesce.(init.treatment .<= start, false)
    if any(always)
        @warn "The following silos are treated at or before the start time ($(init.start_time[1])), so they have no period before treatment " *
              "and cannot serve as controls. They are left out: $(join(init.silo_name[always], ", "))"
        init = init[.!always, :]
    end
    later = coalesce.(init.treatment .> stop, false)
    if any(later)
        @warn "The following silos are treated after the end time ($(init.end_time[1])), so they are used as controls: " *
              join(init.silo_name[later], ", ")
        init.treatment[later] .= missing
    end
    all(ismissing, init.treatment) && error("No silo is treated between the start time and the end time.")
    return init
end

function warn_shared_period(silos, treatment, g)

    # Warn if two silos are treated at different times within the same period
    later = [silos[i] for i in eachindex(silos) if g[i] > 0 && treatment[i] > minimum(treatment[g .== g[i]])]
    isempty(later) && return
    @warn "THE ESTIMATES MAY BE BIASED: the following silos are treated later than another silo within the same period, so their " *
          "observations from between the two treatment times count as treated: $(join(later, ", ")). Use a shorter period length ('freq') " *
          "that keeps these treatment times apart."
end

function staggered_rows(silos, g, periods)

    # Every silo needs the change in its outcome between every period t from a treatment time on and the period before that
    # treatment time. The rows with RI = 1 are differences of treated silos for the treatment times of other silos. They are used
    # for the randomization inference and, with `notyet`, for the silo's part as a control. `periods` has the dates as text.
    table = DataFrame(silo_name = String[], gvar = String[], treat = Int[], diff_times = String[], gt = String[], RI = Int[])
    function add_rows(silo, period, treat, ri)
        for t in period:length(periods)
            push!(table, (silo, periods[period], treat, periods[t] * ";" * periods[period - 1], periods[period] * ";" * periods[t], ri))
        end
    end
    treatment_periods = sort(unique(g[g .> 0]))
    for period in treatment_periods, i in eachindex(silos)
        g[i] in (period, 0) && add_rows(silos[i], period, g[i] == period ? 1 : 0, 0)
    end
    for i in eachindex(silos), period in treatment_periods
        g[i] > 0 && g[i] != period && add_rows(silos[i], period, -1, 1)
    end
    return table
end
