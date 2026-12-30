###########################################################################################
# csv_files.jl: reading and writing the CSV files that the stages exchange. They have the #
# same columns as those of the R package undidR, the Stata package undid and the Python   #
# package undidpy, so the silos of one analysis can use different languages.              #
###########################################################################################

const SHARED_COLUMNS = ["silo_name", "treat", "start_time", "end_time", "weights", "diff_estimate", "diff_var", "diff_estimate_covariates",
                        "diff_var_covariates", "covariates", "date_format", "freq", "n", "n_t", "anonymize_size"]
const STAGGERED_COLUMNS = ["gvar", "diff_times", "gt", "RI"]
const TRENDS_COLUMNS = ["silo_name", "treatment_time", "time", "mean_outcome", "covariates", "date_format", "freq", "n"]

# How missing values are written
const MISSING_TEXT = ("NA", "missing", "NaN", "")

function output_path(folder, filename)

    # The path of a CSV file that is about to be written
    endswith(filename, ".csv") || error("The filename must end in .csv.")
    isdir(folder) || error("The folder $folder does not exist.")
    return joinpath(folder, filename)
end

# A value as it is written to a CSV file, in quotes if it needs them
csv_text(::Union{Missing, Nothing}) = "NA"
csv_text(value::AbstractFloat) = isnan(value) ? "NA" : isinteger(value) && abs(value) < 1e15 ? string(Int(value)) : string(value)
csv_text(value) = occursin(r"[\",\r\n]", string(value)) ? "\"" * replace(string(value), "\"" => "\"\"") * "\"" : string(value)

function write_csv(table, path)
    open(path, "w") do file
        println(file, join(csv_text.(names(table)), ","))
        for row in eachrow(table)
            println(file, join((csv_text(value) for value in row), ","))
        end
    end
    println(basename(path), " saved to: ", path)
end

function read_csv(path)

    # Read a CSV file with every value as text
    isfile(path) || error("The file $path could not be found.")
    text = String(chopprefix(read(path, String), "\ufeff"))
    isvalid(text) || error("The file $path is not saved as UTF-8, so its accents cannot be read. In Excel, save it as \"CSV UTF-8\".")
    header = first(split(text, "\n"; limit = 2))
    if occursin(";", header) && !occursin(",", header)
        error("The file $path has semicolons between the values instead of commas. Save it as a CSV file with commas.")
    end
    cells = try
        readdlm(IOBuffer(text), ',', String)
    catch
        error("The file $path could not be read.")
    end
    columns = String.(strip.(cells[1, :]))
    named = findall(!isempty, columns)
    allunique(columns[named]) || error("The file $path has several columns with the same name.")
    table = DataFrame([String.(strip.(cells[2:end, j])) for j in named], columns[named])

    # Spreadsheet programs can add empty rows
    return filter(row -> any(!isempty, row), table)
end

function to_numbers(column, name)

    # A column of text as numbers, NaN for missing values
    return map(column) do text
        number = text in MISSING_TEXT ? NaN : tryparse(Float64, text)
        isnothing(number) ? error("The column $name has a value that is not a number: \"$text\".") : number
    end
end

function read_diff_df(path)

    # Read an empty or a filled diff_df. The dates of the periods are added as the columns `g`, `t` and `pre`, except for common
    # adoption, where the files have the column `common_treatment_time` instead.
    table = read_csv(path)
    common = "common_treatment_time" in names(table)
    absent = setdiff(common ? SHARED_COLUMNS : [SHARED_COLUMNS; STAGGERED_COLUMNS], names(table))
    isempty(absent) || error("$path is not a diff_df CSV file: it has no column $(join(absent, ", ")).")
    nrow(table) == 0 && error("$path has no rows.")
    "implementation" in names(table) || (table.implementation .= "blended")
    for name in ("diff_estimate", "diff_var", "diff_estimate_covariates", "diff_var_covariates", "n", "n_t", "anonymize_size")
        table[!, name] = to_numbers(table[!, name], name)
    end
    table.treat = Int.(to_numbers(table.treat, "treat"))
    if !common
        date_format = check_date_format(table.date_format[1], "date_format")
        table.RI = Int.(to_numbers(table.RI, "RI"))
        table.g = parse_dates(table.gvar, date_format)
        table.t = parse_dates(first.(split.(table.diff_times, ";")), date_format)
        table.pre = parse_dates(last.(split.(table.diff_times, ";")), date_format)
    end
    return table
end

function files_in(folder, prefix)

    # The CSV files in a folder whose names start with `prefix`
    isdir(folder) || error("The folder $folder does not exist.")
    return [joinpath(folder, name) for name in sort(readdir(folder)) if startswith(name, prefix) && endswith(name, ".csv")]
end

function check_repeated_silos(tables, paths)

    # A silo in more than one of the files that are combined, such as a file and a second download of it, is an error
    files = Dict{String, String}()
    for (table, path) in zip(tables, paths), silo in unique(table.silo_name)
        haskey(files, silo) && error("The silo $silo is in more than one CSV file: $(files[silo]), $(basename(path)). Keep only one of them " *
                                     "in the folder.")
        files[silo] = basename(path)
    end
end

function combine_diff_data(folder)

    # All filled diff_df files in a folder as one table, or nothing if there are none. Files for common adoption, which earlier
    # versions of the packages wrote, are left out.
    paths = files_in(folder, "filled_diff_df_")
    tables = [read_diff_df(path) for path in paths]
    staggered = [!("common_treatment_time" in names(table)) for table in tables]
    tables = tables[staggered]
    check_repeated_silos(tables, paths[staggered])
    return isempty(tables) ? nothing : reduce((a, b) -> vcat(a, b; cols = :union), tables)
end

function combine_trends_data(folder, covariates)

    # All trends data files in a folder as one table, or nothing if there are none
    paths = files_in(folder, "trends_data_")
    isempty(paths) && return nothing
    tables = read_csv.(paths)
    for (table, path) in zip(tables, paths)
        absent = setdiff(TRENDS_COLUMNS, names(table))
        isempty(absent) || error("$path is not a trends data CSV file: it has no column $(join(absent, ", ")).")
    end
    check_repeated_silos(tables, paths)
    trends = coalesce.(reduce((a, b) -> vcat(a, b; cols = :union), tables), "NA")
    date_format = check_date_format(trends.date_format[1], "date_format")
    trends.time_label = trends.time
    trends.time = parse_dates(trends.time, date_format)
    is_control = lowercase.(trends.treatment_time) .== "control"
    trends.treatment_date = Union{Missing, Date}[control ? missing : parse_date(time, date_format) for (control, time) in zip(is_control, trends.treatment_time)]
    for name in ("n", "mean_outcome", "lambda_covariates", "mean_outcome_residualized", "diff_var", "diff_var_covariates")
        name in names(trends) && (trends[!, name] = to_numbers(trends[!, name], name))
    end

    # `y`: the silos' time effects, and `var`: the variance of the difference between two periods. Files from earlier versions
    # only have `mean_outcome_residualized`, which is only used in plots.
    adjusted = "lambda_covariates" in names(trends) ? "lambda_covariates" : "mean_outcome_residualized"
    covariates && !(adjusted in names(trends)) && error("The trends data CSV files in $folder have no column lambda_covariates.")
    trends.y = copy(trends[!, covariates ? adjusted : "mean_outcome"])
    var = covariates ? "diff_var_covariates" : "diff_var"
    trends.var = var in names(trends) ? copy(trends[!, var]) : fill(NaN, nrow(trends))

    # The number of the period, of the first treated period (0 for control silos), and of periods since treatment
    starts = sort(unique(trends.time))
    trends.period = searchsortedfirst.(Ref(starts), trends.time)
    trends.first_treated = Int[ismissing(date) ? 0 : searchsortedfirst(starts, date) for date in trends.treatment_date]
    trends.time_since_treatment = Union{Missing, Int}[g == 0 ? missing : t - g for (t, g) in zip(trends.period, trends.first_treated)]
    return trends
end
