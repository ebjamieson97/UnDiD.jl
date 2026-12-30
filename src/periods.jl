###########################################################################################
# periods.jl: dates and periods                                                           #
#                                                                                         #
#   Section 1: Date formats                                                               #
#   Section 2: The periods of the analysis                                                #
###########################################################################################


###########################################################################################
# Section 1: Date formats                                                                 #
###########################################################################################

const DATE_FORMATS = ["yyyy/mm/dd", "yyyy-mm-dd", "yyyymmdd", "yyyy/dd/mm", "yyyy-dd-mm", "yyyyddmm", "dd/mm/yyyy", "dd-mm-yyyy",
                      "ddmmyyyy", "mm/dd/yyyy", "mm-dd-yyyy", "mmddyyyy", "mm/yyyy", "mm-yyyy", "mmyyyy", "yyyy", "ddmonyyyy", "yyyym00"]

const MONTHS = ["jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"]

function date_pattern(date_format)

    # A regular expression for the dates in a format. Days and months can have one digit if there are separators.
    date_format == "yyyym00" && return r"^(?<year>\d{4})m(?<month>\d{1,2})$"i
    date_format == "ddmonyyyy" && return r"^(?<day>\d{1,2})(?<month>[a-z]{3})(?<year>\d{4})$"i
    digits = occursin(r"[/-]", date_format) ? "{1,2}" : "{2}"
    return Regex("^" * replace(date_format, "yyyy" => "(?<year>\\d{4})", "mm" => "(?<month>\\d$digits)", "dd" => "(?<day>\\d$digits)") * "\$")
end

const DATE_PATTERNS = Dict(date_format => date_pattern(date_format) for date_format in DATE_FORMATS)

"""
    undid_date_formats()

The date formats that the package reads, as a table with August 25, 1990 written in each of them.
"""
undid_date_formats() = DataFrame(date_format = DATE_FORMATS, example = [format_date(Date(1990, 8, 25), name) for name in DATE_FORMATS])

check_date_format(date_format, name) = check_option(date_format, name, DATE_FORMATS)

function parse_date(text, date_format)

    # One date. Months and years stand for their first day.
    found = match(DATE_PATTERNS[date_format], String(strip(text)))
    if !isnothing(found)
        part(name) = name in keys(found) ? found[name] : "1"
        month = date_format == "ddmonyyyy" ? something(findfirst(==(lowercase(found["month"])), MONTHS), 0) : parse(Int, part("month"))
        date = tryparse(Date, "$(found["year"])-$(lpad(month, 2, '0'))-$(lpad(part("day"), 2, '0'))")
        isnothing(date) || return date
    end
    error("The date \"$text\" does not match the date format \"$date_format\".")
end

function parse_dates(strings, date_format)

    # Several dates. Every distinct string is parsed once.
    dates = Dict{String, Date}()
    return Date[get!(() -> parse_date(text, date_format), dates, text) for text in strings]
end

function format_date(date::Date, date_format)
    date_format == "yyyym00" && return "$(year(date))m$(month(date))"
    pad(number) = lpad(number, 2, '0')
    return replace(date_format, "yyyy" => lpad(year(date), 4, '0'), "mon" => MONTHS[month(date)], "mm" => pad(month(date)), "dd" => pad(day(date)))
end

format_dates(dates, date_format) = String[format_date(date, date_format) for date in dates]


###########################################################################################
# Section 2: The periods of the analysis                                                  #
#                                                                                         #
# The periods start at the start time and follow each other in steps of `freq`. A         #
# treatment time belongs to the first period that starts at or after it. An observation   #
# belongs to the last period that starts at or before its date, unless a treatment time   #
# falls between the start of that period and its date: it then belongs to the next        #
# period. No period therefore mixes observations from before and after a treatment time.  #
# These are the rules of DiDInt.jl, so that both packages give the same periods.          #
###########################################################################################

const FREQUENCIES = Dict("yearly" => "year", "year" => "year", "years" => "year", "annual" => "year", "annually" => "year",
                         "monthly" => "month", "month" => "month", "months" => "month", "weekly" => "week", "week" => "week",
                         "weeks" => "week", "daily" => "day", "day" => "day", "days" => "day")

const UNITS = Dict("year" => Year, "month" => Month, "week" => Week, "day" => Day)

function freq_text(freq, freq_multiplier)

    # The length of a period as it is written to the CSV files, such as "1 year" or "2 years"
    unit = get(FREQUENCIES, lowercase(strip(string(freq))), nothing)
    isnothing(unit) && error("'freq' must be one of: year, month, week, day.")
    isnothing(freq_multiplier) && return "1 $unit"
    return "$(check_count(freq_multiplier, "freq_multiplier")) $(unit)s"
end

function parse_freq(freq)

    # A length such as "2 years" as a number and a unit
    found = match(r"^(\d+) (year|month|week|day)s?$", freq)
    isnothing(found) && error("The frequency \"$freq\" is not recognized.")
    return parse(Int, found[1]), String(found[2])
end

function analysis_periods(start, stop, freq, treatment_times)

    # The start dates of the periods from `start` to `stop`. A treatment time after the start of the last period adds one more
    # period, for the observations from the treatment time on. Steps of months or years that land on a day that the month does
    # not have go to its last day and, if all dates are the last days of their months, always do.
    value, unit = parse_freq(freq)
    month_ends = unit in ("month", "year") && all(date -> date == lastdayofmonth(date), [start; stop; treatment_times])
    period(i) = month_ends ? lastdayofmonth(start + UNITS[unit](value * i)) : start + UNITS[unit](value * i)
    starts = [start]
    while period(length(starts)) <= stop
        push!(starts, period(length(starts)))
    end
    length(starts) < 2 && error("There is only one period of $value $unit$(value > 1 ? "s" : "") between $start and $stop.")
    any(>(last(starts)), treatment_times) && push!(starts, period(length(starts)))
    return starts
end

# The number of the period that every treatment time belongs to
match_treatment_times(treatment_times, starts) = Int[searchsortedfirst(starts, time) for time in treatment_times]

function match_dates(dates, starts, stop, treatment_times)

    # The number of the period that every date belongs to, or 0 for dates before the first period or after `stop`
    T = length(starts)
    next_from = [minimum((time for time in treatment_times if i < T && starts[i] < time < starts[i + 1]); init = typemax(Date)) for i in 1:T]
    return map(dates) do date
        i = date > stop ? 0 : searchsortedlast(starts, date)
        i > 0 && date >= next_from[i] ? i + 1 : i
    end
end
