###########################################################################################
# checks.jl: checks of arguments and small helpers that several files share               #
###########################################################################################

# A single value as a vector of one, `nothing` as an empty vector, and anything else as a vector
as_vector(::Nothing) = Any[]
as_vector(value::Union{AbstractString, Symbol, Number, TimeType}) = Any[value]
as_vector(values) = collect(Any, values)

# A name as text. Numbers without decimals are written without them, so 71.0 is "71".
label(value) = String(strip(string(value)))
label(value::Real) = !(value isa Bool) && isinteger(value) ? string(BigInt(value)) : string(value)

function check_option(value, name, options)

    # An argument that is one of several options
    chosen = value isa Union{AbstractString, Symbol} ? lowercase(strip(string(value))) : value
    chosen in options || error("'$name' must be one of: $(join(options, ", ")).")
    return String(chosen)
end

function check_count(value, name)

    # An argument that is a positive integer
    if !(value isa Real) || value isa Bool || !isfinite(value) || value < 1 || !isinteger(value)
        error("'$name' must be a positive integer.")
    end
    return Int(value)
end

# An array whose NaN stand for missing values, as the user sees it
with_missing(values) = Union{Missing, Float64}[isnan(value) ? missing : value for value in values]
