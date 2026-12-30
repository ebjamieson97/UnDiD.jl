using CSV
using CategoricalArrays
using DataFrames
using Dates
using LinearAlgebra
using Logging
using Random
using Statistics
using Test
using Undid

const STAGGERED = joinpath(@__DIR__, "merit", "staggered")
const COMMON = joinpath(@__DIR__, "merit", "common")
const REFERENCE = joinpath(@__DIR__, "reference")

# The merit data in test/merit: the first treated year of the treated states
const TREATED = Dict("71" => "1991", "58" => "1993", "64" => "1996", "59" => "1997", "85" => "1997", "57" => "1998")

# A CSV file with every value as text
read_text(path) = coalesce.(CSV.read(path, DataFrame; types = String, missingstring = nothing), "")

function run_quietly(f)

    # The result of f(), its warnings, and the message of its error (nothing if there is none). Other exceptions than those of error() are
    # not caught.
    logger = TestLogger(min_level = Logging.Warn)
    result = message = nothing
    with_logger(logger) do
        redirect_stdout(devnull) do
            try
                result = f()
            catch exception
                exception isa ErrorException || rethrow()
                message = exception.msg
            end
        end
    end
    return (result = result, warnings = String[string(log.message) for log in logger.logs], error = message)
end

quiet(f) = (run = run_quietly(f); isnothing(run.error) ? run.result : error(run.error))
gives_error(f, text) = occursin(text, something(run_quietly(f).error, ""))
gives_warning(f, text) = any(contains(text), run_quietly(f).warnings)

function printed(f)

    # What f() prints
    path, io = mktemp()
    redirect_stdout(() -> with_logger(f, NullLogger()), io)
    close(io)
    return read(path, String)
end

# The tests can be run one file at a time: Pkg.test(test_args = ["stage_one"])
for name in ("stage_one", "stage_two", "stage_three", "plots", "reference")
    if isempty(ARGS) || name in ARGS
        @testset "$name" begin
            include("test_$name.jl")
        end
    end
end
