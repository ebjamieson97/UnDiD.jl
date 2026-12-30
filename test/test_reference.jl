# Compares the CSV files, warnings and results with those of undidR 4.0.0 for 20 simulated datasets with small and missing cells, collinear
# covariates, and daily, monthly and yearly dates

const CASES, CALLS, MESSAGES, RESULTS = (read_text(joinpath(REFERENCE, "$name.csv")) for name in ("cases", "calls", "messages", "results"))

# The random numbers of undidR for the choice of a treated silo's stand-in, if there are any
const UNIFORMS = Ref{Vector{Float64}}(Float64[])
@eval UnDiD uniforms(rng, rows, columns) = isempty($UNIFORMS[]) ? rand(rng, rows, columns) : reshape($UNIFORMS[][1:rows * columns], rows, columns)

or_nothing(text) = isempty(text) ? nothing : text
as_number(text) = text in ("", "NA", "NaN", "missing") ? NaN : tryparse(Float64, text)

function same_values(ours, expected)

    # Equal as text, or as numbers
    ours == expected && return true
    a, b = as_number(ours), as_number(expected)
    (isnothing(a) || isnothing(b)) && return false
    return isapprox(a, b; rtol = 1e-8, atol = 1e-10, nans = true)
end

function run_step(f, case, step)

    # Runs a stage, and checks that it gives as many warnings as undidR, or that both give an error
    expected = first.(MESSAGES.message[(MESSAGES.case .== case) .& (MESSAGES.step .== step)])
    run = run_quietly(f)
    @test (length(run.warnings), !isnothing(run.error)) == (count(==('W'), expected), 'E' in expected)
    return run.result
end

function same_files(folder, reference)
    files = filter(file -> !(file in ("data.csv", "init.csv") || startswith(file, "uniform_")), readdir(reference))
    return all(files) do file
        ours, expected = read_text(joinpath(folder, file)), read_text(joinpath(reference, file))
        names(ours) == names(expected) && size(ours) == size(expected) && all(same_values.(Matrix(ours), Matrix(expected)))
    end
end

function same_results(result, case, call)
    renamed = Dict("weights" => "weight")
    return all(eachrow(RESULTS[(RESULTS.case .== case) .& (RESULTS.call .== call), :])) do row
        row.table == "specs" && return same_values(string(result.specs[Symbol(row.column == "weighting" ? "weights" : row.column)]), row.value)
        table = getfield(result, Symbol(row.table))
        column = get(renamed, row.column, row.column)
        column == "group" && return true
        column in names(table) || return row.value in ("NA", "")
        return same_values(string(table[parse(Int, row.row), column]), row.value)
    end
end

function read_data(path)
    data = read_text(path)
    for name in intersect(["x1", "x3", "x4", "y"], names(data))
        data[!, name] = [value in ("", "NA") ? missing : parse(Float64, value) for value in data[!, name]]
    end
    return data
end

@testset "$(case.case)" for case in eachrow(CASES)
    folder, reference = mktempdir(), joinpath(REFERENCE, case.case)
    size = parse(Int, case.anonymize)
    diff_df = run_step(case.case, "diff") do
        create_diff_df(joinpath(reference, "init.csv"), case.date_format, case.freq; covariates = or_nothing(split(case.covariates)),
                       freq_multiplier = case.mult == "0" ? nothing : parse(Int, case.mult), weights = case.weights, implementation = case.implementation,
                       filepath = folder)
    end
    isnothing(diff_df) && continue
    data = read_data(joinpath(reference, "data.csv"))
    for silo in unique(diff_df.silo_name)
        run_step(case.case, "two $silo") do
            undid_stage_two(joinpath(folder, "empty_diff_df.csv"), silo, data[data.silo .== silo, :], "time", "y"; silo_date_format = case.date_format,
                            filepath = folder, anonymize_weights = size > 0, anonymize_size = max(1, size), factor = or_nothing(split(case.factor)))
        end
    end
    @test same_files(folder, reference)

    for call in eachrow(CALLS[CALLS.case .== case.case, :])
        random = joinpath(reference, "uniform_$(call.call).csv")
        UNIFORMS[] = isfile(random) ? parse.(Float64, readlines(random)[2:end]) : Float64[]
        policies = isempty(call.policies) ? nothing : Dict(Pair(split(pair, "=")...) for pair in split(call.policies, "|"))
        result = run_step(case.case, "three $(call.call)") do
            undid_stage_three(folder; agg = call.agg, weights = call.weights, covariates = call.covariates == "TRUE", notyet = call.notyet == "TRUE",
                              nperm = parse(Float64, call.nperm), verbose = nothing, hc = parse(Int, call.hc), ri_kernel_cutoff = parse(Float64, call.cutoff),
                              implementation = or_nothing(call.implementation), treated_policies = policies, combine_policies = call.combine == "TRUE",
                              policy_weighting = call.policy_weighting, omit = or_nothing(isempty(call.omit) ? "" : split(call.omit, "|")))
        end
        isnothing(result) || @test same_results(result, case.case, call.call)
    end
end
UNIFORMS[] = Float64[]
