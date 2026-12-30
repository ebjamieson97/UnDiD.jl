# On the merit data (12 states). The numbers are those of undidR 4.0.0.

const SILOS = ["46", "54", "23", "86", "32", "58", "64", "59", "85", "57", "71", "73"]
fit(folder = STAGGERED; options...) = quiet(() -> undid_stage_three(folder; nperm = 1, options...))

@testset "Same as undidR" begin
    for (folder, agg, covariates, implementation, expected) in ((STAGGERED, "cohort", false, "blended", [.0758568774, .0358027781, .0406666638]),
                                                                (STAGGERED, "region", true, "blended", [.0724957456, .0262040168, .0356810336]),
                                                                (STAGGERED, "calendar", true, "region", [.0765012486, .0122624477, .0343399241]),
                                                                (STAGGERED, "simple", false, "blended", [.0758568774, .0191824051, .0406666638]),
                                                                (COMMON, "cohort", true, "region", [.0205499582, .0386745861, .0381278468]))
        agg = fit(folder; agg = agg, covariates = covariates, implementation = implementation).agg
        @test [agg.att[1], agg.se[1], agg.jknife_se[1]] ≈ expected rtol = 1e-7
    end
end

@testset "Implementations are the same without covariates" begin
    blended, region = fit(; implementation = "blended"), fit(; implementation = "region")
    @test blended.sub.att ≈ region.sub.att && blended.att_rt.att ≈ region.att_rt.att && blended.att_rt.se ≈ region.att_rt.se
end

@testset "The jackknife leaves out one silo at a time" begin
    for (folder, options) in ((STAGGERED, (;)), (STAGGERED, (agg = "time", notyet = true, covariates = true)),
                              (STAGGERED, (agg = "calendar", implementation = "region", weights = "none")), (COMMON, (covariates = true,)))
        result = fit(folder; options...)
        estimates = [only(coef(fit(folder; omit = name, options...))) for name in unique(result.trends.silo_name)]
        n = length(estimates)
        @test only(stderror(result; type = :jackknife)) ≈ sqrt((n - 1) / n * sum(abs2, estimates .- mean(estimates)))
    end
end

@testset "Common adoption is a two-way fixed effects regression" begin
    # With few silos and many periods, and with many silos and few periods
    function check(result, hc)
        trends = result.trends
        treated = coalesce.(trends.time_since_treatment .>= 0, false)
        silos, T = unique(trends.silo_name), maximum(trends.period)
        x = Float64[treated trends.silo_name .== permutedims(silos) trends.period .== (2:T)']
        root = sqrt.(trends.n)
        xw, yw = root .* x, root .* trends.y
        beta = xw \ yw
        bread = inv(xw' * xw)
        resid, h = yw - xw * beta, diag(xw * bread * xw')
        n, k = size(x)
        omega = resid .^ 2 .* (hc == 0 ? 1 : hc == 1 ? n / (n - k) : hc == 2 ? 1 ./ (1 .- h) : hc == 3 ? 1 ./ (1 .- h) .^ 2 : (1 .- h) .^ -min.(4, n .* h ./ k))
        @test only(coef(result)) ≈ beta[1]
        @test only(stderror(result)) ≈ sqrt((bread * (xw' * (omega .* xw)) * bread)[1, 1])
    end
    foreach(hc -> check(fit(COMMON; hc = hc), hc), 0:4)
    folder, rng = mktempdir(), Xoshiro(3)
    for silo in 1:15
        n = rand(rng, 10:50, 4)
        CSV.write(joinpath(folder, "trends_data_$silo.csv"),
                  DataFrame(silo_name = silo, treatment_time = silo <= 6 ? "2002" : "control", time = 2000:2003, mean_outcome = randn(rng, 4), lambda_covariates = "NA",
                            covariates = "none", date_format = "yyyy", freq = "1 year", n = n, weights = "both", anonymize_size = "NA", implementation = "blended"))
    end
    foreach(hc -> check(fit(folder; hc = hc), hc), 0:4)
    result = fit(COMMON)
    @test result.specs.adoption == "common" && isempty(result.sub) && isempty(result.att_rt)
end

@testset "Defaults" begin
    result = fit()
    specs = result.specs
    @test (specs.agg, specs.weights, specs.implementation, specs.hc) == ("cohort", "both", "blended", "hc1")
    @test (specs.period, specs.start_date, specs.end_date) == ("1 year", "1989", "2000")
    @test result.sub.group == ["1991", "1993", "1996", "1997", "1998"] && sum(result.sub.weight) ≈ 1
end

@testset "Weights default to the choice of stage one" begin
    folder = mktempdir()
    chosen = fit(; weights = "none")
    for drop_from_trends in (false, true)
        for file in readdir(STAGGERED)
            table = read_text(joinpath(STAGGERED, file))
            "weights" in names(table) && (table.weights .= "none")
            drop_from_trends && startswith(file, "trends") && select!(table, Not(:weights))
            CSV.write(joinpath(folder, file), table)
        end
        default = fit(folder)
        @test default.specs.weights == "none" && coef(default) == coef(chosen)
    end
end

@testset "Randomization inference" begin
    Random.seed!(1)
    expected = rand(3)
    Random.seed!(1)
    first_run, second_run = (quiet(() -> undid_stage_three(STAGGERED; seed = 5, nperm = 500)) for _ in 1:2)
    @test isequal(first_run.sub, second_run.sub) && isequal(first_run.agg, second_run.agg)
    @test rand(3) == expected
    @test gives_warning(() -> undid_stage_three(COMMON), "Setting nperm to 5")
    @test fit(COMMON; nperm = 999).specs.nperm == 5
    @test occursin("Completed 500 of 1000 permutations", printed(() -> undid_stage_three(STAGGERED; nperm = 1000)))
    @test printed(() -> undid_stage_three(STAGGERED; nperm = 1000, verbose = nothing)) == ""

    # All assignments are different, and none is the actual one
    g, policy = [2, 2, 3, 0, 0, 0], [1, 2, 1, 0, 0, 0]
    for nperm in (10^6, 60)
        drawn_g, drawn_policy = with_logger(() -> Undid.label_assignments(g, policy, nperm, Xoshiro(1)), NullLogger())
        pairs = [collect(zip(drawn_g[b, :], drawn_policy[b, :])) for b in axes(drawn_g, 1)]
        @test length(pairs) == min(nperm, 119) && allunique(pairs) && !(collect(zip(g, policy)) in pairs)
        @test all(pair -> sort(pair) == sort(collect(zip(g, policy))), pairs)
    end
    many = [fill(2, 40); fill(3, 40); fill(0, 40)]
    drawn_g, _ = with_logger(() -> Undid.label_assignments(many, zeros(Int, 120), 5, Xoshiro(1)), NullLogger())
    @test allunique(eachrow(drawn_g)) && all(row -> sort(row) == sort(many), eachrow(drawn_g))

    # The p-value of every aggregation is that of estimating each assignment on its own
    prepared_silos = unique(first_run.trends.silo_name)
    own = Dict(row.silo_name => row.treatment_time for row in eachrow(first_run.trends))
    placebos = Float64[]
    drawn = with_logger(() -> Undid.label_assignments([own[name] == "control" ? 0 : parse(Int, own[name]) for name in prepared_silos],
                                                      [own[name] == "control" ? 0 : 1 for name in prepared_silos], 40, Xoshiro(7)), NullLogger())[1]
    for row in eachrow(drawn)
        folder = mktempdir()
        for (name, g) in zip(prepared_silos, row)
            table = read_text(joinpath(STAGGERED, "trends_data_$name.csv"))
            table.treatment_time .= g == 0 ? "control" : string(g)
            CSV.write(joinpath(folder, "trends_data_$name.csv"), table)
        end
        push!(placebos, only(coef(fit(folder; implementation = "region", covariates = true, notyet = true))))
    end
    result = fit(; nperm = 40, seed = 7, implementation = "region", covariates = true, notyet = true, ri_kernel_cutoff = 0)
    @test result.agg.ri_pval[1] ≈ (1 + count(>=(abs(result.agg.att[1])), abs.(placebos))) / 41
end

@testset "Policies" begin
    policies = Dict(71 => "A", 58 => "A", 64 => "A", "59" => "B 2", "85" => "B 2", "57" => "B 2")
    result = fit(; agg = "policy_cohort", treated_policies = policies, combine_policies = true)
    att = coef(result)
    @test coefnames(result) == ["Pooled", "A", "B 2"] && att[1] ≈ (att[2] + att[3]) / 2
    @test unique(result.sub.policy) == ["A", "B 2"]
    weighted = fit(; agg = "policy", treated_policies = policies, combine_policies = true, policy_weighting = "treated_cells")
    cells = [count(==(name), result.att_rt.policy) for name in ("A", "B 2")]
    @test weighted.agg.policy_weight[2:3] ≈ cells ./ sum(cells)
end

@testset "only and omit" begin
    @test coef(fit(; omit = [71, "73"])) == coef(fit(; only = SILOS[1:end - 2]))
    # A single treatment time is left: common adoption
    @test fit(; omit = ["71", "58", "64", "57"]).specs.adoption == "common"
end

@testset "Unknown names in only and omit" begin
    @test gives_warning(() -> undid_stage_three(STAGGERED; nperm = 1, omit = [72, 73]), "names in 'omit' are not silos in the data: 72")
    @test coef(fit(; omit = [72, 73])) == coef(fit(; omit = 73))
end

@testset "A second copy of a file, and empty rows" begin
    for kind in ("filled_diff_df", "trends_data")
        folder = mktempdir()
        foreach(file -> cp(joinpath(STAGGERED, file), joinpath(folder, file)), readdir(STAGGERED))
        cp(joinpath(STAGGERED, "$(kind)_71.csv"), joinpath(folder, "$(kind)_71 (1).csv"))
        @test gives_error(() -> undid_stage_three(folder), "The silo 71 is in more than one CSV file: $(kind)_71 (1).csv, $(kind)_71.csv")
    end
    folder = mktempdir()
    for file in readdir(STAGGERED)
        text = read(joinpath(STAGGERED, file), String)
        write(joinpath(folder, file), text, repeat(",", count(==(','), first(eachline(IOBuffer(text))))), "\n")
    end
    @test coef(fit(folder)) == coef(fit())
end

function copy_files(leave_out...)
    folder = mktempdir()
    foreach(file -> cp(joinpath(STAGGERED, file), joinpath(folder, file)), setdiff(readdir(STAGGERED), leave_out))
    return folder
end

@testset "Files that do not belong together" begin
    folder = copy_files("filled_diff_df_58.csv")
    @test gives_warning(() -> undid_stage_three(folder; nperm = 1),
                        "a trends_data CSV file but no filled_diff_df CSV file in the folder, so they are left out: 58")
    @test coef(fit(folder)) == coef(fit(; omit = 58))
    @test gives_warning(() -> undid_stage_three(copy_files("trends_data_58.csv"); implementation = "region", nperm = 1),
                        "no trends_data CSV file in the folder, so they are left out: 58")

    # A silo whose files have other periods. Fewer years at the start are not a problem.
    folder = copy_files()
    path = joinpath(folder, "trends_data_58.csv")
    trends = read_text(path)
    CSV.write(path, trends[parse.(Int, trends.time) .> 1990, :])
    @test isnothing(run_quietly(() -> undid_stage_three(folder; nperm = 1)).error)
    trends = trends[isodd.(parse.(Int, trends.time)), :]
    trends.freq .= "2 years"
    CSV.write(path, trends)
    @test gives_error(() -> undid_stage_three(folder), "as they have other periods: 58.")
    @test isnothing(run_quietly(() -> undid_stage_three(folder; nperm = 1, omit = 58)).error)

    write(joinpath(folder, "trends_data_summary.csv"), "name,mean\na,1\n")
    @test gives_error(() -> undid_stage_three(folder), "trends_data_summary.csv is not a trends data CSV file: it has no column silo_name")

    # The covariates are those of a silo that used them
    folder = copy_files()
    path = joinpath(folder, "trends_data_23.csv")
    write(path, replace(read(path, String), "asian;black;male" => "none"))
    @test fit(folder; covariates = true).specs.covariates == ["asian", "black", "male"]
end

@testset "`region` needs only the trends data" begin
    folder = mktempdir()
    foreach(file -> cp(joinpath(STAGGERED, file), joinpath(folder, file)), filter(startswith("trends_data_"), readdir(STAGGERED)))
    region = fit(folder; implementation = "region")
    @test only(coef(region)) ≈ .0758568774 rtol = 1e-8
    @test isnothing(region.diff)
    @test gives_error(() -> undid_stage_three(folder; implementation = "blended"), "No filled diff_df CSV files")
end

@testset "Errors and warnings" begin
    policies = Dict(name => "A" for name in keys(TREATED))
    for (options, message) in (((agg = "state",), "'agg' must be one of"), ((weights = "all",), "'weights' must be one of"), ((hc = 5,), "'hc' must be one of"),
                               ((nperm = 0,), "'nperm' must be"), ((nperm = 1.5,), "'nperm' must be"), ((implementation = "int",), "'implementation' must be one of"),
                               ((agg = "policy", treated_policies = Dict("71" => "A")), "has no policy for"),
                               ((agg = "policy", treated_policies = merge(policies, Dict("73" => "A"))), "not treated silos"),
                               ((agg = "policy", policy_weighting = "treated_obs"), "combine_policies = true"), ((only = 1,), "No data remaining"),
                               ((ri_kernel_cutoff = -1,), "'ri_kernel_cutoff' must be"))
        @test gives_error(() -> undid_stage_three(STAGGERED; options...), message)
    end
    @test gives_error(() -> undid_stage_three("no such folder"), "does not exist")
    @test gives_error(() -> undid_stage_three(mktempdir()), "No filled diff_df or trends data")
    @test gives_warning(() -> undid_stage_three(COMMON; notyet = true), "'notyet' is not applicable")
    @test gives_warning(() -> undid_stage_three(STAGGERED; only = ["71", "58", "73"]), "2 treated silos and 2 control silos")
    @test ismissing(only(stderror(fit(; only = ["71", "58", "73"]); type = :jackknife)))
end

@testset "Display and methods" begin
    result = fit(; covariates = true, seed = 1)
    text = sprint(show, MIME("text/plain"), result)
    for part in ("staggered", "asian, black, male", "blended", "never-treated silos", "1 year, from 1989 to 2000", "Aggregate ATT", "Treatment Time")
        @test occursin(part, text)
    end
    @test coefnames(result; level = :sub) == result.sub.group && coef(result; level = :sub) == result.sub.att
    @test isempty(coef(fit(COMMON); level = :sub)) && isempty(coefnames(fit(COMMON); level = :sub))
    rgt = fit(; agg = "rgt")
    @test occursin("more in the table `sub`", sprint(show, MIME("text/plain"), rgt)) && rgt.sub.group[1] == "57: 1998;1998"
    @test occursin("anonymize_size", printed(() -> undid_stage_three(STAGGERED; nperm = 1, check_anon_size = true)))
end
