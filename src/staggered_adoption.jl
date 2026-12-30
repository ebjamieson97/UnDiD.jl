###########################################################################################
# staggered_adoption.jl: stage three under staggered adoption                             #
#                                                                                         #
#   Section 1: Aggregations                                                               #
#   Section 2: Differences                                                                #
#   Section 3: ATT(r,t), subaggregate ATTs and the aggregate ATT                          #
#   Section 4: The estimates for any assignment of the treatment times                    #
#   Section 5: Jackknife                                                                  #
#   Section 6: Randomization inference                                                    #
#                                                                                         #
# For treated silo r, first treated in period g, and every period t from g on:            #
#   ATT(r,t) = (Y_{r,t} - Y_{r,g-1}) - mean over the control silos of the same difference #
# The control silos are weighted by their numbers of observations with the weights        #
# "diff" and "both". The subaggregate ATTs are averages of ATT(r,t)'s and the aggregate   #
# ATT is an average of these, weighted by the numbers of treated observations with the    #
# weights "att" and "both" (Karim, Webb, Austin & Strumpf 2026; Karim & Webb 2026).       #
###########################################################################################


###########################################################################################
# Section 1: Aggregations                                                                 #
###########################################################################################

# What each aggregation averages over: the columns of the ATT(r,t) table that define its groups, and what the groups are called
const AGGREGATIONS = Dict(
    "cohort" => ([:g], "Treatment Time"),
    "region" => ([:silo], "Silo"),
    "simple" => ([:g, :t], "Treatment Time;Period"),
    "rgt" => ([:silo, :g, :t], "Silo: Treatment Time;Period"),
    "time" => ([:event_time], "Periods Post Treatment"),
    "calendar" => ([:t], "Period"),
    "policy" => (Symbol[], "Policy"),
    "policy_gt" => ([:g, :t], "Policy: Treatment Time;Period"),
    "policy_cohort" => ([:g], "Policy: Treatment Time"),
    "policy_calendar" => ([:t], "Policy: Period"),
    "policy_time" => ([:event_time], "Policy: Periods Post Treatment"))

is_policy_agg(agg) = startswith(agg, "policy")


###########################################################################################
# Section 2: Differences                                                                  #
#                                                                                         #
# A table with one row per silo and cell (g, t). `treat` is 1 for treated silos in the    #
# cells of their own treatment time, 0 for never-treated silos, and -1 for treated silos  #
# in the cells of other treatment times.                                                  #
###########################################################################################

function blended_differences(diff_df, covariates)

    # The differences in the filled diff_df CSV files ("blended"), and the dates of the periods
    diff_df = sort(diff_df, [:g, :t]; alg = MergeSort)
    dates = sort(unique([diff_df.g; diff_df.t]))
    suffix = covariates ? "_covariates" : ""
    differences = DataFrame(silo = diff_df.silo_name, g = searchsortedfirst.(Ref(dates), diff_df.g), t = searchsortedfirst.(Ref(dates), diff_df.t),
                            treat = diff_df.treat, diff = diff_df[!, "diff_estimate" * suffix], var = diff_df[!, "diff_var" * suffix],
                            n = diff_df.n, n_t = diff_df.n_t)
    # t is the first, second, ... period from g on
    periods_of = Dict(g => sort(unique(differences.t[differences.g .== g])) for g in unique(differences.g))
    differences.event_time = [searchsortedfirst(periods_of[g], t) - 1 for (g, t) in zip(differences.g, differences.t)]
    return differences, dates
end

function region_differences(trends)

    # The same differences from the time effects in the trends data ("region")
    silos, dates = unique(trends.silo_name), sort(unique(trends.time))
    number = Dict(name => i for (i, name) in enumerate(silos))
    effects, n, own_g = fill(NaN, length(silos), length(dates)), fill(NaN, length(silos), length(dates)), zeros(Int, length(silos))
    for row in eachrow(trends)
        r = number[row.silo_name]
        effects[r, row.period], n[r, row.period], own_g[r] = row.y, row.n, row.first_treated
    end
    rows = [(silo = silos[r], g = g, t = t, treat = own_g[r] == 0 ? 0 : own_g[r] == g ? 1 : -1, diff = effects[r, t] - effects[r, g - 1],
             var = NaN, n = n[r, t] + n[r, g - 1], n_t = n[r, t], event_time = t - g)
            for r in eachindex(silos) for g in sort(unique(own_g[own_g .> 0])) for t in g:length(dates)]
    return DataFrame(rows), dates
end

function prepare_differences(differences, dates, notyet, needed, date_labels)

    # Select the differences that enter the estimates, for which the columns `needed` must not be missing. Returns them with the
    # names of the silos, the period from which each is treated (0 for never), the silos that are missing differences needed for
    # randomization inference, and the dates of the periods.
    treated_rows = differences[differences.treat .== 1, :]
    nrow(treated_rows) == 0 && error("No treated silos found. Unable to compute any ATTs.")
    silos = unique(differences.silo)
    g_of = Dict(zip(treated_rows.silo, treated_rows.g))
    own_g = [get(g_of, name, 0) for name in silos]

    # With `notyet`, silos treated later are controls until their treatment
    if notyet
        later = [get(g_of, name, 0) > t for (name, t) in zip(differences.silo, differences.t)]
        differences.treat[(differences.treat .== -1) .& later] .= 0
    end

    available = .![any(isnan, row) for row in eachrow(differences[!, needed])]
    if !all(available)
        labels = ["$(row.silo) ($(date_labels[row.g]);$(date_labels[row.t]))" for row in eachrow(differences[.!available, :])]
        more = length(labels) > 5 ? ", and $(length(labels) - 5) more" : ""
        @warn "No difference is available for $(length(labels)) of the $(nrow(differences)) combinations of silo and (treatment time;period): " *
              "$(join(first(labels, 5), ", "))$more. These are left out."
        differences = differences[available, :]
    end

    # A cell needs both a treated and a control silo
    cell = collect(zip(differences.g, differences.t))
    complete = intersect(Set(cell[differences.treat .== 1]), Set(cell[differences.treat .== 0]))
    if isempty(complete)
        error("No treated silo has a difference for the same treatment time and period as a control silo. Unable to compute any ATTs.")
    end
    differences = differences[in(complete).(cell), :]

    # Treated silos that enter no estimate, as treated or as control silo
    used = Set(differences.silo[differences.treat .!= -1])
    unused = silos[(own_g .> 0) .& .!in(used).(silos)]
    if !isempty(unused)
        @warn "No ATT can be computed for the following treated silos. They are left out of the analysis: $(join(unused, ", "))"
        differences = differences[.!in(Set(unused)).(differences.silo), :]
    end
    n_rows = Dict{String, Int}()
    for name in differences.silo
        n_rows[name] = get(n_rows, name, 0) + 1
    end
    keep = [haskey(n_rows, name) for name in silos]
    silos, own_g = silos[keep], own_g[keep]

    # Randomization inference gives every silo every treatment time, so it needs the difference of every silo in every cell. Every
    # treated silo also needs to be observed in the period before its own treatment.
    has_own = Set(treated_rows.silo[.!isnan.(treated_rows.diff)])
    incomplete = [name for (name, g) in zip(silos, own_g) if n_rows[name] < length(complete) || (g > 0 && !(name in has_own))]
    return (differences = differences, silos = silos, own_g = own_g, incomplete = incomplete, dates = dates)
end


###########################################################################################
# Section 3: ATT(r,t), subaggregate ATTs and the aggregate ATT                            #
###########################################################################################

function estimate_att_rt(differences, weigh_controls, hc, policies)

    # The ATT(r,t) of every treated silo and period, with the standard error and p-value of the coefficient on treatment in a
    # regression of the differences of the treated silo and of its controls on an intercept and treatment
    att_rt = sort(differences[differences.treat .== 1, :], [:silo, :g, :t])
    controls = Dict{Tuple{Int, Int}, Vector{Int}}()
    for (i, row) in enumerate(eachrow(differences))
        row.treat == 0 && push!(get!(controls, (row.g, row.t), Int[]), i)
    end
    rows = map(eachrow(att_rt)) do row
        own = controls[(row.g, row.t)]
        difference = differences.diff[own]
        v = weigh_controls ? differences.n[own] : ones(length(own))
        mean_control = dot(v, difference) / sum(v)
        att, n = row.diff - mean_control, 1 + length(own)
        if n == 2
            # With one control silo there are no residuals. The standard error then comes from the variances that the two silos
            # estimated for their differences.
            se = hc == "hc1" ? two_silo_se(row.var, differences.var[only(own)]) : NaN
            return (att = att, se = se, pval = NaN, n_controls = 1)
        end
        # The treated silo is fitted exactly, so it has leverage one, and HC2, HC3 and HC4 are not defined
        variance = sum(abs2, v .* (difference .- mean_control)) / sum(v)^2
        se = hc == "hc0" ? sqrt(variance) : hc == "hc1" ? sqrt(variance * n / (n - 2)) : NaN
        return (att = att, se = se, pval = t_pvalue(att / se, n - 2), n_controls = length(own))
    end
    return hcat(select(att_rt, :silo, :g, :t, :event_time, :silo => ByRow(name -> policies[name]) => :policy),
                select(DataFrame(rows), :att, :se, :pval), DataFrame(n_t = att_rt.n_t, n_controls = getfield.(rows, :n_controls)))
end

function silo_order(name)

    # Order of silo names: names first, then numbers in numerical order
    number = tryparse(BigInt, name)
    return isnothing(number) ? (false, lowercase(name), big(0)) : (true, "", number)
end

function staggered_compute(prepared, agg, weights, hc, notyet, policies, pool, nperm, ri_kernel_cutoff, verbose, rng)

    # Everything for staggered adoption. `weights` says at which levels weights are used, `policies` gives the policy of every treated
    # silo, and `pool` is the weighting of the policies in the pooled ATT (nothing for none). Returns the estimates as matrices with the
    # columns ATT, SE, p-value, jackknife SE, jackknife p-value and RI p-value.
    weigh_controls, weigh_atts = weights in ("diff", "both"), weights in ("att", "both")
    att_rt = estimate_att_rt(prepared.differences, weigh_controls, hc, policies)
    u = weigh_atts ? att_rt.n_t : ones(nrow(att_rt))

    # The groups of ATT(r,t)'s that are averaged, in the order of the output
    keys = AGGREGATIONS[agg][1]
    members = Dict{Any, Vector{Int}}()
    for (i, row) in enumerate(eachrow(att_rt))
        push!(get!(members, (row.policy, (row[key] for key in keys)...), Int[]), i)
    end
    groups = sort(collect(Base.keys(members)); by = agg == "region" ? key -> (key[1], silo_order(key[2])) : identity)
    rows_of = [members[key] for key in groups]
    names = sort(unique(first.(groups)))
    policy_of = Int[findfirst(==(key[1]), names) for key in groups]

    # Subaggregate ATTs, and the aggregate ATT (one per policy for the policy aggregations)
    average(table, w, rows) = mean_estimate(table[rows, 1], w[rows], hc, table[rows, 2], table[rows, 3])
    sub, top = fill(NaN, length(groups), 6), fill(NaN, length(names), 6)
    att_table = Matrix(att_rt[!, [:att, :se, :pval]])
    for (i, rows) in enumerate(rows_of)
        sub[i, 1:3] .= average(att_table, u, rows)
    end
    sub_weight = weigh_atts ? [sum(att_rt.n_t[rows]) for rows in rows_of] : ones(length(groups))
    for p in eachindex(names)
        top[p, 1:3] .= average(sub, sub_weight, findall(==(p), policy_of))
    end
    omega = pooled = nothing
    if !isnothing(pool)
        omega = [policy_weight(att_rt[att_rt.policy .== name, :], pool) for name in names]
        omega = omega ./ sum(omega)
        pooled = collect(mean_estimate(top[:, 1], omega, hc, top[:, 2], top[:, 3]))
    end

    # Jackknife and randomization inference for all of these
    model = StaggeredModel(prepared, att_rt, groups, names, agg, weigh_controls, weigh_atts, notyet, policies, pool)
    pooled_jackknife = staggered_jackknife!(sub, top, model, att_rt, rows_of, policy_of, pooled)
    pooled_ri, n_used = NaN, missing
    if isempty(prepared.incomplete)
        pooled_ri, n_used = staggered_ri!(sub, top, model, pooled, nperm, ri_kernel_cutoff, verbose, rng)
    else
        @warn "Randomization inference is not possible. The following silos are missing differences that it needs: " *
              join(prepared.incomplete, ", ")
    end
    isnothing(pool) || (pooled = [pooled; pooled_jackknife...; pooled_ri])

    # The weight of every subaggregate ATT in its aggregate ATT
    share = weigh_atts ? sub_weight ./ sum_by(policy_of, sub_weight, length(names))[policy_of] : fill(NaN, length(groups))
    return (policies = names, agg = top, pooled = pooled, omega = omega, groups = groups, sub = sub, sub_weight = share, att_rt = att_rt,
            nperm = n_used)
end

function policy_weight(own::AbstractDataFrame, pool)

    # The weight of a policy in the pooled ATT, from its ATT(r,t)'s
    pool == "equal" && return 1.0
    pool == "treated_obs" && return sum(own.n_t)
    return Float64(pool == "treated_cells" ? nrow(own) : length(unique(own.silo)))
end


###########################################################################################
# Section 4: The estimates for any assignment of the treatment times                      #
#                                                                                         #
# An assignment is a row of `g`, the period from which each silo is treated (0 for never  #
# and -1 for a silo that is left out), and a row of `policy`, the number of each silo's   #
# policy. The differences do not depend on the assignment, so the estimates for all       #
# assignments come from products of matrices with one row per assignment and matrices     #
# with one row per silo.                                                                  #
###########################################################################################

struct StaggeredModel
    agg::String
    notyet::Bool
    weigh_atts::Bool
    pool::Union{String, Nothing}
    n_policies::Int
    own_g::Vector{Int}         # the period from which each silo is treated
    own_policy::Vector{Int}    # the number of its policy
    g::Vector{Int}             # treatment period and period of every cell
    t::Vector{Int}
    valid::Matrix{Float64}     # silo by cell: is there a difference?
    d::Matrix{Float64}         # the difference
    n_t::Matrix{Float64}       # the number of observations in period t
    u::Matrix{Float64}         # the weight as treated silo
    v::Matrix{Float64}         # the weight as control silo
    in_group::Matrix{Float64}  # cell by group: does the cell belong to the group?
    sub_group::Vector{Int}     # the group, policy, silo and cell of every subaggregate ATT
    sub_policy::Vector{Int}
    sub_silo::Vector{Int}
    sub_cell::Vector{Int}
    att_cell::Vector{Int}      # the cell of every ATT(r,t)
end

function StaggeredModel(prepared, att_rt, groups, names, agg, weigh_controls, weigh_atts, notyet, policies, pool)
    differences, silos, own_g = prepared.differences, prepared.silos, prepared.own_g
    cells = sort(unique(att_rt[!, [:g, :t, :event_time]]), [:g, :t])
    cell_number = Dict(cell => i for (i, cell) in enumerate(zip(cells.g, cells.t)))
    silo_number = Dict(name => i for (i, name) in enumerate(silos))

    # The differences as silo by cell matrices
    function by_cell(values)
        out = zeros(length(silos), nrow(cells))
        for (silo, g, t, value) in zip(differences.silo, differences.g, differences.t, values)
            out[silo_number[silo], cell_number[(g, t)]] = value
        end
        return out
    end
    valid = by_cell(ones(nrow(differences)))
    n_t = weigh_atts || pool == "treated_obs" ? by_cell(differences.n_t) : valid

    # The group of every cell, for the aggregations that group cells
    keys = filter(!=(:silo), AGGREGATIONS[agg][1])
    cell_keys = [Tuple(row[key] for key in keys) for row in eachrow(cells)]
    group_keys = unique(cell_keys)
    in_group = Float64[key == group for key in cell_keys, group in group_keys]

    # Policies without any estimate come after the others
    all_names = unique([names; sort(unique(values(policies)))])
    own_policy = Int[g > 0 ? findfirst(==(policies[name]), all_names) : 0 for (name, g) in zip(silos, own_g)]

    by_silo = agg in ("region", "rgt")
    return StaggeredModel(agg, notyet, weigh_atts, pool, length(names), own_g, own_policy, cells.g, cells.t, valid, by_cell(differences.diff), n_t,
                          weigh_atts ? n_t : valid, weigh_controls ? by_cell(differences.n) : valid, in_group,
                          by_silo ? Int[] : Int[findfirst(==(Base.tail(key)), group_keys) for key in groups],
                          Int[findfirst(==(key[1]), names) for key in groups], by_silo ? Int[silo_number[key[2]] for key in groups] : Int[],
                          agg == "rgt" ? Int[cell_number[(key[3], key[4])] for key in groups] : Int[],
                          Int[cell_number[cell] for cell in zip(att_rt.g, att_rt.t)])
end

function control_means(model, g)

    # For every assignment and cell, the mean of the control silos' differences, and whether there is any control silo
    weight, total = zeros(size(g, 1), length(model.t)), zeros(size(g, 1), length(model.t))
    v_d = model.v .* model.d
    for t in (model.notyet ? unique(model.t) : [typemax(Int)])
        at_t = model.notyet ? findall(==(t), model.t) : eachindex(model.t)
        is_control = Float64.((g .== 0) .| (g .> t))
        weight[:, at_t] = is_control * model.v[:, at_t]
        total[:, at_t] = is_control * v_d[:, at_t]
    end
    has_controls = weight .> 0
    return ifelse.(has_controls, total ./ weight, 0.0), Float64.(has_controls)
end

function cell_estimates(model, g, policy)

    # The estimates for every assignment, for the aggregations that group cells: subaggregate ATTs, the ATT of every policy (with one
    # policy, the aggregate ATT), and the pooled ATT across policies. Undefined estimates are NaN.
    n, n_policies = size(g, 1), model.n_policies
    means, has_controls = control_means(model, g)
    u_d = model.u .* model.d
    groups = Vector{Matrix{Float64}}(undef, n_policies)
    by_policy, pool_weight = zeros(n, n_policies), zeros(n, n_policies)
    for p in 1:n_policies
        total, weight, n_t = (zeros(n, size(model.in_group, 2)) for _ in 1:3)
        for period in unique(model.g)
            k = findall(==(period), model.g)
            treated = Float64.((g .== period) .& (policy .== p))
            controls, in_group = has_controls[:, k], model.in_group[k, :]
            cell_weight = (treated * model.u[:, k]) .* controls
            total += ((treated * u_d[:, k]) .* controls .- means[:, k] .* cell_weight) * in_group
            weight += cell_weight * in_group
            n_t += ((treated * model.n_t[:, k]) .* controls) * in_group
            if model.pool == "treated_cells"
                pool_weight[:, p] += sum((treated * model.valid[:, k]) .* controls; dims = 2)
            elseif model.pool == "treated_regions"
                pool_weight[:, p] += sum(treated .* (controls * model.valid[:, k]' .> 0); dims = 2)
            end
        end
        groups[p] = ifelse.(weight .> 0, total ./ weight, NaN)
        by_policy[:, p] = mean_of_defined(groups[p], model.weigh_atts ? n_t : ones(size(n_t)))
        model.pool == "treated_obs" && (pool_weight[:, p] = sum(n_t; dims = 2))
    end
    model.pool == "equal" && fill!(pool_weight, 1.0)
    sub = reduce(hcat, [groups[p][:, j] for (p, j) in zip(model.sub_policy, model.sub_group)])
    return sub, by_policy, isnothing(model.pool) ? nothing : mean_of_defined(by_policy, pool_weight)
end

function silo_sums(model, g, means, has_controls)

    # For every assignment and silo, the sum of the silo's ATT(r,t)'s (times their weights), of these weights, and of the numbers of
    # treated observations. They are zero for silos that the assignment does not treat.
    total, weight, n_t = (zeros(size(g)) for _ in 1:3)
    u_d = model.u .* model.d
    for period in unique(model.g)
        k = findall(==(period), model.g)
        treated, controls = g .== period, has_controls[:, k]
        weight += treated .* (controls * model.u[:, k]')
        n_t += treated .* (controls * model.n_t[:, k]')
        total += treated .* (controls * u_d[:, k]' .- means[:, k] * model.u[:, k]')
    end
    return total, weight, n_t
end

function silo_aggregate(model, g)

    # The aggregate ATT of agg = "region" or "rgt" for every assignment
    total, weight, n_t = silo_sums(model, g, control_means(model, g)...)
    model.agg == "rgt" && return vec(sum(total; dims = 2) ./ sum(weight; dims = 2))  # the mean of all ATT(r,t)'s
    return mean_of_defined(total ./ weight, model.weigh_atts ? n_t : ones(size(g)))
end

function silo_placebos(model, g, u)

    # The estimates of agg = "region" and "rgt" for every assignment. An assignment does not say which silo takes the place of which
    # treated silo. One of the silos that it gives the same treatment time is therefore picked at random (with the random numbers `u`,
    # one per assignment and treated silo), and stands in for the treated silo in all of its periods.
    means, has_controls = control_means(model, g)
    total, weight, n_t = silo_sums(model, g, means, has_controls)
    sub, sub_weight = fill(NaN, size(g, 1), length(model.sub_silo)), zeros(size(g, 1), length(model.sub_silo))
    for (j, silo) in enumerate(unique(model.sub_silo)), b in axes(g, 1)
        candidates = [r for r in axes(g, 2) if g[b, r] == model.own_g[silo] && weight[b, r] > 0]
        isempty(candidates) && continue
        pick = candidates[floor(Int, u[b, j] * length(candidates)) + 1]
        for i in findall(==(silo), model.sub_silo)
            if model.agg == "region"
                sub[b, i], sub_weight[b, i] = total[b, pick] / weight[b, pick], n_t[b, pick]
            else
                k = model.sub_cell[i]
                has_controls[b, k] > 0 && model.valid[pick, k] > 0 && (sub[b, i] = model.d[pick, k] - means[b, k])
                sub_weight[b, i] = model.n_t[pick, k]
            end
        end
    end
    aggregate = mean_of_defined(sub, model.weigh_atts ? sub_weight : ones(size(sub)))
    return sub, reshape(aggregate, :, 1), nothing
end


###########################################################################################
# Section 5: Jackknife                                                                    #
###########################################################################################

function staggered_jackknife!(sub, top, model, att_rt, rows_of, policy_of, pooled)

    # Every estimate is computed again without each of the silos in turn. Fills in the standard errors and p-values of the
    # subaggregate and of the aggregate ATTs and returns those of the pooled ATT.
    is_control = (model.valid .== 1) .& ((model.own_g .== 0) .| (model.notyet .& (model.own_g .> model.t')))

    # The numbers of treated and of control silos behind a set of ATT(r,t)'s
    n_silos(rows) = length(unique(att_rt.silo[rows])), count(any(is_control[:, model.att_cell[rows]]; dims = 2))
    enough_silos_for_jackknife(n_silos(1:nrow(att_rt))...) || return (NaN, NaN)

    # Row r leaves out silo r, as a treated and as a control silo
    g = leave_one_out(model.own_g, -1)
    if model.agg in ("region", "rgt")
        top[1, 4:5] .= jackknife_se_pval(defined(silo_aggregate(model, g)), top[1, 1])
        return (NaN, NaN)
    end
    sub_without, top_without, pooled_without = cell_estimates(model, g, leave_one_out(model.own_policy, -1))

    # A subaggregate ATT, or the ATT of a policy, needs two treated and two control silos, and an estimate without any one silo. The
    # aggregate and the pooled ATT use the silos that can be left out.
    for (i, rows) in enumerate(rows_of)
        if !any(isnan, sub_without[:, i]) && minimum(n_silos(rows)) >= 2
            sub[i, 4:5] .= jackknife_se_pval(sub_without[:, i], sub[i, 1])
        end
    end
    if !is_policy_agg(model.agg)
        top[1, 4:5] .= jackknife_se_pval(defined(top_without[:, 1]), top[1, 1])
        return (NaN, NaN)
    end
    for p in axes(top, 1)
        rows = reduce(vcat, rows_of[policy_of .== p])
        if !any(isnan, top_without[:, p]) && minimum(n_silos(rows)) >= 2
            top[p, 4:5] .= jackknife_se_pval(top_without[:, p], top[p, 1])
        end
    end
    return isnothing(pooled) ? (NaN, NaN) : jackknife_se_pval(defined(pooled_without), pooled[1])
end


###########################################################################################
# Section 6: Randomization inference                                                      #
###########################################################################################

# Assignments are evaluated in batches of this size, to limit the memory used
const BATCH_SIZE = 500

function staggered_ri!(sub, top, model, pooled, nperm, ri_kernel_cutoff, verbose, rng)

    # Every estimate is computed again for other assignments of the treatment times (and policies) to the silos. Fills in the p-values
    # of the subaggregate and of the aggregate ATTs, and returns that of the pooled ATT and the number of assignments.
    g, policy = label_assignments(model.own_g, model.own_policy, nperm, rng)
    nperm = size(g, 1)
    by_silo = model.agg in ("region", "rgt")
    u = by_silo ? uniforms(rng, nperm, length(unique(model.sub_silo))) : zeros(nperm, 0)

    # A batch also ends wherever a progress message is due
    message_at = isnothing(verbose) ? Int[] : collect(verbose:verbose:nperm)
    ends = sort(unique([BATCH_SIZE:BATCH_SIZE:nperm; message_at; nperm]))
    placebos = map(zip([1; ends[1:end - 1] .+ 1], ends)) do (first_row, last_row)
        batch = first_row:last_row
        estimates = by_silo ? silo_placebos(model, g[batch, :], u[batch, :]) : cell_estimates(model, g[batch, :], policy[batch, :])
        last_row in message_at && println("Completed $last_row of $nperm permutations")
        estimates
    end
    sub_placebos, top_placebos = reduce(vcat, getindex.(placebos, 1)), reduce(vcat, getindex.(placebos, 2))
    for i in axes(sub, 1)
        sub[i, 6] = ri_pvalue(sub_placebos[:, i], sub[i, 1], ri_kernel_cutoff)
    end
    for p in axes(top, 1)
        top[p, 6] = ri_pvalue(top_placebos[:, p], top[p, 1], ri_kernel_cutoff)
    end
    isnothing(pooled) && return NaN, nperm
    return ri_pvalue(reduce(vcat, getindex.(placebos, 3)), pooled[1], ri_kernel_cutoff), nperm
end

# Uniform random numbers, one per assignment and treated silo (a function of its own so that tests can replace them)
uniforms(rng, rows, columns) = rand(rng, rows, columns)
