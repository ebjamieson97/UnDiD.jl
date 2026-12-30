###########################################################################################
# common_adoption.jl: stage three under common adoption                                   #
#                                                                                         #
#   Section 1: The silos' time effects                                                    #
#   Section 2: The regression                                                             #
#   Section 3: All estimates                                                              #
#   Section 4: Jackknife and randomization inference                                      #
#                                                                                         #
# Every silo exports its estimated time effects lambda_{r,t} and the number of            #
# observations behind each of them (in trends_data_{silo_name}.csv). The ATT is beta in   #
# one regression of these estimates on silo effects, time effects and the treatment       #
# indicator D_{r,t} = 1(r is treated, t >= treatment time):                               #
#   lambda_{r,t} = alpha_r + delta_t + beta * D_{r,t} + u_{r,t}                           #
# (Karim, Webb, Austin & Strumpf 2026, Section 5.1, eq. 42), weighted by the number of    #
# observations of each silo and period (eq. 41) unless weights = "none".                  #
###########################################################################################

# beta is not identified if the effects explain all of the treatment indicator but this share
const IDENTIFICATION_RTOL = 1e-11


###########################################################################################
# Section 1: The silos' time effects                                                      #
###########################################################################################

# One entry per silo and period in the first six fields, and one per silo in the others
struct Cells
    silo::Vector{Int}         # the number of the silo in `silos`
    time::Vector{Int}         # the number of the period
    y::Vector{Float64}        # the time effect
    w::Vector{Float64}        # its weight
    n::Vector{Float64}        # the number of observations
    post::Vector{Bool}        # is it a treated period?
    silos::Vector{String}     # the names of the silos
    policy::Vector{String}    # the policy of every silo ("" for control silos)
    var::Vector{Float64}      # the variance of every silo's difference between two periods
end

is_treated(cells::Cells) = cells.policy .!= ""

function select_cells(cells, keep)

    # The cells for which `keep` is true, with the silos and periods numbered again
    silos, times = sort(unique(cells.silo[keep])), sort(unique(cells.time[keep]))
    return Cells(searchsortedfirst.(Ref(silos), cells.silo[keep]), searchsortedfirst.(Ref(times), cells.time[keep]), cells.y[keep],
                 cells.w[keep], cells.n[keep], cells.post[keep], cells.silos[silos], cells.policy[silos], cells.var[silos])
end

function common_adoption_cells(trends, weights, policies)

    # The silos' time effects. `policies` gives the policy of every treated silo. Treated silos are left out if they are not
    # observed both before and after treatment.
    silos = unique(trends.silo_name)
    first_row = [findfirst(==(name), trends.silo_name) for name in silos]
    treated = .!ismissing.(trends.treatment_date[first_row])
    if all(treated) || !any(treated)
        error("Found $(count(!, treated)) untreated silos and $(count(treated)) treated silos. Unable to compute the aggregate ATT.")
    end
    number = Dict(name => i for (i, name) in enumerate(silos))
    treatment_date = first(skipmissing(trends.treatment_date))
    cells = Cells([number[name] for name in trends.silo_name], trends.period, trends.y, weights == "none" ? ones(nrow(trends)) : trends.n,
                  trends.n, trends.time .>= treatment_date, silos, [treated[i] ? policies[name] : "" for (i, name) in enumerate(silos)],
                  trends.var[first_row])
    undefined = "Unable to compute the aggregate ATT from the available periods."

    # Silos without observations in some period have no estimate for it
    empty = isnan.(cells.y) .| .!(cells.w .> 0)
    if any(empty)
        labels = ["$(silos[r]) ($time)" for (r, time) in zip(cells.silo[empty], trends.time_label[empty])]
        @warn "No estimate or number of observations for the following silos and periods, which are left out: $(join(labels, ", "))"
        all(empty) && error(undefined)
        cells = select_cells(cells, .!empty)
    end
    drop = is_treated(cells) .& .!observed_on_both_sides(cells)
    if any(drop)
        @warn "The following treated silos are not observed both before and after treatment. They are left out of the analysis: " *
              join(cells.silos[drop], ", ")
        all(drop) && error(undefined)
        cells = select_cells(cells, .!drop[cells.silo])
    end
    any(is_treated(cells)) || error(undefined)
    return cells
end

function sum_by(group, values, n_groups)
    sums = zeros(n_groups)
    for (i, value) in zip(group, values)
        sums[i] += value
    end
    return sums
end

function observed_on_both_sides(cells)

    # Is a silo observed both before and after treatment?
    n_post = sum_by(cells.silo, cells.post, length(cells.silos))
    return 0 .< n_post .< sum_by(cells.silo, one.(cells.silo), length(cells.silos))
end


###########################################################################################
# Section 2: The regression                                                               #
###########################################################################################

# Weighted projection on silo and time effects. Those of the dimension with more levels (`group`) are removed by taking deviations
# from weighted means. This leaves a regression on dummies for the other dimension, for which `q` is an orthonormal basis.
struct TwoWayEffects
    group::Vector{Int}
    w::Vector{Float64}
    group_weight::Vector{Float64}
    q::Matrix{Float64}
    leverage::Vector{Float64}
    n_effects::Int
end

function TwoWayEffects(cells::Cells)
    group, other = maximum(cells.time) > length(cells.silos) ? (cells.time, cells.silo) : (cells.silo, cells.time)
    group_weight = sum_by(group, cells.w, maximum(group))
    dummies = Float64.(other .== (1:maximum(other))')
    columns = deviations(dummies, group, cells.w, group_weight)
    # A level that is alone in all of its groups has no variation left
    columns = columns[:, vec(sqrt.(sum(abs2, columns; dims = 1))) .> 1e-7 .* sqrt.(dummies' * cells.w)]
    decomposition = svd(columns)
    q = decomposition.U[:, decomposition.S .> 1e-7 * maximum(decomposition.S; init = 0.0)]
    leverage = cells.w ./ group_weight[group] .+ vec(sum(abs2, q; dims = 2))
    return TwoWayEffects(group, cells.w, group_weight, q, leverage, length(group_weight) + size(q, 2))
end

function deviations(v, group, w, group_weight)

    # The columns of `v` in deviations from their weighted group means, times the square roots of the weights
    means = reduce(hcat, [sum_by(group, w .* column, length(group_weight)) ./ group_weight for column in eachcol(v)])
    return sqrt.(w) .* (v .- means[group, :])
end

function residuals(effects::TwoWayEffects, v)

    # What the effects leave unexplained of every column of `v`, times the square roots of the weights
    v = deviations(v, effects.group, effects.w, effects.group_weight)
    return v - effects.q * (effects.q' * v)
end

function common_adoption_regression(cells, hc)

    # beta, its standard error and its p-value
    treated = is_treated(cells)
    (all(treated) || !any(treated)) && return (NaN, NaN, NaN)
    effects = TwoWayEffects(cells)
    d = Float64.(treated[cells.silo] .& cells.post)
    d_resid, y_resid = eachcol(residuals(effects, [d cells.y]))
    ss_d = sum(abs2, d_resid)
    ss_d <= IDENTIFICATION_RTOL * dot(cells.w, d) && return (NaN, NaN, NaN)
    beta = dot(d_resid, y_resid) / ss_d

    # The element of the HC sandwich that belongs to beta
    n, k = length(cells.y), effects.n_effects + 1
    n <= k && return (beta, NaN, NaN)
    h = effects.leverage .+ d_resid .^ 2 ./ ss_d
    omega = hc_omega(y_resid .- beta .* d_resid, h, n, k, hc)
    if hc in ("hc2", "hc3", "hc4")
        omega[h .> 1 - 1e-10] .= NaN  # undefined for an observation of leverage one
    end
    se = sqrt(sum(d_resid .^ 2 .* omega)) / ss_d
    return (beta, se, t_pvalue(beta / se, n - k))
end


###########################################################################################
# Section 3: All estimates                                                                #
###########################################################################################

function common_adoption_compute(cells, by_policy, pool, nperm, hc, ri_kernel_cutoff, rng)

    # The aggregate ATT or, with `by_policy`, the ATT of every policy, from the regression on the silos with that policy and the
    # control silos. `pool` is the weighting of the policies in the pooled ATT (nothing for none). Returns the estimates as matrices
    # with the columns ATT, SE, p-value, jackknife SE, jackknife p-value and RI p-value, and one row per policy.
    names = sort(unique(cells.policy[is_treated(cells)]))
    policy = Int[name == "" ? 0 : findfirst(==(name), names) for name in cells.policy]
    estimates = fill(NaN, length(names), 6)
    for p in eachindex(names)
        own = select_cells(cells, in((0, p)).(policy[cells.silo]))
        att, se, pval = common_adoption_regression(own, hc)
        # With two silos and two periods the regression fits perfectly, so the standard error comes from the variances of the two
        # silos' differences
        if length(own.y) == 4 && length(own.silos) == 2 && maximum(cells.time) == 2 && hc == "hc1" && !isnan(att)
            se = two_silo_se(own.var...)
        end
        estimates[p, 1:3] .= (att, se, pval)
    end
    att = estimates[:, 1]
    all(isnan, att) && error("Unable to compute the aggregate ATT from the available periods.")

    # The pooled ATT across policies
    products = SiloProducts(cells)
    omega = pooled = nothing
    if !isnothing(pool)
        omega = [policy_weight(products, policy .== p, pool) for p in eachindex(names)]
        omega = omega ./ sum(omega)
        known = .!isnan.(att)
        pooled = collect(mean_estimate(att[known], omega[known], hc, estimates[known, 2], estimates[known, 3]))
    end

    pooled_jackknife = common_adoption_jackknife!(estimates, products, policy, by_policy, pool, pooled)
    placebos, pooled_placebos, n_used = common_adoption_ri(cells, products, policy, pool, nperm, rng)
    pooled_ri = NaN
    if !isnothing(placebos)
        estimates[:, 6] = [ri_pvalue(placebos[:, p], att[p], ri_kernel_cutoff) for p in eachindex(names)]
        isnothing(pool) || (pooled_ri = ri_pvalue(pooled_placebos, pooled[1], ri_kernel_cutoff))
    end
    isnothing(pool) || (pooled = [pooled; pooled_jackknife...; pooled_ri])
    return (policies = names, agg = estimates, pooled = pooled, omega = omega, nperm = n_used)
end


###########################################################################################
# Section 4: Jackknife and randomization inference                                        #
###########################################################################################

# What every silo adds to the sums of squares and products behind beta. After taking deviations from the silo means, the regression
# on time effects and treatment depends on such sums over the silos only, so any set of silos, and any assignment of treatment to
# them, amounts to adding up these parts. Every silo's part is computed as if the silo were treated.
struct SiloProducts
    n_periods::Int
    parts::Matrix{Float64}          # one column per silo: the products of the time dummies, the treated periods and y
    weight::Vector{Float64}         # the weight of the treated periods of every silo
    treated_obs::Vector{Float64}    # their number of observations
    treated_cells::Vector{Float64}  # their number
end

function SiloProducts(cells::Cells)
    n_silos, n_periods = length(cells.silos), maximum(cells.time)
    z = [cells.time .== (1:n_periods)' cells.post cells.y]
    parts = zeros(size(z, 2)^2, n_silos)
    for r in 1:n_silos
        own = findall(==(r), cells.silo)
        w = cells.w[own]
        dev = sqrt.(w) .* (z[own, :] .- (w' * z[own, :]) ./ sum(w))
        parts[:, r] = vec(dev' * dev)
    end
    return SiloProducts(n_periods, parts, sum_by(cells.silo, cells.w .* cells.post, n_silos),
                        sum_by(cells.silo, cells.n .* cells.post, n_silos), sum_by(cells.silo, cells.post, n_silos))
end

function policy_weight(products, treated, pool)

    # The weight of a policy in the pooled ATT, given which silos are treated with it
    pool == "equal" && return 1.0
    pool == "treated_obs" && return dot(treated, products.treated_obs)
    pool == "treated_cells" && return dot(treated, products.treated_cells)
    return Float64(count(treated .& (products.treated_cells .> 0)))
end

function beta(products, treated, control)

    # beta for one assignment: which silos are used as treated and as control silos
    (any(treated) && any(control)) || return NaN
    T = products.n_periods
    d, y = T + 1, T + 2
    own = reshape(products.parts * treated, T + 2, T + 2)
    used = own + reshape(products.parts * control, T + 2, T + 2)
    # The time effects are collinear, as the silo means are taken out
    values, vectors = eigen(Symmetric(used[1:T, 1:T]))
    keep = values .> 1e-10 * maximum(values)
    effect_of_d = vectors[:, keep] * ((vectors[:, keep]' * own[1:T, d]) ./ values[keep])
    ss_d = own[d, d] - dot(own[1:T, d], effect_of_d)
    ss_d > IDENTIFICATION_RTOL * dot(treated, products.weight) || return NaN
    return (own[d, y] - dot(used[1:T, y], effect_of_d)) / ss_d
end

function policy_betas(products, policy, n_policies, pool)

    # The ATT of every policy, and the pooled ATT, for every assignment (row of `policy`: the number of every silo's policy, 0 for
    # control silos and -1 for silos that are left out)
    estimates = [beta(products, row .== p, row .== 0) for row in eachrow(policy), p in 1:n_policies]
    isnothing(pool) && return estimates, nothing
    omega = [policy_weight(products, row .== p, pool) for row in eachrow(policy), p in 1:n_policies]
    return estimates, mean_of_defined(estimates, omega)
end

# The numbers in `x` for every silo that is left out: row r has `left_out` for silo r
leave_one_out(x, left_out) = [r == s ? left_out : x[s] for r in eachindex(x), s in eachindex(x)]

function common_adoption_jackknife!(estimates, products, policy, by_policy, pool, pooled)

    # Cluster jackknife: every estimate without each of the silos in turn. Fills in the standard error and p-value of every policy
    # and returns those of the pooled ATT.
    enough_silos_for_jackknife(count(>(0), policy), count(==(0), policy)) || return (NaN, NaN)
    without, pooled_without = policy_betas(products, leave_one_out(policy, -1), size(estimates, 1), pool)
    for p in axes(estimates, 1)
        # The ATT of a policy needs two treated silos and an estimate without any one silo. The aggregate and the pooled ATT use the
        # silos that can be left out.
        by_policy && (count(==(p), policy) < 2 || any(isnan, without[:, p])) && continue
        estimates[p, 4:5] .= jackknife_se_pval(defined(without[:, p]), estimates[p, 1])
    end
    return isnothing(pool) ? (NaN, NaN) : jackknife_se_pval(defined(pooled_without), pooled[1])
end

function common_adoption_ri(cells, products, policy, pool, nperm, rng)

    # Randomization inference: assign treatment (and the policies) to other sets of silos, as many as were actually treated. Returns
    # the estimates of every policy, the pooled ones, and the number of assignments.
    incomplete = .!observed_on_both_sides(cells)
    if any(incomplete)
        @warn "Randomization inference is not possible. The following silos do not have estimates both before and after treatment: " *
              join(cells.silos[incomplete], ", ")
        return nothing, nothing, missing
    end
    g, assigned = label_assignments(Int.(policy .> 0), policy, nperm, rng)
    n_policies = maximum(policy)
    n_policies > 1 && return policy_betas(products, assigned, n_policies, pool)..., size(g, 1)

    # With one policy, every assignment uses all silos. The treatment indicator is the sum over the treated silos of 1(silo, post), so
    # beta for every assignment follows from the residuals of these silo-specific indicators.
    effects = TwoWayEffects(cells)
    silo_post = Float64.((cells.silo .== (1:length(cells.silos))') .& cells.post)
    e_resid, y_resid = residuals(effects, silo_post), residuals(effects, reshape(cells.y, :, 1))
    ss_d = vec(sum((g * (e_resid' * e_resid)) .* g; dims = 2))
    identified = ss_d .> IDENTIFICATION_RTOL .* (g * (silo_post' * cells.w))
    estimates = ifelse.(identified, vec(g * (e_resid' * y_resid)) ./ ss_d, NaN)
    return reshape(estimates, :, 1), estimates, size(g, 1)
end
