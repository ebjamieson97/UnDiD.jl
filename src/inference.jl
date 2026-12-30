###########################################################################################
# inference.jl: standard errors and p-values for common and for staggered adoption        #
#                                                                                         #
#   Section 1: Means of estimates and their standard errors                               #
#   Section 2: Jackknife                                                                  #
#   Section 3: Randomization inference p-values                                           #
#   Section 4: Other assignments of the treatment times                                   #
#                                                                                         #
# The jackknife and the randomization inference recompute every estimate many times: once #
# without each silo, and once for every other assignment of the treatment times to the    #
# silos. The silos' own estimates do not depend on the assignment, so all of these are    #
# computed at once with matrix products instead of one at a time.                         #
#                                                                                         #
# Estimates that are not defined are NaN here; the results show them as missing.          #
###########################################################################################


###########################################################################################
# Section 1: Means of estimates and their standard errors                                 #
###########################################################################################

# Two-sided p-value of a t statistic. Without degrees of freedom there is none.
t_pvalue(statistic, df) = df > 0 && !isnan(statistic) ? 2 * cdf(TDist(df), -abs(statistic)) : NaN

function hc_omega(resid, h, n, k, hc)

    # The squared residuals with the adjustment of the HC estimator: for the numbers of observations n and of coefficients k (HC1)
    # or for the leverages h (HC2, HC3 and HC4)
    hc == "hc0" && return resid .^ 2
    hc == "hc1" && return resid .^ 2 .* (n / (n - k))
    power = hc == "hc2" ? 1 : hc == "hc3" ? 2 : min.(4, h ./ mean(h))
    # (a leverage of one can exceed one by rounding error)
    return resid .^ 2 ./ max.(1 .- h, 0) .^ power
end

function mean_estimate(x, w, hc, se = NaN, pval = NaN)

    # The weighted mean of estimates, with the standard error and p-value from a regression of them on a constant. The mean of a
    # single estimate keeps the estimate's own standard error `se` and p-value `pval`.
    n = length(x)
    n == 1 && return (only(x), only(se), only(pval))
    w = w ./ sum(w)
    att = dot(w, x)
    se = sqrt(sum(w .^ 2 .* hc_omega(x .- att, w, n, 1, hc)))
    return (att, se, t_pvalue(att / se, n - 1))
end

function two_silo_se(var_1, var_2)

    # The standard error of the difference between two silos' estimates from their variances. A variance of zero is not a sensible
    # estimate, so it gives NaN.
    return min(var_1, var_2) > 1e-20 * max(var_1, var_2) ? sqrt(var_1 + var_2) : NaN
end

function mean_of_defined(values, weights)

    # Row by row, the weighted mean of the values that are defined (not NaN)
    return map(axes(values, 1)) do i
        total = weight = 0.0
        for j in axes(values, 2)
            isnan(values[i, j]) && continue
            total += weights[i, j] * values[i, j]
            weight += weights[i, j]
        end
        weight > 0 ? total / weight : NaN
    end
end

defined(estimates) = filter(!isnan, estimates)


###########################################################################################
# Section 2: Jackknife                                                                    #
###########################################################################################

function jackknife_se_pval(estimates, att)

    # Cluster jackknife standard error and p-value from the estimates without each of the silos, centered at their mean (Karim,
    # Webb, Austin & Strumpf 2026, eq. 10). The p-value is that of the full-sample estimate `att`, from a t distribution with
    # n - 1 degrees of freedom.
    n = length(estimates)
    n < 2 && return (NaN, NaN)
    se = sqrt(sum(abs2, estimates .- mean(estimates)) * ((n - 1) / n))
    return (se, t_pvalue(att / se, n - 1))
end

function enough_silos_for_jackknife(n_treated, n_control)
    enough = n_treated >= 2 && n_control >= 2
    enough || @warn "At least 2 treated silos and 2 control silos are needed for the jackknife."
    return enough
end


###########################################################################################
# Section 3: Randomization inference p-values                                             #
###########################################################################################

# Estimates that differ by less than this share are equal up to rounding error
const RI_TIE_RTOL = sqrt(eps(Float64))

function ri_pvalue(placebos, att, ri_kernel_cutoff)

    # The p-value of the estimate `att`, given the estimates under other assignments. It is kernel-smoothed if fewer than
    # `ri_kernel_cutoff` assignments were used.
    smooth = 2 <= length(placebos) < ri_kernel_cutoff
    placebos = filter(isfinite, placebos)
    n = length(placebos)
    (n == 0 || !isfinite(att)) && return NaN
    att = abs(att)
    largest = maximum(abs, placebos)

    # Racine and MacKinnon (2007): smooths the indicator |placebo| >= |att|, as few assignments give only a few possible p-values.
    # It needs estimates that vary.
    if smooth && n >= 2 && std(placebos) > RI_TIE_RTOL * largest
        h = 1.575 * std(placebos) * n^(-4 / 9)
        return 1 - mean(placebo -> cdf(Normal(), (att - abs(placebo)) / h), placebos)
    end

    # MacKinnon and Webb (2020). Ties count as at least as large.
    tolerance = RI_TIE_RTOL * max(att, largest)
    return (1 + count(placebo -> abs(placebo) >= att - tolerance, placebos)) / (1 + n)
end


###########################################################################################
# Section 4: Other assignments of the treatment times                                     #
#                                                                                         #
# Assignments are the arrangements of a multiset of labels 1, 2, ... They are numbered in #
# lexicographic order from 0, so different numbers give different assignments.            #
###########################################################################################

# Whole numbers up to this one are exact in double precision
const EXACT = 2.0^53

function label_assignments(g, policy, nperm, rng)

    # Draw other assignments of the treatment times and policies to the silos. A silo's treatment time and policy move together.
    # `g` is the period from which each silo is treated and `policy` the number of its policy (both 0 for control silos). Returns
    # both as matrices, with one row per assignment. The rows are all different, and none is the actual assignment. If there are at
    # most `nperm` other assignments, all of them are returned.
    pairs = collect(zip(g, policy))
    labels = sort(unique(pairs))
    observed = Int[searchsortedfirst(labels, pair) for pair in pairs]
    counts = [count(==(j), observed) for j in eachindex(labels)]
    n_other = n_arrangements(counts) - 1
    if nperm > n_other
        n_other = Int(n_other)
        @warn "'nperm' was set to $nperm but only $n_other exist. Setting nperm to $n_other."
        nperm = n_other
    end
    nperm < 399 && @warn "'nperm' is less than 399."
    if isfinite(n_other)
        ranks = nperm == n_other ? collect(0:nperm - 1) : sample_without_replacement(rng, Int(n_other), nperm)
        # Skip the number of the actual assignment
        actual = rank_arrangement(observed, counts)
        drawn = unrank_arrangements(ranks .+ (ranks .>= actual), counts)
    else
        drawn = shuffle_arrangements(observed, nperm, rng)
    end
    return first.(labels)[drawn], last.(labels)[drawn]
end

function sample_without_replacement(rng, n, k)

    # `k` different whole numbers from 0 to n - 1 (Floyd's algorithm)
    drawn = Set{Int}()
    for j in n - k:n - 1
        i = rand(rng, 0:j)
        push!(drawn, i in drawn ? j : i)
    end
    return sort!(collect(drawn))
end

function n_arrangements(counts)

    # The number of arrangements, or infinity if it is too large for exact arithmetic in double precision
    total, position = 1.0, 0
    for count in counts, i in 1:count
        position += 1
        total * position > EXACT && return Inf
        total = total * position / i
    end
    return total * position > EXACT ? Inf : total
end

function unrank_arrangements(ranks, counts)

    # The arrangements with these numbers, one per row. Of the arrangements of what is left, the share counts[j] / sum(counts)
    # starts with label j, so blocks of that size are skipped until the number falls inside one (Knuth, The Art of Computer
    # Programming, Vol. 4A, Section 7.2.1.2).
    n_silos = sum(counts)
    arrangements = zeros(Int, length(ranks), n_silos)
    for (row, rank) in enumerate(ranks)
        left, k, total = copy(counts), Float64(rank), n_arrangements(counts)
        for position in 1:n_silos
            for j in eachindex(left)
                block = total * left[j] / (n_silos - position + 1)
                if k < block
                    arrangements[row, position] = j
                    left[j] -= 1
                    total = block
                    break
                end
                k -= block
            end
        end
    end
    return arrangements
end

function rank_arrangement(arrangement, counts)

    # The number of an arrangement in the order of unrank_arrangements()
    left, total, rank = copy(counts), n_arrangements(counts), 0.0
    for j in arrangement
        rank += total * sum(left[1:j - 1]) / sum(left)
        total *= left[j] / sum(left)
        left[j] -= 1
    end
    return round(Int, rank)
end

function shuffle_arrangements(observed, n, rng)

    # Draw `n` different arrangements by shuffling, for the case of too many arrangements to number them
    seen = Set([observed])
    drawn = zeros(Int, n, length(observed))
    row = 1
    while row <= n
        arrangement = shuffle(rng, observed)
        arrangement in seen && continue
        push!(seen, arrangement)
        drawn[row, :] = arrangement
        row += 1
    end
    return drawn
end
