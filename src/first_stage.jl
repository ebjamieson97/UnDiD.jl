###########################################################################################
# first_stage.jl: what every silo estimates from its own data                             #
#                                                                                         #
# With covariates, the slopes are estimated from outcomes and covariates in deviations    #
# from their period means (the Frisch-Waugh-Lovell theorem). There are two                #
# implementations:                                                                        #
#   "region"   one set of slopes for all periods. The silo's estimates are its time       #
#              effects lambda_{r,t}, the covariate-adjusted mean outcome of every period  #
#              (Karim, Webb, Austin & Strumpf 2026, eq. 40).                              #
#   "blended"  one set of slopes for every pair of periods that is compared. The silo's   #
#              estimates are the differences between these pairs.                         #
###########################################################################################

# A covariate is dropped as collinear if the covariates before it explain all of it but this share of its norm
const COLLINEARITY_RTOL = 1e-7

# The data of a silo, arranged by period
struct PeriodData
    rows::Vector{Vector{Int}}   # the numbers of the observations of every period
    n::Vector{Int}              # the numbers of observations
    y_mean::Vector{Float64}     # the mean of the outcome in every period
    x_mean::Matrix{Float64}     # the means of the covariates (periods by covariates)
    y_dev::Vector{Float64}      # the outcome in deviations from the period means
    x_dev::Matrix{Float64}      # the covariates in deviations from the period means
end

function demean_by_period(y, x, period, n_periods)

    # Numbers of observations and means by period, and the variables in deviations from them
    rows = [Int[] for _ in 1:n_periods]
    for (i, t) in enumerate(period)
        push!(rows[t], i)
    end
    values = [y x]
    means = fill(NaN, n_periods, size(values, 2))
    deviations = zeros(size(values))
    for j in axes(values, 2), t in findall(!isempty, rows)
        cell = values[rows[t], j]
        means[t, j] = mean(cell)
        # A variable that is constant within a period has deviations of exactly zero. Rounding could otherwise leave noise that
        # passes for variation.
        allequal(cell) || (deviations[rows[t], j] = cell .- means[t, j])
    end
    return PeriodData(rows, length.(rows), means[:, 1], means[:, 2:end], deviations[:, 1], deviations[:, 2:end])
end

without_covariates(data) = PeriodData(data.rows, data.n, data.y_mean, data.x_mean[:, 1:0], data.y_dev, data.x_dev[:, 1:0])

function orthogonalize(x)

    # Decide which covariates to keep, going through the columns of `x` in order, and orthogonalize these (Gram-Schmidt). A
    # column of zeros (a covariate that does not vary within periods) is dropped as well, but is not reported as collinear.
    n, p = size(x)
    kept, collinear = Int[], Int[]
    q, r = zeros(n, p), zeros(p, p)
    for j in 1:p
        column = x[:, j]
        size_before = norm(column)
        size_before == 0 && continue
        k = length(kept)
        basis = view(q, :, 1:k)
        # Twice, which keeps nearly collinear columns accurate
        for _ in 1:2
            coefficients = basis' * column
            column .-= basis * coefficients
            r[1:k, j] .+= coefficients
        end
        remainder = norm(column)
        if remainder > COLLINEARITY_RTOL * size_before
            q[:, k + 1] = column ./ remainder
            r[k + 1, j] = remainder
            push!(kept, j)
        else
            push!(collinear, j)
        end
    end
    k = length(kept)
    return (kept = kept, collinear = collinear, q = q[:, 1:k], r = UpperTriangular(r[1:k, kept]))
end

function time_effects(data)

    # The time effects lambda_t of the silo ("region"): the coefficients on the period indicators in a regression of the outcome
    # on them and the covariates. Also returns the covariates that were dropped as collinear.
    fit = orthogonalize(data.x_dev)
    isempty(fit.kept) && return copy(data.y_mean), fit.collinear
    gamma = fit.r \ (fit.q' * data.y_dev)
    return data.y_mean - data.x_mean[:, fit.kept] * gamma, fit.collinear
end

function two_period_difference(data, pre, post)

    # The difference in the mean outcome between two periods, adjusted for the covariates ("blended"). It is the coefficient on
    # an indicator for `post` in a regression with an intercept and the covariates on the observations of the two periods. Also
    # returns its HC1 variance and the covariates that were dropped as collinear.
    rows = [data.rows[pre]; data.rows[post]]
    fit = orthogonalize(data.x_dev[rows, :])

    # The difference is a sum of a_i y_i over the observations i, which gives its variance
    a = [fill(-1 / data.n[pre], data.n[pre]); fill(1 / data.n[post], data.n[post])]
    estimate = data.y_mean[post] - data.y_mean[pre]
    resid = data.y_dev[rows]
    if !isempty(fit.kept)
        b = fit.r' \ (data.x_mean[post, fit.kept] - data.x_mean[pre, fit.kept])
        q_y = fit.q' * resid
        a -= fit.q * b
        estimate -= dot(b, q_y)
        resid -= fit.q * q_y
    end
    n, k = length(rows), 2 + length(fit.kept)
    variance = n > k ? sum(abs2, a .* resid) * n / (n - k) : NaN
    return (estimate = estimate, variance = variance, collinear = fit.collinear)
end

function warn_collinear(names, places, implementation)

    # One warning naming the covariates that were dropped as collinear. `places` has one vector per covariate, saying in which
    # regressions it was dropped ([""] if there is only one regression).
    texts = String[]
    for (name, dropped_in) in zip(names, places)
        isempty(dropped_in) && continue
        more = length(dropped_in) > 3 ? " and $(length(dropped_in) - 3) more" : ""
        push!(texts, dropped_in == [""] ? name : "$name ($(join(first(dropped_in, 3), ", "))$more)")
    end
    isempty(texts) && return
    @warn "Collinear covariates were dropped for implementation \"$implementation\": $(join(texts, "; ")). Which of them is dropped depends " *
          "on the order in which the covariates are listed, and the estimates can depend on that choice."
end
