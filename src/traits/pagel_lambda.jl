Base.@kwdef struct PagelLambdaResult
    success::Bool = false
    lambda::Float64 = NaN
    loglik::Float64 = -Inf
    aic::Float64 = Inf
    sigma2::Float64 = NaN
    n::Int = 0
    converged::Bool = false
    iterations::Int = 0
    f_calls::Int = 0
    ci_lower::Float64 = NaN
    ci_upper::Float64 = NaN
    lr_stat::Float64 = NaN
    p_value::Float64 = NaN
    fit::Any = nothing
end

function _pagel_lambda_upper(tree::CompactTree)
    upper = Inf
    @inbounds for edge in eachindex(tree.edge_length)
        tree.is_tip[tree.child_of_edge[edge]] || continue
        height = tree.dist_from_root[tree.parent_of_edge[edge]]
        height > 0.0 || continue
        # Each terminal variance must remain nonnegative.
        upper = min(upper, 1.0 + tree.edge_length[edge] / height, floatmax(Float64))
    end
    return upper
end

function _pagel_gls!(work::_PICWorkspace, edge_v::Vector{Float64}, tree::CompactTree,
    trait::AbstractVector{Float64}, lambda::Float64, upper::Float64)
    at_upper = lambda == upper && upper > 1.0
    @inbounds for edge in eachindex(edge_v)
        child = tree.child_of_edge[edge]
        length = tree.edge_length[edge]
        if tree.is_tip[child]
            height = tree.dist_from_root[tree.parent_of_edge[edge]]
            # Evaluate the limiting edges at zero even if the bound rounded down.
            edge_v[edge] = if at_upper && height > 0.0 && 1.0 + length / height == upper
                0.0
            else
                max(0.0, fma(1.0 - lambda, height, length))
            end
        else
            edge_v[edge] = lambda * length
        end
    end
    invalid = (loglik = -Inf, sigma2 = NaN)
    _pic_geometry!(work, tree, edge_v) || return invalid
    root_variance = work.variance[tree.root]
    root_variance > 0.0 || return invalid

    # The GLS root estimate is independent of the contrasts. Profiling the
    # intercept removes its residual, while its variance stays in logdet.
    rss = sum(abs2, _pic_values!(work, tree, trait))
    sigma2 = rss / tree.ntips
    isfinite(sigma2) && sigma2 > 0.0 || return invalid
    logdet = sum(log, work.distances) + log(root_variance)
    loglik = -0.5 * (tree.ntips * (log(2pi) + log(sigma2) + 1.0) + logdet)
    return (loglik = loglik, sigma2 = sigma2)
end

function _pagel_lambda_ci_bound(loglik, mle, threshold, grid, boundary)
    inside = mle
    for point in grid
        if loglik(point) >= threshold
            inside = point
            continue
        end
        outside = point
        while true
            middle = inside + (outside - inside) / 2
            (middle == inside || middle == outside) && return inside
            value = loglik(middle)
            abs(value - threshold) <= 1e-8 && return middle
            if value >= threshold
                inside = middle
            else
                outside = middle
            end
        end
    end
    return boundary
end

"""
    pagel_lambda(tree, trait; root_model=:random, max_iterations=200,
                 rel_tol=1e-8, profile_points=101)

Fit Pagel's lambda to one continuous trait in tree-tip order. The search
starts at zero and extends to the largest lambda with nonnegative transformed
branch lengths. It can exceed one.
The tree must be bifurcating and ultrametric, with finite nonnegative branch
lengths and positive tip heights. The Gaussian likelihood estimates a GLS
intercept and residual variance. Both accepted `root_model` names use that
intercept model. The profile interval uses a log-likelihood drop of 1.92.
"""
function pagel_lambda(tree::CompactTree, y::AbstractVector{<:Real};
    root_model::Symbol = :random, max_iterations::Integer = 200, rel_tol::Float64 = 1e-8,
    profile_points::Integer = 101)
    root_model in (:random, :fixed) || throw(ArgumentError("root_model must be :random or :fixed"))
    profile_points >= 3 || throw(ArgumentError("profile_points must be at least 3"))
    values = _validate_univariate_trait(tree, y)
    _validate_binary_tree(tree)
    tree.ntips >= 2 || return PagelLambdaResult(n = tree.ntips)
    all(x -> isfinite(x) && x >= 0.0, tree.edge_length) ||
        throw(ArgumentError("Pagel lambda requires finite nonnegative branch lengths"))
    _validate_ultrametric_tree(tree)
    all(tip -> tree.dist_from_root[tip] > 0.0, tree.tip_ids) ||
        throw(ArgumentError("Pagel lambda requires positive tip heights"))
    centered = values .- first(values)
    all(iszero, centered) && return PagelLambdaResult(n = tree.ntips)

    work = _PICWorkspace(tree)
    edge_v = similar(tree.edge_length)
    upper = _pagel_lambda_upper(tree)
    evaluate(lambda) = _pagel_gls!(work, edge_v, tree, centered, lambda, upper)
    loglik(lambda) = evaluate(lambda).loglik
    fit0 = evaluate(0.0)
    if isfinite(upper)
        # Measure search tolerance from the potentially singular upper bound.
        result = Optim.optimize(gap -> -loglik(upper - gap), 0.0, upper, Optim.Brent();
            iterations = max_iterations, rel_tol = rel_tol)
        lambda = upper - Optim.minimizer(result)
        fit = evaluate(lambda)
        fit_upper = evaluate(upper)
        if fit0.loglik >= fit.loglik
            lambda, fit = 0.0, fit0
        end
        if fit_upper.loglik > fit.loglik
            lambda, fit = upper, fit_upper
        end
        converged = Optim.converged(result)
        iterations = Optim.iterations(result)
        f_calls = Optim.f_calls(result)
    else
        # Without shared path length the likelihood is constant in lambda.
        lambda, fit = 0.0, fit0
        converged, iterations, f_calls = true, 0, 1
    end
    isfinite(fit.loglik) || return PagelLambdaResult(; n = tree.ntips,
        converged, iterations, f_calls)

    ci_lower, ci_upper = 0.0, upper
    if isfinite(upper)
        grid = range(0.0, upper; length = Int(profile_points))
        left = searchsortedfirst(grid, lambda) - 1
        right = searchsortedlast(grid, lambda) + 1
        threshold = fit.loglik - 1.92
        ci_lower = _pagel_lambda_ci_bound(loglik, lambda, threshold, Iterators.reverse(view(grid, 1:left)), 0.0)
        ci_upper = _pagel_lambda_ci_bound(loglik, lambda, threshold, view(grid, right:length(grid)), upper)
    end
    lr_stat = max(0.0, 2.0 * (fit.loglik - fit0.loglik))
    p_value = isfinite(lr_stat) ? ccdf(Chisq(1), lr_stat) : NaN
    aic = compute_aic(fit.loglik, 3)
    return PagelLambdaResult(
        success = true,
        lambda = lambda,
        loglik = fit.loglik,
        aic = aic,
        sigma2 = fit.sigma2,
        n = tree.ntips,
        converged = converged,
        iterations = iterations,
        f_calls = f_calls,
        ci_lower = ci_lower,
        ci_upper = ci_upper,
        lr_stat = lr_stat,
        p_value = p_value,
        fit = (model = :lambda, lambda = lambda, sigma2 = fit.sigma2, loglik = fit.loglik, aic = aic),
    )
end

function pagel_lambda(tree::CompactTree, data::AbstractDataFrame, trait_col; taxon_col::Union{Nothing, Symbol, AbstractString} = nothing, kwargs...)
    df = DataFrames.DataFrame(data)
    trait_sym = Symbol(trait_col)
    hasproperty(df, trait_sym) || throw(ArgumentError("data does not contain trait column `$trait_sym`"))
    if taxon_col === nothing
        DataFrames.nrow(df) == tree.ntips || throw(ArgumentError("data must have one row per tree tip when taxon_col is omitted"))
        y = Float64.(df[!, trait_sym])
        return pagel_lambda(tree, y; kwargs...)
    end
    aligned = align_traits_to_tree(tree, df; taxon_col = taxon_col, trait_cols = trait_sym)
    return pagel_lambda(tree, aligned; kwargs...)
end

function summary_pagel_lambda(res::PagelLambdaResult)
    return (
        success = res.success,
        lambda = res.lambda,
        logLik = res.loglik,
        AIC = res.aic,
        sigma2 = res.sigma2,
        n = res.n,
        converged = res.converged,
        iterations = res.iterations,
        f_calls = res.f_calls,
        ci_lower = res.ci_lower,
        ci_upper = res.ci_upper,
        lr_stat = res.lr_stat,
        p_value = res.p_value,
    )
end
