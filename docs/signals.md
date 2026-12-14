# Phylogenetic signals

[Documentation](README.md) · [Home](../README.md) · [简体中文](signals_zh.md)

On this page: [Lambda](#pagels-lambda) · [K and PIC](#phylogenetic-k-phylok) · [Binary-trait D](#phylogenetic-d)

Pagel's lambda, K, independent contrasts and binary-trait D. For species
assemblages rather than traits, see [NRI/NTI and community SES](null_models.md).

The examples on this page share this four-tip tree.

```julia
using EvoKits

tree = mktempdir() do dir
    path = joinpath(dir, "example.nwk")
    write_tree(path, "((A:1,B:1):1,(C:1,D:1):1);")
    read_tree(path)
end
```

## Continuous traits

### Pagel's lambda

`pagel_lambda` estimates Pagel's lambda for a continuous univariate trait under a
phylogenetic GLS model. Use a rooted, strictly bifurcating ultrametric tree
with finite nonnegative branch lengths and positive root-to-tip heights.
Provide finite trait values in tree-tip order.

```julia
trait = [1.2, 2.1, 1.8, 2.4]
lambda_result = pagel_lambda(tree, trait)
lambda_result.lambda
lambda_result.ci_lower, lambda_result.ci_upper
lambda_result.p_value
summary_pagel_lambda(lambda_result)
```

At lambda zero the covariance is diagonal. At lambda one it equals the
Brownian covariance. The search starts at zero and extends to the largest
lambda that keeps every transformed branch length nonnegative. For an
ultrametric tree, the upper bound is the tip height divided by the deepest
internal node height. The likelihood uses only positive definite covariances.
On a tree with no shared branch length, every lambda gives the same fit.
The function reports zero with the interval `[0, Inf]` in that case.

`PagelLambdaResult` contains `success`, `lambda`, `loglik`, `aic`, `sigma2`,
`n`, convergence counters, profile-likelihood interval fields
`ci_lower`/`ci_upper`, likelihood-ratio fields `lr_stat`/`p_value`, and the
underlying `fit` tuple. The profile interval uses a log-likelihood drop of
1.92 from the fitted maximum and extends to the search bound if the profile
does not cross that threshold on a side. The likelihood-ratio test compares
the fit with lambda zero. AIC counts the intercept, residual variance and
lambda. A constant trait returns `success=false`.
`summary_pagel_lambda` uses the field names `logLik` and `AIC`.

For tabular data, pass the trait column and optionally a taxon column. The
taxon column is aligned to `tree.tip_labels` before fitting:

```julia
using DataFrames

data = DataFrame(species = tree.tip_labels, body_size = trait)
lambda_result = pagel_lambda(
    tree,
    data,
    :body_size;
    taxon_col = :species,
    profile_points = 101,
)
```

`root_model` accepts `:random` and `:fixed` as names for the same GLS
intercept fit. `max_iterations` and `rel_tol` control optimization.
`profile_points` sets the grid for locating likelihood interval crossings.
Use `align_traits_to_tree(tree, table; taxon_col=:species, trait_cols=:body_size)`
to align a table by tip label. It requires one row for every tree tip, ignores
extra taxa and rejects duplicate labels. A single selected trait returns a
vector. Multiple traits return a tips-by-traits matrix with `NaN` for missing
entries, provided each row and column has an observation. Plain vectors and
matrices are validated in their supplied order and must already follow
`tree.tip_labels`.

### Phylogenetic K (PhyloK)

`phylogenetic_signal_k` computes Blomberg's K for a continuous trait using
the GLS mean. Its permutation test ranks the observed PIC variance among
tip shuffles, as in picante. The phytools test ranks the permuted K values.

```julia
using Random

k_result = phylogenetic_signal_k(
    tree,
    trait;
    permutations = 999,
    rng = MersenneTwister(20260717),
)

k_result.k
k_result.p_value
k_result.z_score
k_result.pic_variance_observed
```

The return value is a `PhyloSignalResult` containing `k`, observed/null PIC
variance summaries, `p_value`, `z_score`, reordered `trait` values, `tip_labels`,
`valid_replicates`, `permutations`, and `status`. `tip_labels` may be supplied
when the trait vector is not already in tree order:

```julia
k_result = phylogenetic_signal_k(
    tree,
    [1.8, 1.2, 2.1, 2.4];
    tip_labels = ["C", "A", "B", "D"],
    permutations = 999,
)
```

As a rule of thumb, `K approximately 1` is Brownian-like, `K > 1` indicates stronger
phylogenetic conservatism, and `K < 1` indicates weaker signal than expected
under the Brownian reference. The null p-value is a rank-based value from the
valid tip-shuffle replicates; pass an explicit `AbstractRNG` for reproducible
permutations. The default RNG is `StableRNG(20260713)`.

PhyloK currently requires finite traits and the same strictly bifurcating,
positive-branch-length tree conditions used by its PIC variance calculation.
Missing values are rejected. Set `permutations = 0` to obtain the observed
statistic without generating a null distribution.

The same trait can be used for independent contrasts and the K test.

```julia
pic = phylogenetic_contrasts(tree, trait)
signal = phylogenetic_signal_k(tree, trait; permutations = 999)
signal.k
signal.p_value
```

PIC currently requires strictly bifurcating trees with positive branch
lengths. Use `multi2di` explicitly when a multifurcating tree must be resolved;
missing trait values are rejected.

## Phylogenetic D

`phylo_d` measures phylogenetic signal in a binary trait using the
Fritz-Purvis D statistic. It compares the observed sum of nodal changes with
tip-state randomizations and Brownian-threshold simulations.

```julia
using Random

trait = [1, 1, 0, 0]  # tree.tip_labels order
d = phylo_d(tree, trait; permutations = 999, rng = MersenneTwister(42))

d.d             # D estimate; 0 is Brownian-like, 1 is random-like
d.p_random      # random-null probability
d.p_brownian    # Brownian-null probability
d.observed
d.mean_random
d.mean_brownian
```

Use a tree with finite positive branch lengths and at least two children per
internal node. The trait must contain exactly two states. Vectors accept
finite numbers, `Bool` or strings. Table columns must contain values that
can be converted to numbers. Use `phylo_d(tree, data, :trait; taxon_col=:species)`
to align table rows by tip label. Missing values are rejected.
`random_weights` supplies sampling weights for the random null in tree tip order.

`PhyloDResult` reports the fraction of randomized changes below the observed
change as `p_random` and the fraction of Brownian changes above it as
`p_brownian`. Both comparisons use strict inequalities. Set
`store_nodal_values=true` to retain the
permutation-by-node nodal value matrices; they are omitted by default to keep
large analyses memory-efficient. Compatibility properties `D`, `DEstimate`,
`Pval1`, `Pval0`, `Parameters`, `Permutations`, and `NodalVals` mirror the
original caper result names.

For clade-wise analyses, `phylo_d_subset` filters internal clades by
`min_tips`, `max_tips`, `min_nodes` and `max_nodes`. The
`PhyloDSubsetResult` contains parallel arrays such as `tip_sets`, `d` and
`raw`. A single-state clade has `NaN` statistics and `nothing` in `raw`.
