# rmsBMA 0.3.0

## New features

* `model_space(mc3 = TRUE)` gains `swap`, the proportion of proposals that
  exchange one included regressor for one excluded regressor instead of adding
  or deleting a single regressor (default 0.5). A pure single-flip random walk
  mixes badly in a reduced model space, because a model that already holds `M`
  regressors can only be shrunk, so travelling from one model of size `M` to
  another requires first accepting a smaller and usually much worse model.
  Swap moves are symmetric and so need no Hastings correction; single flips
  keep the neighbourhood correction the bound requires, together with the
  ratio of the mixture weights, which differ only at the null and saturated
  models where no swap is possible. On `Trade_data` with `M = 5` and 50,000
  draws the largest deviation of a posterior inclusion probability from its
  exact value falls from 0.030 to 0.005. `swap = 0` recovers the previous
  single-flip sampler.

* `model_space(mc3 = TRUE)` gains `start`, the model the chain begins from:
  `"null"` (the default and the previous behaviour), `"random"`, `"full"`, a
  vector of regressor indices, or a 0/1 inclusion vector. Running several
  chains from different starting models is the standard check that the
  reported posterior does not depend on where the chain began. The starting
  model is recorded in the chain diagnostics.

## Bug fixes

* `best_models()` failed with `best = 1` ("length of 'dimnames' [1] not equal
  to array extent"), because single-row subsets of the ranked model table were
  dropped to vectors.

* `bma()` failed on a model space containing exactly one model, which an MC^3
  chain can return when the posterior is very concentrated.

* The "Prior model size" column of the model size table returned by `bma()`
  reported the nominal expected model size `EMS` even when `M < K`. The model
  prior is renormalised over the admissible models only, so for a reduced
  space its mean is smaller than `EMS`, and the figure drawn by
  `model_sizes()` already showed the renormalised prior. The column now
  reports the prior mean model size actually implied by the prior in use. For
  a full space with no dilution the value is unchanged, and equals `EMS`.

* The combined panel titles produced by `model_sizes()` now state the bound
  `M` alongside `EMS`, so a figure drawn for a reduced space cannot be
  mistaken for one drawn for the full space.

* The list returned by `bma()` named its first two elements identically, both
  "Table with the binomial model prior results". The second element holds the
  binomial-beta results and is now named accordingly. Only the name changes;
  the contents were always correct.

# rmsBMA 0.2.0

## New features

* `model_space()` gains `mc3`, `draws` and `burn`. With `mc3 = TRUE` the model
  space is explored by MC^3 sampling (Madigan and York, 1995) instead of
  exhaustive enumeration, which makes a large number of regressors feasible:
  enumeration means fitting `2^K` models, already 131,072 at `K = 17`. Reduced
  model spaces are supported, with the proposal correction the size constraint
  requires. The chain reports its acceptance rate, the number of distinct
  models visited and a convergence diagnostic, and warns when the diagnostic
  falls below 0.99 or when the chain has barely moved.

* Extreme Bounds Analysis is withheld for a sampled model space. Extreme bounds
  are the smallest and largest coefficient estimates across all models, and a
  sampler does not visit the extremes of a distribution it is exploring by
  posterior mass, so bounds from a visited subset are systematically too
  narrow. Element 3 of the `bma` object is `NULL` and a message explains why.

* `print`, `summary` and `coef` methods for the `model_space` and `bma`
  objects. `summary()` on a `bma` object gives the coefficient table ordered by
  posterior inclusion probability, for either model prior; `coef()` returns the
  posterior means as a named vector, optionally conditional on inclusion.

* `model_sizes()` and `model_pmp()` gain `type`, selecting between the existing
  line display and a histogram.

## Bug fixes

* The estimators no longer depend on the BLAS for their treatment of a
  perfectly fitting model. With a constant dependent variable the residual sum
  of squares is zero in exact arithmetic, but whether it came out as exactly
  zero or as a rounding-level residual decided whether the log marginal
  likelihood was `Inf` or a large finite number. Rounding-level sums of squares
  are now snapped to zero, so the degenerate case behaves identically on any
  BLAS. Reported by CRAN's BLIS check machine.

* The same guard removes a cancellation in the g-prior estimators. The centered
  sum of squares was computed as a difference of two nearly equal numbers and
  could come out slightly negative, which would have produced a `NaN` log
  marginal likelihood and propagated silently into the posterior model
  probabilities.

* `coef_hist()`, `model_pmp()`, `model_sizes()` and `posterior_dens()` now have
  `\usage` sections in their help files. A `utils::globalVariables()` call
  between the roxygen block and the function had attached the block to that
  call, so no usage could be derived. Reported as a NOTE by CRAN's r-devel
  check machines.

* `model_pmp()` misspelled "ranking" on the x axis of two of its three
  graphs, and reported the wrong quantity when `top`
  exceeded the size of the model space.

## Other

* An enumerated `model_space` object now always carries a sixth element,
  `info`, recording how the space was built. Elements 1 to 5 are unchanged.
  The `bma` object gains a sixteenth element holding the chain diagnostics,
  `NULL` for an enumerated model space.

* Results obtained from an enumerated model space are unchanged from 0.1.2.

# rmsBMA 0.1.2

* First CRAN release.
