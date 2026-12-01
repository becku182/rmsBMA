# Internal machinery for MC^3 (Markov Chain Monte Carlo Model Composition)
# sampling over the model space. See model_space(mc3 = TRUE).
#
# Nothing in this file is exported.

#' Key identifying a model by its inclusion vector
#' @param incl integer inclusion vector of length K
#' @return a single character string
#' @keywords internal
#' @noRd
mc3_key <- function(incl) paste0(as.integer(incl), collapse = "")

#' Estimate one model and return it as a model_space row
#'
#' Mirrors exactly what model_space() writes for a single model, so that a row
#' produced here is indistinguishable from the corresponding enumerated row.
#' The layout of the returned vector (length 3K + 6) is:
#'
#' ```
#'   1:K              inclusion indicators
#'   (K+1):(2K+1)     coefficients (constant first)
#'   (2K+2):(3K+2)    standard errors (constant first)
#'   3K+3             log marginal likelihood
#'   3K+4             R^2
#'   3K+5             degrees of freedom
#'   3K+6             dilution-prior term
#' ```
#'
#' @param y response, as a one-column matrix
#' @param x matrix of all K candidate regressors
#' @param incl inclusion vector of length K
#' @param K total number of regressors
#' @param g_none TRUE when g = "None" (plain OLS / Leamer marginal likelihood)
#' @param g_val resolved numeric value of g, ignored when g_none is TRUE
#' @param HC TRUE for heteroscedasticity-consistent standard errors
#' @return numeric vector of length 3K + 6
#' @keywords internal
#' @noRd
mc3_fit_row <- function(y, x, incl, K, g_none, g_val, HC) {

  row <- numeric(3 * K + 6)
  row[1:K] <- as.integer(incl)

  if (sum(incl) == 0L) {
    # Model with no regressors. Note that model_space() uses the g-prior
    # constant-only fit whenever g != "None", regardless of HC.
    fit <- if (g_none) fast_ols_const(y) else g_regression_fast_const(y, g_val)
    row[K + 1]     <- as.numeric(fit[1])
    row[2 * K + 2] <- as.numeric(fit[2])
  } else {
    x_ms <- subset_design(x, incl)
    fit <-
      if (g_none) {
        if (HC) fast_ols_HC(y, x_ms) else fast_ols(y, x_ms)
      } else {
        model_data <- cbind(y, x_ms)
        if (HC) g_regression_fast_HC(model_data, g = g_val)
        else    g_regression_fast(model_data, g = g_val)
      }
    row[(K + 1):(2 * K + 1)]     <- coef_to_full(fit[[1]], incl)
    row[(2 * K + 2):(3 * K + 2)] <- coef_to_full(fit[[2]], incl)
  }

  row[3 * K + 3] <- as.numeric(fit[3])   # log marginal likelihood
  row[3 * K + 4] <- as.numeric(fit[4])   # R^2
  row[3 * K + 5] <- as.numeric(fit[5])   # degrees of freedom
  row[3 * K + 6] <- as.numeric(fit[6])   # dilution term
  row
}

#' Resolve the initial model for an MC^3 chain
#'
#' Accepts the keywords "null", "random" and "full", a vector of regressor
#' indices, or a 0/1 inclusion vector of length K, and returns a 0/1 integer
#' vector of length K describing an admissible starting model.
#'
#' @param start user-supplied value of the 'start' argument
#' @param K total number of regressors
#' @param M maximum admissible model size
#' @return integer vector of length K with entries 0 or 1
#' @keywords internal
#' @noRd
mc3_start_model <- function(start, K, M) {

  if (is.null(start)) start <- "null"

  if (is.character(start)) {
    if (length(start) != 1L)
      stop("'start' must be a single keyword, a vector of regressor indices, ",
           "or a 0/1 inclusion vector of length K.")
    start <- match.arg(start, c("null", "random", "full"))
    if (identical(start, "null")) return(integer(K))
    if (identical(start, "full")) {
      incl <- integer(K)
      incl[seq_len(M)] <- 1L
      return(incl)
    }
    # "random": a model size drawn uniformly on 0..M, then that many
    # regressors drawn without replacement. Used to start independent chains
    # from unrelated points in the space.
    r <- sample.int(M + 1L, 1L) - 1L
    incl <- integer(K)
    if (r > 0L) incl[sample.int(K, r)] <- 1L
    return(incl)
  }

  if (!is.numeric(start) || anyNA(start))
    stop("'start' must be numeric and free of NA.")

  if (length(start) == K && all(start %in% c(0, 1))) {
    incl <- as.integer(start)
  } else {
    if (any(start < 1) || any(start > K) || any(start != round(start)))
      stop("'start' given as regressor indices must contain whole numbers ",
           "between 1 and K = ", K, ".")
    incl <- integer(K)
    incl[as.integer(start)] <- 1L
  }

  if (sum(incl) > M)
    stop("The starting model contains ", sum(incl), " regressors, more than ",
         "the bound M = ", M, ".")
  incl
}

#' MC^3 sampler over a model space with at most M regressors
#'
#' Metropolis-Hastings random walk over models, in the manner of
#' Madigan and York (1995). From the current model a neighbor is proposed by
#' flipping one inclusion indicator, chosen uniformly at random among the
#' moves the constraint allows.
#'
#' Under the restriction |g| <= M the neighborhood of a model of size r is
#'
#' ```
#'   r <  M : (K - r) additions + r deletions = K neighbors
#'   r == M : no additions,       M deletions = M neighbors
#' ```
#'
#' so its size is not constant and the proposal is NOT symmetric. Writing
#' q(g' | g) = 1 / |nbd(g)|, the Metropolis-Hastings ratio carries the factor
#' |nbd(g)| / |nbd(g')| and the acceptance probability is
#'
#' ```
#'   min{ 1, (p(y|g') p(g')) / (p(y|g) p(g)) * |nbd(g)| / |nbd(g')| }
#' ```
#'
#' Dropping that factor does not produce an error, it silently changes the
#' target: the uncorrected chain converges to a distribution proportional to
#' p(g | y) * |nbd(g)| rather than to p(g | y). Because boundary models (those
#' of size exactly M) have the SMALLER neighborhood, they end up
#' under-weighted by a factor of M / K, biasing inference towards smaller
#' models. When M = K every model has exactly K neighbors, the factor is 1,
#' and this reduces to the textbook symmetric random walk.
#'
#' The chain targets the posterior under a UNIFORM prior over the admissible
#' models, i.e. proportional to the marginal likelihood alone. Model priors are
#' applied afterwards in bma(), which renormalizes over the visited models.
#' The binomial model prior with EMS = K/2 is exactly uniform over models, so
#' for the default EMS the reweighting is exact.
#'
#' @param y response, as a one-column matrix
#' @param x matrix of all K candidate regressors
#' @param K total number of regressors
#' @param M maximum number of regressors allowed in a model
#' @param draws number of retained post-burn-in draws
#' @param burn number of burn-in draws, discarded
#' @param g_none TRUE when g = "None"
#' @param g_val resolved numeric value of g
#' @param HC TRUE for heteroscedasticity-consistent standard errors
#' @param start starting model, resolved by mc3_start_model()
#' @param swap proportion of proposals that are swap moves
#' @return list with the visited-model matrix and chain diagnostics
#' @keywords internal
#' @noRd
mc3_sample <- function(y, x, K, M, draws, burn, g_none, g_val, HC,
                       start = NULL, swap = 0.5) {

  if (M < 1L) stop("MC3 requires M >= 1.")

  # Number of single-flip neighbors of a model of size r under |g| <= M.
  nbd_size <- function(r) if (r < M) K else M

  # Mixed proposal kernel. A pure single-flip random walk mixes badly in a
  # reduced space: a model that already holds M regressors can only be
  # shrunk, so moving from one model of size M to another requires first
  # accepting a smaller, usually much worse, model. A proportion 'swap' of
  # the proposals therefore exchange one included regressor for one excluded
  # regressor, moving between models of the same size in a single step. A
  # swap is symmetric and needs no correction; a single flip keeps the
  # |nbd(g)|/|nbd(g')| correction that the bound requires, together with the
  # ratio of the mixture weights, which differ only at the null model and at
  # the saturated model, where no swap is possible.
  swap_ok  <- function(r) r >= 1L && r <= K - 1L
  flip_prob <- function(r) if (swap_ok(r)) 1 - swap else 1

  total  <- burn + draws
  cache  <- new.env(hash = TRUE, parent = emptyenv())  # key -> fitted row
  visits <- new.env(hash = TRUE, parent = emptyenv())  # key -> post-burn-in count

  fitted_row <- function(key, incl) {
    if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache))
    r <- mc3_fit_row(y, x, incl, K, g_none, g_val, HC)
    assign(key, r, envir = cache)
    r
  }

  # Starting model: the null model unless the user asked for another one.
  # Independent chains started from unrelated points are the standard check
  # that the sampler is not reporting a feature of where it began.
  curr      <- mc3_start_model(start, K, M)
  curr_key  <- mc3_key(curr)
  curr_r    <- sum(curr)
  curr_ll   <- fitted_row(curr_key, curr)[3 * K + 3]
  if (!is.finite(curr_ll))
    stop("MC3 could not start: the starting model has a non-finite marginal ",
         "likelihood. Supply a smaller model through 'start'.")

  start_record <- which(curr == 1L)
  n_accept  <- 0L
  size_path <- integer(total)

  for (it in seq_len(total)) {

    prop <- curr
    do_swap <- swap > 0 && swap_ok(curr_r) && stats::runif(1) < swap
    if (do_swap) {
      # Exchange one included for one excluded regressor: the model size,
      # and hence admissibility, is unchanged.
      inc <- which(curr == 1L)
      exc <- which(curr == 0L)
      prop[inc[sample.int(length(inc), 1L)]] <- 0L
      prop[exc[sample.int(length(exc), 1L)]] <- 1L
      log_hastings <- 0
      prop_r <- curr_r
    } else if (curr_r < M) {
      # Every single flip is admissible.
      j <- sample.int(K, 1L)
      prop[j] <- 1L - prop[j]
      prop_r <- sum(prop)
      log_hastings <- log(nbd_size(curr_r)) - log(nbd_size(prop_r)) +
                      log(flip_prob(prop_r)) - log(flip_prob(curr_r))
    } else {
      # At the boundary only deletions keep the model admissible.
      inc <- which(curr == 1L)
      prop[inc[sample.int(length(inc), 1L)]] <- 0L
      prop_r <- sum(prop)
      log_hastings <- log(nbd_size(curr_r)) - log(nbd_size(prop_r)) +
                      log(flip_prob(prop_r)) - log(flip_prob(curr_r))
    }
    prop_key <- mc3_key(prop)
    prop_ll  <- fitted_row(prop_key, prop)[3 * K + 3]

    # Uniform model prior, so the prior ratio is 1 and only the marginal
    # likelihood ratio and the proposal correction remain. Non-finite
    # proposals are rejected (e.g. a singular design).
    if (is.finite(prop_ll) &&
        log(stats::runif(1)) < (prop_ll - curr_ll + log_hastings)) {
      curr     <- prop
      curr_key <- prop_key
      curr_r   <- prop_r
      curr_ll  <- prop_ll
      n_accept <- n_accept + 1L
    }

    size_path[it] <- curr_r

    if (it > burn) {
      cnt <- if (exists(curr_key, envir = visits, inherits = FALSE))
        get(curr_key, envir = visits) else 0L
      assign(curr_key, cnt + 1L, envir = visits)
    }
  }

  keys   <- ls(visits)
  counts <- vapply(keys, function(k) get(k, envir = visits), numeric(1))
  rows   <- lapply(keys, function(k) get(k, envir = cache))
  ols_results <- do.call(rbind, rows)

  # Deterministic ordering: by model size, then by key. Puts the null model
  # first when it was visited, mirroring the enumerated layout.
  ord <- order(rowSums(ols_results[, 1:K, drop = FALSE]), keys)
  ols_results <- ols_results[ord, , drop = FALSE]
  counts <- counts[ord]

  # Convergence diagnostic: visit frequencies against analytic posterior mass
  # over the same visited set. These should agree closely once the chain has
  # converged; a low correlation means it has not.
  ll  <- ols_results[, 3 * K + 3]
  aw  <- exp(ll - max(ll)); aw <- aw / sum(aw)
  vf  <- counts / sum(counts)
  cor_pmp <- if (length(ll) > 2L) suppressWarnings(stats::cor(aw, vf)) else NA_real_

  list(ols_results   = ols_results,
       start_model   = start_record,
       swap          = swap,
       visits        = as.numeric(counts),
       n_models      = nrow(ols_results),
       acceptance    = n_accept / total,
       cor_pmp       = cor_pmp,
       draws         = draws,
       burn          = burn,
       mean_size     = mean(size_path[(burn + 1L):total]))
}

#' Column names for a model_space results matrix
#'
#' Kept here so that the enumerated and MC^3 paths cannot drift apart.
#'
#' @param x_names character vector of regressor names
#' @param K total number of regressors
#' @return character vector of length 3K + 6
#' @keywords internal
#' @noRd
model_space_colnames <- function(x_names, K) {
  c(x_names,
    "Coef_Const", paste0("Coef_", x_names),
    "SE_Const",   paste0("SE_",   x_names),
    "log_like", "R^2", "DF", "Dilut")
}
