## ---------------------------------------------------------------------------
## softwarex_revision.R
##
## Reproduces every table and figure of the revised SoftwareX article
##   "rmsBMA: Bayesian model averaging over reduced model spaces"
## and of its supplementary material (manuscript SOFTX-D-26-01206).
##
## Requires rmsBMA (>= 0.3.0) and, for Section 6, BMS. Each block is
## self-contained and sets its own seed; results are written to the directory
## given by OUT below. Running everything takes about an hour on one core,
## the repeated simulations of Section 5 accounting for most of it.
##
## Section 1   M-sensitivity: timings, PIPs, posterior means, boundary mass
## Section 2   MC^3 on the full space, chains and lengths
## Section 3   MC^3 inside the reduced space; Hastings correction
## Section 3b  Burn-in sensitivity
## Section 3c  Swap moves against the single-flip kernel
## Section 4   Group dilution: identity check, example, group definitions
## Section 5   Repeated simulations, calibration, noise levels
## Section 6   Comparison with BMS; bound vs expected model size
## Section 7   Scaling of enumeration and of MC^3
## Section 8   Comparison with a full-sample BMA reference by subsampling
##             (main analysis: uninformative regressors dropped; alternative:
##             affected subsamples redrawn)
## Section 9   Figures 2 and 3 of the article
##
## Table numbers are those of the supplementary material.
##
## Krzysztof Beck, 2026. MIT licence, as the package.
## ---------------------------------------------------------------------------

suppressMessages(library(rmsBMA))
stopifnot(utils::packageVersion("rmsBMA") >= "0.3.0")

OUT <- file.path(tempdir(), "rmsBMA_revision")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
message("writing results to ", OUT)

## helpers -------------------------------------------------------------------
pip <- function(b) { v <- b[[1]][, "PIP"]; v[-1] }   # drop the constant row

sim_hd <- function(seed = 20260907, n = 20, K = 30) {
  set.seed(seed)
  X <- matrix(rnorm(n * K), n, K)
  colnames(X) <- sprintf("x%02d", seq_len(K))
  y <- 2 + X[, 1:4] %*% c(1.5, -1.2, 1.0, -0.8) + rnorm(n, sd = 0.5)
  cbind(y = y, X)
}

auc <- function(score, lab) {
  r <- rank(score); n1 <- sum(lab); n0 <- sum(!lab)
  (sum(r[lab]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}


## ===========================================================================
## Section 1. Sensitivity to the bound M: timings and PIPs
## ===========================================================================
data(Trade_data)
Ms <- c(2,3,4,5,6,7,8,9,11,13,15,17)
A1 <- list()
for (M in Ms) {
  tt <- system.time(ms <- model_space(Trade_data, M = M))[3]
  b  <- bma(ms)
  A1[[as.character(M)]] <- list(M = M, models = ms[[3]], secs = as.numeric(tt),
                                pip = pip(b), pms = b[[4]],
                                mem = as.numeric(object.size(ms)))
  cat("A1 M =", M, "models", ms[[3]], "secs", round(tt,2), "\n"); flush.console()
  saveRDS(A1, file.path(OUT, "A1_trade_msens.rds"))
  rm(ms, b); gc()
}
cat("A1 done\n")

## ===========================================================================
## Section 1b. Sensitivity to the bound M: posterior means and boundary mass
## ===========================================================================
data(Trade_data)
## Model-averaged coefficients across M (Trade_data), standardized by the
## full-space posterior standard deviation; and the boundary mass P(r = M).
Ms <- c(2, 3, 4, 5, 6, 7, 8, 9, 11, 13, 15, 17)
B <- lapply(Ms, function(M) bma(model_space(Trade_data, M = M), round = 15))
names(B) <- Ms
full <- B[["17"]][[1]][-1, ]; rob <- full[, "PIP"] > 0.9
L1 <- do.call(rbind, lapply(Ms, function(M) {
  t <- B[[as.character(M)]][[1]][-1, ]
  z <- abs(t[, "PM"] - full[, "PM"]) / full[, "PSD"]
  data.frame(M = M, p_bound = B[[as.character(M)]][[13]][M + 1, 3],
    post_size = B[[as.character(M)]][[4]][1, 2],
    rho = cor(t[, "PIP"], full[, "PIP"], method = "spearman"),
    max_dpip = max(abs(t[, "PIP"] - full[, "PIP"])),
    max_zpm = max(z), which_zpm = names(which.max(z)),
    max_zpm_robust = max(z[rob]),
    sign_agree = mean(sign(t[, "PM"]) == sign(full[, "PM"])))
}))
print(L1, row.names = FALSE, digits = 3)
cat("robust regressors:", paste(rownames(full)[rob], collapse = ", "), "\n")

## The K > n simulation: posterior means of the four signals across M
dat <- sim_hd()
L2 <- do.call(rbind, lapply(2:5, function(M) {
  b <- bma(model_space(dat, M = M, g = "UIP"), EMS = 3)
  t <- b[[1]][-1, ]
  data.frame(M = M, p_bound = b[[13]][M + 1, 3],
    PM1 = t[1, "PM"], PM2 = t[2, "PM"], PM3 = t[3, "PM"], PM4 = t[4, "PM"],
    PMcon4 = t[4, "PMcon"], max_abs_PM_noise = max(abs(t[5:30, "PM"])))
}))
print(L2, row.names = FALSE, digits = 3)
saveRDS(list(trade = L1, sim = L2, robust = rownames(full)[rob]),
        file.path(OUT, "L_pm.rds"))
cat("L done\n")

## ===========================================================================
## Section 2. MC^3 on the full model space
## ===========================================================================
data(Trade_data)

## exact reference, full space K = 17
ms_ex <- model_space(Trade_data)
pip_ex <- pip(bma(ms_ex))
saveRDS(pip_ex, file.path(OUT, "B_pip_exact_full.rds"))

draws_grid <- c(5000, 10000, 25000, 50000, 100000, 200000)
starts     <- c("null", "random", "random", "random", "random")
res <- list(); k <- 0
for (d in draws_grid) for (ch in seq_along(starts)) {
  set.seed(1000 * ch + d %% 1000)
  tt <- system.time(ms <- suppressWarnings(suppressMessages(
          model_space(Trade_data, mc3 = TRUE, draws = d, burn = d %/% 5,
                      start = starts[ch]))))[3]
  P  <- pip(suppressMessages(bma(ms)))
  inf <- ms[[6]]
  k <- k + 1
  res[[k]] <- data.frame(draws = d, chain = ch, start = starts[ch],
                         start_size = length(inf$start),
                         secs = as.numeric(tt), acceptance = inf$acceptance,
                         cor_pmp = inf$cor_pmp, visited = ms[[3]],
                         mean_size = inf$mean_size,
                         max_abs = max(abs(P - pip_ex)),
                         mean_abs = mean(abs(P - pip_ex)),
                         cor_pip = cor(P, pip_ex),
                         spear = cor(P, pip_ex, method = "spearman"))
  attr(res[[k]], "pip") <- P
  cat("B d =", d, "ch", ch, "acc", round(inf$acceptance,3),
      "cor_pmp", round(inf$cor_pmp,4), "maxabs", round(max(abs(P-pip_ex)),4), "\n")
  flush.console()
}
B <- do.call(rbind, res)
pips <- do.call(rbind, lapply(res, function(r) attr(r, "pip")))
saveRDS(list(tab = B, pips = pips), file.path(OUT, "B_mc3_full.rds"))

## between-chain dispersion of PIPs at each chain length
agg <- do.call(rbind, lapply(draws_grid, function(d) {
  i <- which(B$draws == d)
  data.frame(draws = d,
             max_between_sd = max(apply(pips[i, , drop = FALSE], 2, sd)),
             mean_between_sd = mean(apply(pips[i, , drop = FALSE], 2, sd)),
             max_range = max(apply(pips[i, , drop = FALSE], 2,
                                   function(z) diff(range(z)))))
}))
print(agg)
saveRDS(agg, file.path(OUT, "B_between_chain.rds"))
cat("B done\n")

## ===========================================================================
## Section 3. MC^3 inside the reduced space; Hastings correction
## ===========================================================================
data(Trade_data)
K <- 17; M <- 5

## ---- exact enumeration of the SAME reduced space -------------------------
t_ex <- system.time(ms_ex <- model_space(Trade_data, M = M))[3]
b_ex  <- bma(ms_ex)
pip_ex <- pip(b_ex)
cat("exact: ", ms_ex[[3]], "models in", round(t_ex,2), "s\n")

## ---- MC^3 over the same reduced space ------------------------------------
draws_grid <- c(10000, 25000, 50000, 100000, 200000)
res <- list(); k <- 0
for (d in draws_grid) for (ch in 1:5) {
  set.seed(500 * ch + d %% 997)
  tt <- system.time(ms <- suppressWarnings(suppressMessages(
         model_space(Trade_data, M = M, mc3 = TRUE, draws = d, burn = d %/% 5,
                     start = if (ch == 1) "null" else "random"))))[3]
  P <- pip(suppressMessages(bma(ms)))
  inf <- ms[[6]]; k <- k + 1
  res[[k]] <- data.frame(draws = d, chain = ch, secs = as.numeric(tt),
                         acceptance = inf$acceptance, cor_pmp = inf$cor_pmp,
                         visited = ms[[3]],
                         share = ms[[3]] / ms_ex[[3]],
                         mean_size = inf$mean_size,
                         max_abs = max(abs(P - pip_ex)),
                         mean_abs = mean(abs(P - pip_ex)),
                         cor_pip = cor(P, pip_ex))
  attr(res[[k]], "pip") <- P
  cat("C d =", d, "ch", ch, "acc", round(inf$acceptance,3),
      "visited", ms[[3]], "maxabs", round(max(abs(P-pip_ex)),4), "\n"); flush.console()
}
C <- do.call(rbind, res)
pips <- do.call(rbind, lapply(res, function(r) attr(r, "pip")))
saveRDS(list(tab = C, pips = pips, pip_exact = pip_ex,
             exact_models = ms_ex[[3]], exact_secs = as.numeric(t_ex)),
        file.path(OUT, "C_reduced_mc3.rds"))

## ---- Hastings correction: numerical demonstration ------------------------
## The exact reduced space is enumerated once, so every model's log marginal
## likelihood is known. Two Metropolis-Hastings chains are then run over that
## lookup table: one with the |nbd(g)|/|nbd(g')| correction, one without.
## Their stationary distributions can be compared with the exact answer.
R_ID <- as.matrix(ms_ex[[2]][, 1:K])
ll   <- ms_ex[[2]][, 3 * K + 3]
key  <- apply(R_ID, 1, function(z) paste(z, collapse = ""))
LL   <- setNames(as.numeric(ll), key)
size <- rowSums(R_ID)
w    <- exp(ll - max(ll)); w <- w / sum(w)      # exact PMP, uniform prior
exact_boundary <- sum(w[size == M])
exact_size_dist <- tapply(w, size, sum)

chain <- function(correct, draws, burn, seed) {
  set.seed(seed)
  nbd <- function(r) if (r < M) K else M
  curr <- integer(K); cr <- 0L
  cll <- LL[[paste(curr, collapse = "")]]
  vis <- new.env(hash = TRUE, parent = emptyenv()); acc <- 0L
  for (it in seq_len(burn + draws)) {
    prop <- curr
    if (cr < M) { j <- sample.int(K, 1L); prop[j] <- 1L - prop[j] }
    else { inc <- which(curr == 1L); prop[inc[sample.int(M, 1L)]] <- 0L }
    pr <- sum(prop); pk <- paste(prop, collapse = "")
    pll <- LL[[pk]]
    lh <- if (correct) log(nbd(cr)) - log(nbd(pr)) else 0
    if (log(runif(1)) < (pll - cll + lh)) {
      curr <- prop; cr <- pr; cll <- pll; acc <- acc + 1L
    }
    if (it > burn) {
      ck <- paste(curr, collapse = "")
      v <- if (exists(ck, envir = vis, inherits = FALSE)) get(ck, envir = vis) else 0L
      assign(ck, v + 1L, envir = vis)
    }
  }
  ks <- ls(vis); ct <- vapply(ks, function(z) get(z, envir = vis), numeric(1))
  f <- ct / sum(ct)
  sz <- vapply(ks, function(z) sum(as.integer(strsplit(z, "")[[1]])), numeric(1))
  idx <- match(ks, key)
  list(boundary = sum(f[sz == M]),
       size_dist = tapply(f, sz, sum),
       acceptance = acc / (burn + draws),
       n = length(ks),
       pip = {
         inc <- R_ID[idx, , drop = FALSE]
         setNames(as.numeric(crossprod(f, inc)), colnames(Trade_data)[-1])
       })
}
H <- list(exact_boundary = exact_boundary, exact_size_dist = exact_size_dist,
          exact_pip = setNames(as.numeric(crossprod(w, R_ID)),
                               colnames(Trade_data)[-1]))
for (sd_ in 1:5) {
  H$corrected[[sd_]]   <- chain(TRUE,  200000, 40000, 11 * sd_)
  H$uncorrected[[sd_]] <- chain(FALSE, 200000, 40000, 11 * sd_)
  cat("H seed", sd_, ": boundary exact", round(exact_boundary,4),
      "| corrected", round(H$corrected[[sd_]]$boundary,4),
      "| uncorrected", round(H$uncorrected[[sd_]]$boundary,4), "\n"); flush.console()
}
saveRDS(H, file.path(OUT, "C_hastings.rds"))
cat("C done\n")

## ===========================================================================
## Section 3b. Burn-in sensitivity
## ===========================================================================
data(Trade_data)
## Burn-in sensitivity at a fixed number of retained draws, five chains per
## setting (chain 1 from the null model, chains 2-5 from random models),
## in the reduced space (M = 5) and in the full space.
res <- list(); pp <- list(); k <- 0
for (sp in c("reduced", "full")) {
  ms_ex <- if (sp == "reduced") model_space(Trade_data, M = 5) else model_space(Trade_data)
  pex <- pip(bma(ms_ex))
  for (burn in c(0, 5000, 25000, 50000)) for (ch in 1:5) {
    set.seed(700 + 31 * ch + burn %% 997)
    ms <- suppressWarnings(suppressMessages(
      if (sp == "reduced")
        model_space(Trade_data, M = 5, mc3 = TRUE, draws = 50000, burn = burn,
                    start = if (ch == 1) "null" else "random")
      else
        model_space(Trade_data, mc3 = TRUE, draws = 50000, burn = burn,
                    start = if (ch == 1) "null" else "random")))
    P <- suppressMessages(bma(ms))[[1]][-1, "PIP"]
    k <- k + 1
    res[[k]] <- data.frame(space = sp, burn = burn, chain = ch,
      start_size = length(ms[[6]]$start), max_abs = max(abs(P - pex)),
      mean_abs = mean(abs(P - pex)), cor_pmp = ms[[6]]$cor_pmp)
    pp[[k]] <- P
  }
  cat("K", sp, "done\n"); flush.console()
}
R <- do.call(rbind, res); PP <- do.call(rbind, pp)
bc <- do.call(rbind, lapply(split(seq_len(nrow(R)), paste(R$space, R$burn)),
  function(i) data.frame(space = R$space[i[1]], burn = R$burn[i[1]],
     max_abs = mean(R$max_abs[i]), mean_abs = mean(R$mean_abs[i]),
     cor_pmp = mean(R$cor_pmp[i]),
     max_between_sd = max(apply(PP[i, , drop = FALSE], 2, sd)))))
bc <- bc[order(bc$space != "reduced", bc$burn), ]
print(bc, row.names = FALSE, digits = 4)
saveRDS(list(tab = R, agg = bc), file.path(OUT, "K_burn.rds"))
cat("K done\n")

## ===========================================================================
## Section 3c. Swap moves against the single-flip kernel
## ===========================================================================
data(Trade_data)

## How concentrated is the exact reduced-space posterior? This sets the scale
## against which "number of distinct models visited" must be read.
ms_ex <- model_space(Trade_data, M = 5)
b_ex  <- bma(ms_ex)
pip_ex <- pip(b_ex)
w <- sort(b_ex[[12]][, 3], decreasing = TRUE)
conc <- data.frame(top = c(1, 5, 10, 25, 50, 100, 500),
                   mass = cumsum(w)[c(1, 5, 10, 25, 50, 100, 500)])
print(conc, digits = 4)

## Single-flip kernel against the mixed kernel, five chains each, three lengths
grid <- expand.grid(swap = c(0, 0.5), draws = c(10000, 50000, 200000),
                    chain = 1:5)
res <- list()
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  set.seed(300 + 17 * g$chain + g$draws %% 101)
  tt <- system.time(ms <- suppressWarnings(suppressMessages(
     model_space(Trade_data, M = 5, mc3 = TRUE, draws = g$draws,
                 burn = g$draws %/% 5, swap = g$swap,
                 start = if (g$chain == 1) "null" else "random"))))[3]
  P <- suppressMessages(bma(ms))[[1]][-1, "PIP"]
  res[[i]] <- data.frame(swap = g$swap, draws = g$draws, chain = g$chain,
    secs = as.numeric(tt), acceptance = ms[[6]]$acceptance,
    visited = ms[[3]], cor_pmp = ms[[6]]$cor_pmp,
    mean_size = ms[[6]]$mean_size,
    max_abs = max(abs(P - pip_ex)), mean_abs = mean(abs(P - pip_ex)))
  attr(res[[i]], "pip") <- P
  cat(sprintf("I swap=%.2f d=%6d ch=%d acc=%.3f vis=%4d maxabs=%.5f\n",
      g$swap, g$draws, g$chain, ms[[6]]$acceptance, ms[[3]],
      max(abs(P - pip_ex)))); flush.console()
}
I <- do.call(rbind, res)
pips <- do.call(rbind, lapply(res, function(r) attr(r, "pip")))
agg <- aggregate(cbind(max_abs, mean_abs, visited, acceptance, cor_pmp, secs) ~
                 swap + draws, I, mean)
print(agg, digits = 4)
## between-chain dispersion
bc <- do.call(rbind, lapply(split(seq_len(nrow(I)), list(I$swap, I$draws)),
  function(ii) data.frame(swap = I$swap[ii[1]], draws = I$draws[ii[1]],
    max_between_sd = max(apply(pips[ii, , drop = FALSE], 2, sd)),
    max_range = max(apply(pips[ii, , drop = FALSE], 2, function(z) diff(range(z)))))))
print(bc, digits = 4)
saveRDS(list(tab = I, pips = pips, agg = agg, between = bc,
             pip_exact = pip_ex, conc = conc), file.path(OUT, "I_swap.rds"))

## the same comparison on the full space (M = K), where swaps are not needed
pip_f <- pip(bma(model_space(Trade_data)))
res2 <- list(); k <- 0
for (sw in c(0, 0.5)) for (ch in 1:5) {
  set.seed(900 + ch); k <- k + 1
  ms <- suppressWarnings(suppressMessages(
     model_space(Trade_data, mc3 = TRUE, draws = 100000, burn = 20000,
                 swap = sw, start = if (ch == 1) "null" else "random")))
  P <- suppressMessages(bma(ms))[[1]][-1, "PIP"]
  res2[[k]] <- data.frame(swap = sw, chain = ch, acceptance = ms[[6]]$acceptance,
    visited = ms[[3]], cor_pmp = ms[[6]]$cor_pmp,
    max_abs = max(abs(P - pip_f)), mean_abs = mean(abs(P - pip_f)))
}
I2 <- do.call(rbind, res2)
print(aggregate(cbind(max_abs, mean_abs, visited, acceptance) ~ swap, I2, mean), digits = 4)
saveRDS(I2, file.path(OUT, "I_swap_fullspace.rds"))
cat("I done\n")

## ===========================================================================
## Section 4. The group dilution prior: identity check and example
## ===========================================================================

## ---- part 1: formula check against hand-computed values ------------------
Reg_ID <- rbind(c(0,0,0,0,0), c(1,0,0,0,0), c(1,1,0,0,0),
                c(1,1,1,0,0), c(1,1,0,1,1), c(0,0,0,1,1))
Nar <- c(1,1,1,2,2)
chk <- data.frame(
  model = apply(Reg_ID, 1, paste, collapse = ""),
  c1 = rowSums(Reg_ID[, 1:3]), c2 = rowSums(Reg_ID[, 4:5]))
chk$D <- pmax(0, chk$c1 - 1) + pmax(0, chk$c2 - 1)
chk$scalar_fun <- group_dilution(Reg_ID, Nar, p = 0.7)
chk$scalar_hand <- 0.7^chk$D
chk$vec_fun  <- group_dilution(Reg_ID, Nar, p = c(0.7, 0.5))
chk$vec_hand <- 0.7^pmax(0, chk$c1 - 1) * 0.5^pmax(0, chk$c2 - 1)
chk$ok <- abs(chk$scalar_fun - chk$scalar_hand) < 1e-12 &
          abs(chk$vec_fun   - chk$vec_hand)   < 1e-12
print(chk); cat("all identities hold:", all(chk$ok), "\n")
saveRDS(chk, file.path(OUT, "D_formula_check.rds"))

## ---- part 2: three proxies for one construct ----------------------------
set.seed(26112026)
n <- 100; Kn <- 9
Z  <- rnorm(n)                                  # latent construct
x1 <- Z + rnorm(n, sd = 0.33)                   # three noisy proxies
x2 <- Z + rnorm(n, sd = 0.33)
x3 <- Z + rnorm(n, sd = 0.33)
Xn <- matrix(rnorm(n * Kn), n, Kn)
y  <- 1 + 1.2 * Z + rnorm(n, sd = 1)
dat <- cbind(y = y, x1 = x1, x2 = x2, x3 = x3, Xn)
colnames(dat)[5:13] <- sprintf("z%d", 1:Kn)
cat("pairwise correlations among the proxies:\n")
print(round(cor(cbind(x1, x2, x3)), 3))

ms <- model_space(dat, M = 4)
K  <- ms[[5]]
Nar_vec <- c(1, 1, 1, rep(0, Kn))
RID <- as.matrix(ms[[2]][, 1:K])
grp <- rowSums(RID[, 1:3])

row_for <- function(b, p_label) {
  P   <- pip(b)
  w   <- b[[12]][, 3]                       # PMP, binomial model prior
  data.frame(p = p_label,
             PIP_x1 = P[1], PIP_x2 = P[2], PIP_x3 = P[3],
             PIP_noise_max = max(P[4:(3 + Kn)]),
             P_any   = sum(w[grp >= 1]),
             P_two_plus = sum(w[grp >= 2]),
             E_members  = sum(w * grp),
             PMS = b[[4]][1, 2])
}
D <- list()
b0 <- bma(ms)
D[[1]] <- row_for(b0, "none (p = 1)")
for (p in c(0.75, 0.5, 0.25, 0.1)) {
  bp <- bma(ms, Narrative = 1, Nar_vec = Nar_vec, p = p)
  D[[length(D) + 1]] <- row_for(bp, sprintf("group, p = %.2f", p))
}
bg <- bma(ms, dilution = 1, dil.Par = 0.5)
D[[length(D) + 1]] <- row_for(bg, "George (dil.Par = 0.5)")
bg2 <- bma(ms, dilution = 1, dil.Par = 1)
D[[length(D) + 1]] <- row_for(bg2, "George (dil.Par = 1)")
D <- do.call(rbind, D)
print(D, row.names = FALSE, digits = 3)
saveRDS(list(tab = D, cor_proxies = cor(cbind(x1, x2, x3)),
             models = ms[[3]]), file.path(OUT, "D_group_dilution.rds"))
cat("D done\n")

## ===========================================================================
## Section 4b. Group dilution under alternative group definitions
## ===========================================================================
## Same design as Section S4.2, now varying the group DEFINITION at a fixed
## penalty p = 0.25.
set.seed(26112026)
n <- 100; Kn <- 9
Z  <- rnorm(n)
x1 <- Z + rnorm(n, sd = 0.33); x2 <- Z + rnorm(n, sd = 0.33); x3 <- Z + rnorm(n, sd = 0.33)
Xn <- matrix(rnorm(n * Kn), n, Kn)
y  <- 1 + 1.2 * Z + rnorm(n, sd = 1)
dat <- cbind(y = y, x1 = x1, x2 = x2, x3 = x3, Xn)
colnames(dat)[5:13] <- sprintf("z%d", 1:Kn)
ms <- model_space(dat, M = 4); K <- 12
RID <- as.matrix(ms[[2]][, 1:K]); grp <- rowSums(RID[, 1:3])
defs <- list(
  "no dilution"                        = NULL,
  "correct: {x1,x2,x3}"                = c(1,1,1, 0,0,0,0,0,0,0,0,0),
  "partial: {x1,x2}"                   = c(1,1,0, 0,0,0,0,0,0,0,0,0),
  "over-inclusive: {x1,x2,x3,z1}"      = c(1,1,1, 1,0,0,0,0,0,0,0,0),
  "two groups: {x1,x2,x3}, {z1,z2,z3}" = c(1,1,1, 2,2,2,0,0,0,0,0,0),
  "misplaced: {z1,z2,z3} only"         = c(0,0,0, 1,1,1,0,0,0,0,0,0))
G <- do.call(rbind, lapply(names(defs), function(nm) {
  b <- if (is.null(defs[[nm]])) bma(ms) else
       bma(ms, Narrative = 1, Nar_vec = defs[[nm]], p = 0.25)
  P <- b[[1]][-1, "PIP"]; w <- b[[12]][, 3]
  data.frame(grouping = nm, PIP_x1 = P[1], PIP_x2 = P[2], PIP_x3 = P[3],
             PIP_z1 = P[4], max_PIP_z = max(P[4:12]),
             P_any = sum(w[grp >= 1]), P_two = sum(w[grp >= 2]))
}))
print(G, row.names = FALSE, digits = 3)
saveRDS(G, file.path(OUT, "Mg_groups.rds"))
cat("Mg done\n")

## ===========================================================================
## Section 5. Repeated simulations and calibration
## Run twice: scen <- "base" and scen <- "missp".
## ===========================================================================
scen <- "base"      # set to "missp" for the misspecified design
REPS <- 100
n <- 25; K <- 20; rho <- 0.7
beta_true <- c(1.0, -0.7, 0.5, -0.3, 0.2)        # five signals, decreasing
S <- length(beta_true)
Sig <- rho^abs(outer(1:K, 1:K, "-"))
Ch  <- chol(Sig)
Ms  <- if (scen == "base") c(3, 4, 5, 6) else c(5)

gen <- function(seed) {
  set.seed(seed)
  X <- matrix(rnorm(n * K), n, K) %*% Ch
  colnames(X) <- sprintf("x%02d", 1:K)
  mu <- 1 + X[, 1:S] %*% beta_true
  if (scen == "missp") mu <- mu + 0.6 * (X[, 1]^2 - 1)   # omitted nonlinearity
  y <- mu + rnorm(n, sd = 1)
  cbind(y = y, X)
}
truth <- c(beta_true, rep(0, K - S))
istrue <- c(rep(TRUE, S), rep(FALSE, K - S))

rows <- list(); pipstore <- list(); kk <- 0
for (rep_ in seq_len(REPS)) {
  dat <- gen(10000 + rep_)
  ## full-model OLS benchmark: K = 20 regressors on n = 25 observations
  fit <- lm(dat[, 1] ~ dat[, -1])
  bols <- coef(fit)[-1]; bols[is.na(bols)] <- 0
  rmse_ols <- sqrt(mean((bols - truth)^2))
  for (M in Ms) {
    ms <- model_space(dat, M = M)
    b  <- bma(ms, EMS = S)
    P  <- pip(b)
    PM <- b[[1]][-1, "PM"]
    bm <- best_models(b, best = 1, estimate = FALSE)[[1]]
    modal <- as.integer(bm[2:(K + 1), 1])
    kk <- kk + 1
    rows[[kk]] <- data.frame(rep = rep_, M = M, models = ms[[3]],
      rmse_bma = sqrt(mean((PM - truth)^2)), rmse_ols = rmse_ols,
      mean_pip_true = mean(P[istrue]), mean_pip_noise = mean(P[!istrue]),
      max_pip_noise = max(P[!istrue]), auc = auc(P, istrue),
      recovered_exact = identical(which(modal == 1L), 1:min(S, M)),
      n_true_in_modal = sum(modal[1:S]), modal_size = sum(modal),
      pms = b[[4]][1, 2],                       # posterior mean size, binomial prior
      p_bound = b[[13]][M + 1, 3],              # posterior mass at the bound
      top_true = sum(order(-P)[1:min(S, M)] <= S))
    pipstore[[kk]] <- data.frame(rep = rep_, M = M, j = 1:K,
                                 pip = as.numeric(P), istrue = istrue,
                                 beta = truth, pm = as.numeric(PM))
  }
  if (rep_ %% 10 == 0) {
    cat(scen, "rep", rep_, "done\n"); flush.console()
    saveRDS(list(tab = do.call(rbind, rows), pips = do.call(rbind, pipstore)),
            file.path(OUT, paste0("E2_", scen, ".rds")))
  }
}
E <- do.call(rbind, rows); PP <- do.call(rbind, pipstore)
saveRDS(list(tab = E, pips = PP), file.path(OUT, paste0("E2_", scen, ".rds")))
print(aggregate(cbind(rmse_bma, rmse_ols, mean_pip_true, mean_pip_noise,
                      max_pip_noise, auc, recovered_exact, n_true_in_modal,
                      pms, p_bound) ~ M, E, mean), digits = 3)
cat("E", scen, "done\n")

## ===========================================================================
## Section 5b. Repeated simulations at three noise levels
## ===========================================================================
## The harder design of Section 5 at three error standard deviations.
## sigma = 1 is the design already reported; it is rerun here so that all
## three levels come from the same code and seeds.
REPS <- 100
n <- 25; K <- 20; rho <- 0.7; M <- 5
beta_true <- c(1.0, -0.7, 0.5, -0.3, 0.2); S <- length(beta_true)
Ch <- chol(rho^abs(outer(1:K, 1:K, "-")))
truth <- c(beta_true, rep(0, K - S)); istrue <- truth != 0
rows <- list(); pips <- list(); k <- 0
for (sig in c(0.5, 1, 2)) for (rep_ in seq_len(REPS)) {
  set.seed(10000 + rep_)                       # same X across noise levels
  X <- matrix(rnorm(n * K), n, K) %*% Ch; colnames(X) <- sprintf("x%02d", 1:K)
  e <- rnorm(n)
  y <- 1 + X[, 1:S] %*% beta_true + sig * e
  dat <- cbind(y = y, X)
  bols <- coef(lm(y ~ X))[-1]; bols[is.na(bols)] <- 0
  b <- bma(model_space(dat, M = M), EMS = S)
  P <- b[[1]][-1, "PIP"]; PM <- b[[1]][-1, "PM"]
  k <- k + 1
  rows[[k]] <- data.frame(sigma = sig, rep = rep_,
    rmse_bma = sqrt(mean((PM - truth)^2)), rmse_ols = sqrt(mean((bols - truth)^2)),
    mean_pip_true = mean(P[istrue]), mean_pip_noise = mean(P[!istrue]),
    auc = auc(P, istrue), pms = b[[4]][1, 2],
    p_bound = b[[13]][M + 1, 3])
  pips[[k]] <- data.frame(sigma = sig, pip = as.numeric(P), istrue = istrue)
  if (rep_ %% 25 == 0) { cat("sigma", sig, "rep", rep_, "\n"); flush.console() }
}
N <- do.call(rbind, rows); PP <- do.call(rbind, pips)
saveRDS(list(tab = N, pips = PP), file.path(OUT, "N_noise.rds"))
print(aggregate(cbind(rmse_bma, rmse_ols, mean_pip_true, mean_pip_noise, auc,
                      pms, p_bound) ~ sigma, N, mean), digits = 3)
cat("N done\n")

## ===========================================================================
## Section 6. Comparison with BMS
## ===========================================================================
suppressMessages(library(BMS))
data(Trade_data)
K <- 17

## ---- enumeration, full space, matched priors ----------------------------
t_r <- system.time(ms <- model_space(Trade_data))[3]
t_rb <- system.time(b <- bma(ms))[3]
pip_r <- pip(b)

t_b <- system.time(fb <- bms(as.data.frame(Trade_data), mcmc = "enumerate",
                             g = "UIP", mprior = "uniform",
                             nmodel = 10, user.int = FALSE))[3]
co <- coef(fb, order.by.pip = FALSE)
pip_b <- co[, "PIP"][colnames(Trade_data)[-1]]
G1 <- data.frame(regressor = names(pip_r), rmsBMA = as.numeric(pip_r),
                 BMS = as.numeric(pip_b))
G1$diff <- G1$rmsBMA - G1$BMS
print(G1, digits = 5)
cat("\nenumeration: rmsBMA", round(t_r + t_rb, 1), "s | BMS", round(t_b, 1),
    "s | max |dPIP| =", signif(max(abs(G1$diff)), 3),
    "| cor =", signif(cor(G1$rmsBMA, G1$BMS), 8), "\n")

## ---- samplers, matched number of draws ----------------------------------
set.seed(42)
t_r2 <- system.time(msm <- suppressWarnings(suppressMessages(
  model_space(Trade_data, mc3 = TRUE, draws = 100000, burn = 20000))))[3]
pip_r2 <- pip(suppressMessages(bma(msm)))
t_b2 <- system.time(fb2 <- bms(as.data.frame(Trade_data), burn = 20000,
                               iter = 100000, g = "UIP", mprior = "uniform",
                               mcmc = "bd", nmodel = 10, user.int = FALSE))[3]
pip_b2 <- coef(fb2, order.by.pip = FALSE)[, "PIP"][colnames(Trade_data)[-1]]
G2 <- data.frame(regressor = names(pip_r), exact = as.numeric(pip_r),
                 rmsBMA_mc3 = as.numeric(pip_r2), BMS_bd = as.numeric(pip_b2))
print(G2, digits = 5)
cat("\nsamplers (100,000 draws): rmsBMA", round(t_r2, 1), "s max|dPIP| vs exact",
    signif(max(abs(G2$rmsBMA_mc3 - G2$exact)), 3),
    "| BMS", round(t_b2, 1), "s max|dPIP| vs exact",
    signif(max(abs(G2$BMS_bd - G2$exact)), 3), "\n")

## ---- memory --------------------------------------------------------------
cat("\nobject size: rmsBMA model_space", round(as.numeric(object.size(ms))/2^20, 1),
    "MB | bma object", round(as.numeric(object.size(b))/2^20, 1),
    "MB | BMS bma object", round(as.numeric(object.size(fb))/2^20, 1), "MB\n")

## ---- what happens when K > n -------------------------------------------
dat <- sim_hd()
cat("\nK > n: n =", nrow(dat), " K =", ncol(dat) - 1, "\n")
out <- tryCatch({
  f <- bms(as.data.frame(dat), burn = 2000, iter = 10000, g = "UIP",
           mprior = "uniform", mcmc = "bd", nmodel = 5, user.int = FALSE)
  co <- coef(f, order.by.pip = FALSE)
  list(ok = TRUE, pip = co[, "PIP"], size = sum(co[, "PIP"]),
       topsize = f$topmod$kvec_raw())
}, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
str(out, max.level = 1)
if (isTRUE(out$ok)) {
  cat("BMS ran. posterior mean model size =", round(out$size, 2), "\n")
  cat("PIP of the four true regressors:", round(out$pip[1:4], 3), "\n")
  cat("max PIP among the 26 noise regressors:", round(max(out$pip[5:30]), 3), "\n")
}
saveRDS(list(G1 = G1, G2 = G2, t = c(rms_enum = t_r + t_rb, bms_enum = t_b,
             rms_mc3 = t_r2, bms_bd = t_b2), kgtn = out),
        file.path(OUT, "G_bms.rds"))
cat("G done\n")

## ===========================================================================
## Section 6b. A hard bound against a small expected model size
## ===========================================================================
suppressMessages(library(BMS))

## A space small enough to enumerate, with K close to n, so that a small
## EXPECTED model size and a hard BOUND can be compared directly.
set.seed(20261121)
n <- 18; K <- 14
X <- matrix(rnorm(n * K), n, K); colnames(X) <- sprintf("x%02d", 1:K)
y <- 1 + X[, 1:3] %*% c(1.5, -1.1, 0.8) + rnorm(n, sd = 0.6)
dat <- cbind(y = y, X)

ms_full <- model_space(dat)                 # 16,384 models, up to 14 regressors
ms_red  <- model_space(dat, M = 3)          #    470 models, at most 3

summ <- function(b, lab, ms) {
  Reg <- as.matrix(ms[[2]][, 1:K]); r <- rowSums(Reg)
  wpri <- b[[12]][, 1]; wpost <- b[[12]][, 3]
  P <- pip(b)
  data.frame(spec = lab, models = ms[[3]],
             prior_size = sum(wpri * r), post_size = sum(wpost * r),
             prior_mass_r_gt_5 = sum(wpri[r > 5]),
             post_mass_r_gt_5  = sum(wpost[r > 5]),
             prior_mass_df_lt_5 = sum(wpri[n - r - 1 < 5]),
             post_mass_df_lt_5  = sum(wpost[n - r - 1 < 5]),
             pip_true_min = min(P[1:3]), pip_noise_max = max(P[4:K]),
             pip_noise_med = median(P[4:K]))
}
J <- rbind(
  summ(bma(ms_full),          "full space, EMS = K/2 = 7", ms_full),
  summ(bma(ms_full, EMS = 3), "full space, EMS = 3",       ms_full),
  summ(bma(ms_full, EMS = 1), "full space, EMS = 1",       ms_full),
  summ(bma(ms_red,  EMS = 3), "bound M = 3, EMS = 3",      ms_red))
print(J, row.names = FALSE, digits = 3)
saveRDS(J, file.path(OUT, "J_ems_vs_bound.rds"))

## ---- the same contrast in BMS, which offers the expected size only -------
f1 <- bms(as.data.frame(dat), mcmc = "enumerate", g = "UIP",
          mprior = "fixed", mprior.size = 3, nmodel = 5, user.int = FALSE)
cat("\nBMS, K = 14, n = 18, prior model size 3: posterior mean model size =",
    round(sum(coef(f1, order.by.pip = FALSE)[, "PIP"]), 2), "\n")

## ---- BMS with a small expected model size on the K > n problem ----------
dat2 <- sim_hd()                                   # n = 20, K = 30, 4 signals
for (sz in c(3, 5)) {
  f <- bms(as.data.frame(dat2), burn = 20000, iter = 100000, g = "UIP",
           mcmc = "bd", mprior = "fixed", mprior.size = sz, nmodel = 5,
           user.int = FALSE)
  p <- coef(f, order.by.pip = FALSE)[, "PIP"]
  cat(sprintf("BMS n=20 K=30 prior size %d: posterior mean size %.2f | true PIPs %s | noise max %.3f median %.3f\n",
      sz, sum(p), paste(round(p[1:4], 3), collapse = " "),
      max(p[5:30]), median(p[5:30])))
}
## rmsBMA on the same problem, for the record
msr <- model_space(dat2, M = 5)
br  <- bma(msr, EMS = 3)
P   <- pip(br)
cat(sprintf("rmsBMA  M = 5, EMS = 3: posterior mean size %.2f | true PIPs %s | noise max %.3f median %.3f\n",
    br[[4]][1, 2], paste(round(P[1:4], 3), collapse = " "),
    max(P[5:30]), median(P[5:30])))
cat("J done\n")

## ===========================================================================
## Section 6c. rmsBMA on the K > n example under the uniform and the EMS = 3 prior
## ===========================================================================
dat <- sim_hd(); ms <- model_space(dat, M = 5, g = "UIP")
for (ems in list(NULL, 3)) {
  b <- if (is.null(ems)) bma(ms) else bma(ms, EMS = ems)
  P <- pip(b)
  cat(sprintf("EMS=%s: post mean size %.2f | weakest signal PIP %.3f | median noise %.3f | max noise %.3f | P(r=M) %.3f\n",
      if (is.null(ems)) "default (K/2=15)" else ems, b[[4]][1,2], P[4], median(P[5:30]), max(P[5:30]), b[[13]][6,3]))
}

## ===========================================================================
## Section 6d. Prior probabilities of the top models in the K > n example
## ===========================================================================
dat <- sim_hd()
ms <- model_space(dat, M = 5, g = "UIP")
b  <- bma(ms, EMS = 3, round = 15)
K <- 30
Reg <- as.matrix(ms[[2]][, 1:K]); r <- rowSums(Reg)
pr <- b[[12]][, 1]; post <- b[[12]][, 3]
o <- order(-post)[1:5]
cat("top-5 models (binomial prior, EMS = 3):\n")
for (i in o) cat(sprintf("  size %d  prior %.3g  post %.4f  {%s}\n", r[i], pr[i], post[i],
                 paste(colnames(dat)[-1][Reg[i, ] == 1], collapse = ",")))
cat("uniform over the reduced space: 1 /", nrow(Reg), "=", signif(1/nrow(Reg), 3), "\n")
cat("prior by size (per model):", paste(sprintf("r=%d: %.3g", 0:5, tapply(pr, r, mean)), collapse = "; "), "\n")
cat("P(r=M) posterior:", b[[13]][6, 3], "\n")
## what model_pmp plots as prior for the top 5
mp <- model_pmp(b, top = 5, type = "histogram")

## ===========================================================================
## Section 7. Scaling of enumeration and of MC^3
## ===========================================================================

## enumeration: fix M = 5, grow K
F1 <- list()
for (K in c(10, 15, 20, 25, 30, 35)) {
  set.seed(K)
  n <- 60
  X <- matrix(rnorm(n * K), n, K); colnames(X) <- sprintf("x%02d", 1:K)
  y <- 2 + X[, 1:3] %*% c(1, -1, .8) + rnorm(n)
  dat <- cbind(y = y, X)
  tt <- system.time(ms <- model_space(dat, M = 5))[3]
  tb <- system.time(b <- bma(ms))[3]
  F1[[as.character(K)]] <- data.frame(K = K, models = ms[[3]],
      space_secs = as.numeric(tt), bma_secs = as.numeric(tb),
      mb = as.numeric(object.size(ms)) / 2^20,
      us_per_model = 1e6 * as.numeric(tt) / ms[[3]])
  cat("F1 K =", K, "models", ms[[3]], "space", round(tt,1), "s bma",
      round(tb,1), "s", round(as.numeric(object.size(ms))/2^20,1), "MB\n")
  flush.console(); saveRDS(do.call(rbind, F1), file.path(OUT, "F1_enum.rds"))
}

## MC^3: fix draws, grow K
F2 <- list()
for (K in c(20, 40, 60, 100, 200, 400)) {
  set.seed(K)
  n <- 60
  X <- matrix(rnorm(n * K), n, K); colnames(X) <- sprintf("x%03d", 1:K)
  y <- 2 + X[, 1:3] %*% c(1, -1, .8) + rnorm(n)
  dat <- cbind(y = y, X)
  tt <- system.time(ms <- suppressWarnings(suppressMessages(
         model_space(dat, M = 5, mc3 = TRUE, draws = 50000, burn = 10000))))[3]
  tb <- system.time(b <- suppressMessages(bma(ms)))[3]
  F2[[as.character(K)]] <- data.frame(K = K,
      full_space = sum(choose(K, 0:5)), visited = ms[[3]],
      space_secs = as.numeric(tt), bma_secs = as.numeric(tb),
      mb = as.numeric(object.size(ms)) / 2^20,
      acceptance = ms[[6]]$acceptance, cor_pmp = ms[[6]]$cor_pmp)
  cat("F2 K =", K, "visited", ms[[3]], "of", sum(choose(K,0:5)),
      "secs", round(tt,1), "\n"); flush.console()
  saveRDS(do.call(rbind, F2), file.path(OUT, "F2_mc3.rds"))
}
cat("F done\n")

## ===========================================================================
## Section 8. Full-sample reference by subsampling: main analysis
## ===========================================================================
data(Trade_data)
K <- 17; N <- nrow(Trade_data)
## Full-sample BMA reference: the regressors with full-sample PIP > 0.9
pip_full <- pip(bma(model_space(Trade_data)))
robust <- pip_full > 0.9
## Each subsample is drawn once and kept. A regressor that is constant in the
## subsample carries no information and makes every model containing it rank
## deficient, so it is dropped before the model space is built; so is the
## second member of any pair of regressors that are exactly collinear in the
## subsample. If an admissible model is still rank deficient, the subsample is
## recorded as unusable. The AUC is computed over the regressors that remain
## (the four reference regressors are never dropped in practice; this is
## checked below).
REPS <- 100
rows <- list(); kk <- 0
for (nn in c(15, 20, 30, 50)) for (rep_ in seq_len(REPS)) {
  set.seed(7000 + 97 * nn + rep_)          # same first draw as H_real.R
  idx <- sample.int(N, nn); sub <- Trade_data[idx, ]
  X <- sub[, -1]
  drop <- names(which(apply(X, 2, stats::sd) == 0))
  keep <- setdiff(colnames(X), drop)
  if (length(keep) > 1) {
    C <- abs(stats::cor(X[, keep]))
    C[lower.tri(C, diag = TRUE)] <- 0
    dup <- unique(colnames(C)[which(C > 1 - 1e-10, arr.ind = TRUE)[, 2]])
    drop <- c(drop, dup); keep <- setdiff(keep, dup)
  }
  sub2 <- cbind(sub[, 1, drop = FALSE], X[, keep, drop = FALSE])
  fit <- tryCatch(model_space(sub2, M = 5), error = function(e) NULL)
  kk <- kk + 1
  if (is.null(fit)) {
    rows[[kk]] <- data.frame(n = nn, rep = rep_, usable = FALSE,
      n_dropped = length(drop), dropped = paste(drop, collapse = ","),
      robust_dropped = any(drop %in% names(pip_full)[robust]),
      auc = NA, auc_zero = NA, top_overlap = NA, pms = NA, p_bound = NA)
    next
  }
  b <- bma(fit); P <- pip(b)
  lab <- robust[keep]
  Pz <- setNames(rep(0, K), names(pip_full)); Pz[keep] <- P
  rows[[kk]] <- data.frame(n = nn, rep = rep_, usable = TRUE,
    n_dropped = length(drop), dropped = paste(drop, collapse = ","),
    robust_dropped = any(drop %in% names(pip_full)[robust]),
    auc = auc(P, lab), auc_zero = auc(Pz, robust),
    top_overlap = length(intersect(names(sort(P, decreasing = TRUE))[1:4],
                                   names(pip_full)[robust])) / 4,
    pms = b[[4]][1, 2], p_bound = b[[13]][6, 3])
  if (rep_ %% 25 == 0) { cat("H2 n =", nn, "rep", rep_, "\n"); flush.console() }
}
H2 <- do.call(rbind, rows)
saveRDS(list(tab = H2, pip_full = pip_full, robust = robust), file.path(OUT, "H2_real.rds"))
print(aggregate(cbind(usable, n_dropped, robust_dropped) ~ n, H2, sum))
print(aggregate(cbind(auc, auc_zero, top_overlap, pms, p_bound) ~ n, H2[H2$usable, ], mean), digits = 3)
cat("dropped regressors:\n"); print(table(unlist(strsplit(H2$dropped[H2$dropped != ""], ","))))
cat("H2 done\n")

## ===========================================================================
## Section 8b. Full-sample reference by subsampling: affected subsamples redrawn
## ===========================================================================
data(Trade_data)
K <- 17; N <- nrow(Trade_data)

## full-sample benchmark: exhaustive enumeration of the full space
ex <- bma(model_space(Trade_data))
pip_full <- pip(ex)
robust <- pip_full > 0.9
cat("full sample (n = 325, all 131,072 models) PIP > 0.9:",
    paste(names(pip_full)[robust], collapse = ", "), "\n")
cat("max |correlation| among regressors:",
    round(max(abs(cor(Trade_data[, -1])[upper.tri(diag(K))])), 3),
    "| condition number:",
    round(kappa(cbind(1, scale(Trade_data[, -1])), exact = TRUE), 1), "\n")

REPS <- 100
rows <- list(); kk <- 0; skipped <- c(`15` = 0, `20` = 0, `30` = 0, `50` = 0)
for (nn in c(15, 20, 30, 50)) for (rep_ in seq_len(REPS)) {
  set.seed(7000 + 97 * nn + rep_)
  ok <- FALSE; tries <- 0
  while (!ok && tries < 50) {
    tries <- tries + 1
    idx <- sample.int(N, nn)
    sub <- Trade_data[idx, ]
    # A subsample this small can leave a candidate regressor constant (the
    # border dummy, for instance), which makes every model containing it
    # singular. Such a draw is rejected and replaced.
    if (any(apply(sub, 2, stats::sd) == 0)) next
    fit <- tryCatch({ ms <- model_space(sub, M = 5); TRUE },
                    error = function(e) FALSE)
    ok <- isTRUE(fit)
  }
  if (!ok) { skipped[as.character(nn)] <- skipped[as.character(nn)] + 1; next }
  b   <- bma(ms)
  P   <- pip(b)
  kk <- kk + 1
  rows[[kk]] <- data.frame(n = nn, rep = rep_,
    kgtn = K > nn,
    cor_pip = cor(P, pip_full), spear = cor(P, pip_full, method = "spearman"),
    mean_abs = mean(abs(P - pip_full)), max_abs = max(abs(P - pip_full)),
    auc = auc(P, robust),
    top_overlap = length(intersect(order(-P)[1:sum(robust)],
                                   which(robust))) / sum(robust),
    pms = b[[4]][1, 2],
    maxcor = max(abs(cor(sub[, -1])[upper.tri(diag(K))])))
  if (rep_ %% 25 == 0) { cat("H n =", nn, "rep", rep_, "\n"); flush.console() }
}
H <- do.call(rbind, rows)
cat("draws rejected for a degenerate design:", paste(names(skipped), skipped,
    sep = ":", collapse = " "), "\n")
saveRDS(list(tab = H, pip_full = pip_full, robust = robust, skipped = skipped),
        file.path(OUT, "H_real.rds"))
print(aggregate(cbind(spear, cor_pip, mean_abs, max_abs, auc, top_overlap, pms,
                      maxcor) ~ n, H, mean), digits = 3)
cat("H done\n")

## ===========================================================================
## Section 8c. How many subsamples needed redrawing, and why
## ===========================================================================
data(Trade_data); N <- nrow(Trade_data); K <- 17
## Replays the subsample draws of H_real.R exactly (same seeds and RNG use;
## model_space consumes no random numbers) and records why draws were rejected.
res <- list(); k <- 0
for (nn in c(15, 20, 30, 50)) for (rep_ in 1:100) {
  set.seed(7000 + 97 * nn + rep_)
  tries <- 0; const <- 0; sing <- 0; ok <- FALSE; constvars <- character(0)
  while (!ok && tries < 50) {
    tries <- tries + 1
    idx <- sample.int(N, nn); sub <- Trade_data[idx, ]
    sds <- apply(sub, 2, stats::sd)
    if (any(sds == 0)) { const <- const + 1
      constvars <- c(constvars, names(sds)[sds == 0]); next }
    fit <- tryCatch({ model_space(sub, M = 5); TRUE }, error = function(e) FALSE)
    if (!isTRUE(fit)) sing <- sing + 1 else ok <- TRUE
  }
  k <- k + 1
  res[[k]] <- data.frame(n = nn, rep = rep_, draws = tries, const = const,
                         singular = sing, vars = paste(unique(constvars), collapse = ","))
}
R <- do.call(rbind, res)
print(aggregate(cbind(draws, const, singular) ~ n, R, sum))
print(aggregate(cbind(rejected = (draws > 1)) ~ n, R, sum))
cat("constant regressors seen:\n"); print(table(unlist(strsplit(R$vars[R$vars != ""], ","))))
saveRDS(R, file.path(OUT, "H_count.rds"))

## ===========================================================================
## Section 8d. Which dummies were constant, and which were identical
## ===========================================================================
data(Trade_data); N <- nrow(Trade_data)
rows <- list(); k <- 0
for (nn in c(15, 20, 30, 50)) for (rep_ in 1:100) {
  set.seed(7000 + 97 * nn + rep_)
  idx <- sample.int(N, nn); X <- Trade_data[idx, -1]
  sds <- apply(X, 2, sd); const <- names(sds)[sds == 0]
  keep <- setdiff(colnames(X), const)
  C <- abs(cor(X[, keep])); C[lower.tri(C, diag = TRUE)] <- 0
  w <- which(C > 1 - 1e-10, arr.ind = TRUE)
  pairs <- if (nrow(w)) paste(colnames(C)[w[, 1]], colnames(C)[w[, 2]], sep = "~") else ""
  same <- if (nrow(w)) all(X[, "B"] == X[, "L"]) else NA
  k <- k + 1
  rows[[k]] <- data.frame(n = nn, rep = rep_, const = paste(const, collapse = ","),
                          collinear = paste(pairs, collapse = ";"), identical = same)
}
R <- do.call(rbind, rows)
R$type <- ifelse(R$const != "" & R$collinear != "", "both",
          ifelse(R$const != "", "constant", ifelse(R$collinear != "", "collinear", "none")))
print(table(R$n, R$type))
cat("\nconstant regressors:\n"); print(table(R$n, R$const)[, -1, drop = FALSE])
cat("\ncollinear pairs:\n"); print(table(R$n, R$collinear))
cat("\ncollinear cases where B and L are identical (rather than complementary):\n")
print(table(R$n[R$collinear != ""], R$identical[R$collinear != ""]))
saveRDS(R, file.path(OUT, "H_classify.rds"))

## ===========================================================================
## Section 9. Figures 2 and 3 of the article
## ===========================================================================
library(ggplot2); library(ggpubr)
data(Trade_data)
FIG <- OUT

## ---------- Figure: model size, reduced space vs full space --------------
b5 <- bma(model_space(Trade_data, M = 5))
bf <- bma(model_space(Trade_data))
mk <- function(b, lab) {
  t13 <- b[[13]]
  data.frame(size = 0:(nrow(t13) - 1),
             Prior = t13[, 1], Posterior = t13[, 3], panel = lab)
}
d <- rbind(mk(b5, sprintf("(a) M = 5: 9,402 models, prior mean size %.2f, posterior mean size %.2f",
                          b5[[4]][1,1], b5[[4]][1,2])),
           mk(bf, sprintf("(b) M = K = 17: 131,072 models, prior mean size %.2f, posterior mean size %.2f",
                          bf[[4]][1,1], bf[[4]][1,2])))
dl <- tidyr::gather(d, key = "Probability", value = "Value", -size, -panel)
p <- ggplot(dl, aes(x = size, y = Value, fill = Probability)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c("darkred", "steelblue")) +
  facet_wrap(~ panel, ncol = 1, scales = "free_x") +
  scale_x_continuous(breaks = 0:17) +
  xlab("Model size (number of regressors)") + ylab("Prior, Posterior") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        strip.text = element_text(size = 8.5))
ggsave(file.path(FIG, "fig_sizes.pdf"), p, width = 6.6, height = 4.6)
cat("prior/posterior mean sizes: M=5", round(b5[[4]][1,],3),
    "| full", round(bf[[4]][1,],3), "\n")

## ---------- Figure: MC^3 against enumeration, constrained and full ------
pip5 <- pip(b5); pipf <- pip(bf)
set.seed(2026)
m5  <- suppressWarnings(suppressMessages(model_space(Trade_data, M = 5, mc3 = TRUE,
        draws = 100000, burn = 20000, swap = 0.5)))
m5n <- suppressWarnings(suppressMessages(model_space(Trade_data, M = 5, mc3 = TRUE,
        draws = 100000, burn = 20000, swap = 0)))
mf  <- suppressWarnings(suppressMessages(model_space(Trade_data, mc3 = TRUE,
        draws = 100000, burn = 20000)))
P5  <- suppressMessages(bma(m5))[[1]][-1, "PIP"]
P5n <- suppressMessages(bma(m5n))[[1]][-1, "PIP"]
Pf  <- suppressMessages(bma(mf))[[1]][-1, "PIP"]
cat("fig: M=5 mixed maxabs", round(max(abs(P5-pip5)),4),
    "| single-flip maxabs", round(max(abs(P5n-pip5)),4),
    "| full maxabs", round(max(abs(Pf-pipf)),4), "\n")
dd <- rbind(
  data.frame(exact = pip5, mc3 = P5,
             panel = "(a) reduced space, M = 5 (9,402 models)"),
  data.frame(exact = pipf, mc3 = Pf,
             panel = "(b) full space, M = K = 17 (131,072 models)"))
p2 <- ggplot(dd, aes(x = exact, y = mc3)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey40") +
  geom_point(size = 2, colour = "steelblue", alpha = 0.9) +
  facet_wrap(~ panel, ncol = 2) + coord_equal() +
  scale_x_continuous(breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  xlab("PIP, exhaustive enumeration") + ylab(expression(paste("PIP, MC"^3))) +
  theme_bw(base_size = 10)
ggsave(file.path(FIG, "fig_mc3.pdf"), p2, width = 6.4, height = 3.4)
saveRDS(list(pip5 = pip5, pipf = pipf, P5 = P5, P5n = P5n, Pf = Pf,
             diag5 = m5[[6]][c("acceptance","cor_pmp")],
             diag5n = m5n[[6]][c("acceptance","cor_pmp")],
             vis = c(m5[[3]], m5n[[3]], mf[[3]])),
        file.path(OUT, "figs_mc3.rds"))
cat("figs done\n")
