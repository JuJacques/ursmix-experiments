options(stringsAsFactors = FALSE)  # same behaviour under R 3.6 and R >= 4.0
# Full simulation study for the URS mixture (Jacques et al.): 6 scenarios x 3 sample sizes x 100
# replicates. One call to run_one(id) treats one data set and writes one .rds file, so that the study
# can be run as an array job and resumed after an interruption.
#
# Usage:  Rscript sim_full.R <first id> <last id> [output folder]
#    or, in a SLURM array job, Rscript sim_full.R  (uses SLURM_ARRAY_TASK_ID and IDS_PER_TASK)
#
# Fairness rules, common to all methods: same data and same true number of clusters (K = 3) for the
# comparison of partitions; 8 initializations for every method that uses several (4 SEM-Gibbs runs
# for ordinalClust, much slower; see fit_bos); URS estimated at the posterior mode under a weak prior
# (see ursmix.R); likelihood-based
# stopping rule of relative size 1e-6 (or the closest equivalent in each package) and at most 300
# iterations (1500 for the plain EM of MLC-CUB, whose iterations are much cheaper); covariates given
# to every method that can use them (scenario S2), each method being also run without covariates;
# computing times recorded.

here <- local({                      # folder of this script (or URSMIX_SIM_DIR when sourced)
  if (nzchar(Sys.getenv("URSMIX_SIM_DIR"))) return(Sys.getenv("URSMIX_SIM_DIR"))
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
if (nzchar(Sys.getenv("URSMIX_RLIB"))) .libPaths(c(Sys.getenv("URSMIX_RLIB"), .libPaths()))
source(file.path(here, "ursmix.R"))
suppressPackageStartupMessages({
  library(clustord); library(ordinalClust); library(poLCA); library(mclust); library(CUBClustR)
})

# ---- design ---------------------------------------------------------------------------------------
SCEN <- c("S1_noCov", "S2_cov", "S3_itemB", "S4_POM", "S5_CUB", "S6_BOS")
NS <- c(200, 500, 1000); R <- 100; KMAX <- 6; NSTART <- 8
J <- 12; M <- 5; G <- 3                      # items, categories, true number of clusters
DESIGN <- expand.grid(rep = seq_len(R), n = NS, scen = SCEN, stringsAsFactors = FALSE)
DESIGN$id <- seq_len(nrow(DESIGN))

# ---- data-generating scenarios --------------------------------------------------------------------
B0 <- replicate(J, c(1.2, 0.6, -0.6, -1.2), simplify = FALSE)     # URS thresholds, peaked at middle
MU <- rbind(0, rep(-1.2, J), rep(-0.6, J))
TAU_A <- matrix(c(0, 0, 1.6), G, J)                                # cluster 3 uncertain, all items
TAU_B <- matrix(0, G, J); TAU_B[3, ] <- rep(c(2.6, 0.6), J / 2)    # item-specific uncertainty
ALPHA_S2 <- c(0, 1.0, -0.8, -0.2, -0.8, 1.0); GAM_S2 <- 0.7
PROB <- c(.35, .35, .30)
XI_S5 <- cbind(rep(0.3, J), rep(0.75, J), rep(0.5, J)); PI_S5 <- cbind(rep(0.9, J), rep(0.9, J), rep(0.4, J))
CUTS_S4 <- c(-1.5, -0.5, 0.5, 1.5); LOC_S4 <- c(1, -1, 0); SHIFT_S4 <- ((1:J) %% 2 - .5) * 0.6
MU_S6 <- rbind(rep(c(4, 5), length.out = J), rep(c(2, 1), length.out = J), rep(3, J))
PI_S6 <- rbind(rep(0.7, J), rep(0.7, J), rep(0.2, J))

rcub <- function(n, xi, pi_, m) ifelse(runif(n) < pi_, 1 + rbinom(n, m - 1, 1 - xi), sample.int(m, n, TRUE))
source(file.path(here, "bos_gen.R"))

gen_data <- function(scen, n) {
  if (scen == "S1_noCov") {
    s <- rursmix(n, B0, MU, TAU_A, prob = PROB); s$W <- s$Z <- NULL
  } else if (scen == "S2_cov") {
    W <- cbind(w1 = rnorm(n), w2 = rbinom(n, 1, .5)); Z <- cbind(z = rnorm(n))
    s <- rursmix(n, B0, MU, TAU_A, gam = GAM_S2, alpha = ALPHA_S2, W = W, Z = Z); s$W <- W; s$Z <- Z
  } else if (scen == "S3_itemB") {
    s <- rursmix(n, B0, MU, TAU_B, prob = PROB); s$W <- s$Z <- NULL
  } else if (scen == "S4_POM") {               # latent-class cumulative logit model
    cl <- sample.int(G, n, TRUE, prob = PROB); Y <- matrix(NA_integer_, n, J)
    for (j in 1:J) Y[, j] <- findInterval(LOC_S4[cl] + SHIFT_S4[j] + rlogis(n), CUTS_S4) + 1L
    s <- list(Y = Y, cl = cl)
  } else if (scen == "S5_CUB") {               # MLC-CUB model
    cl <- sample.int(G, n, TRUE, prob = PROB)
    Y <- sapply(1:J, function(j) { y <- integer(n); for (g in 1:G) { i <- cl == g; y[i] <- rcub(sum(i), XI_S5[j, g], PI_S5[j, g], M) }; y })
    s <- list(Y = Y, cl = cl)
  } else if (scen == "S6_BOS") {               # BOS model (ordinalClust)
    s <- gen_bos(n, J = J, m = M, prob = PROB)
  }
  s$Y <- matrix(as.integer(s$Y), n, J)
  s
}

# ---- oracle: MAP rule with the true parameters (upper bound for the ARI) ---------------------------
bos_table <- local({                            # P(Y = y | mu, pi), by Monte Carlo with 2e5 draws
  cache <- list()
  function(mu, p) {
    key <- paste(mu, p); if (!is.null(cache[[key]])) return(cache[[key]])
    st <- .Random.seed; set.seed(1)
    tab <- tabulate(rbos(2e5, mu, p, M), M) / 2e5
    .Random.seed <<- st; cache[[key]] <<- tab; tab
  }
})
oracle <- function(scen, s) {
  n <- nrow(s$Y); L <- matrix(0, n, G)
  if (scen %in% c("S1_noCov", "S2_cov", "S3_itemB")) {
    tau <- if (scen == "S3_itemB") TAU_B else TAU_A; gam <- if (scen == "S2_cov") GAM_S2 else numeric(0)
    d <- ursmix_dims(rep(M, J), G, "B", length(gam))
    Zc <- if (length(gam)) scale(s$Z, scale = FALSE) else NULL
    L <- item_loglik(list(b0 = B0, mu = MU, tau = tau, gam = gam), s$Y, Zc, d)
    lp <- if (scen == "S2_cov") log_pi(ALPHA_S2, cbind(1, s$W), G) else matrix(log(PROB), n, G, byrow = TRUE)
    return(max.col(L + lp))
  }
  for (g in 1:G) for (j in 1:J) {
    pr <- switch(scen,
      S4_POM = diff(c(0, plogis(CUTS_S4 - LOC_S4[g] - SHIFT_S4[j]), 1)),
      S5_CUB = PI_S5[j, g] * dbinom(0:(M - 1), M - 1, 1 - XI_S5[j, g]) + (1 - PI_S5[j, g]) / M,
      S6_BOS = bos_table(MU_S6[g, j], PI_S6[g, j]))
    L[, g] <- L[, g] + log(pmax(pr, 1e-300))[s$Y[, j]]
  }
  max.col(L + matrix(log(PROB), n, G, byrow = TRUE))
}

# ---- methods (true K): each returns a list with the partition cl and, when available, loglik -------
fit_urs_grid <- function(s, variant, use_cov, seed) {
  # K = 1, ..., KMAX; at each K the best of the default starts and of the split start from K - 1
  W <- if (use_cov) s$W else NULL; Z <- if (use_cov) s$Z else NULL
  n <- nrow(s$Y); k <- rep(M, J); Wm <- if (is.null(W)) matrix(1, n, 1) else cbind(1, W)
  Zc <- if (is.null(Z)) NULL else scale(Z, scale = FALSE)
  fits <- list(); base <- NULL
  for (K in seq_len(KMAX)) {
    t0 <- Sys.time()
    f <- ursmix(s$Y, K, variant, W = W, Z = Z, nstart = if (K == 1) 1 else NSTART, seed = seed + K, k = k)
    if (K > 1) {
      s0 <- split_start(base, s$Y, W)
      em <- ursmix_em(s$Y, k, K, variant, Wm, Zc, s0$Tm, maxit = 300, tol = 1e-6, par = s0$par, alpha = s0$alpha)
      em <- polish_em(em, s$Y, Wm, Zc)              # EM finished by a direct maximisation, as in ursmix()
      fs <- ursmix_finalize(em, n, Wm, variant, K)
      fs$logpost <- em$logpost
      if (fs$logpost > f$logpost) f <- fs                # best by log-posterior (weak prior, see ursmix.R)
    }
    f$secs <- as.numeric(Sys.time() - t0, units = "secs")
    fits[[K]] <- f; base <- f
  }
  fits
}
fit_clustord <- function(s, use_cov) {
  xr <- if (use_cov) as.data.frame(cbind(s$W, s$Z)) else NULL
  df <- mat_to_df(s$Y, xr_df = xr)
  fml <- if (is.null(xr)) Y ~ ROWCLUST * COL else
    as.formula(paste("Y ~ ROWCLUST * COL +", paste(names(xr), collapse = "+")))
  f <- suppressWarnings(suppressMessages(clustord(fml, model = "POM", RG = G, long_df = df, nstarts = NSTART,
         control_EM = list(maxiter = 300, EM_likelihood_tol = 1e-6, params_stopping = FALSE), verbose = FALSE)))
  list(cl = max.col(f$row_cluster_probs), loglik = f$EMstatus$best_lli)
}
# BOS (ordinalClust): on data generated by the BOS model itself (scenario S6, n = 500), the
# k-means initialization recovered the clusters (ARI 0.90), whereas single random initializations
# often ended in degenerate solutions (one cluster of 1 individual, ICL not finite). Hence: one run
# from k-means and BOS_RUNS - 1 runs from "randomBurnin", the retained run having the highest finite
# ICL, the package's own criterion. Because of its cost (one SEM-Gibbs run takes about as long as
# all the other methods together), BOS gets 4 runs of 150 SEM iterations (100 of burn-in).
BOS_RUNS <- 4; BOS_SEM <- 150; BOS_BURN <- 100
fit_bos <- function(s) {
  best <- NULL; best_icl <- -Inf
  for (r in seq_len(BOS_RUNS)) {
    ini <- if (r == 1) "kmeans" else "randomBurnin"
    b <- try(suppressWarnings(bosclust(x = s$Y, kr = G, m = M, nbSEM = BOS_SEM, nbSEMburn = BOS_BURN, nbindmini = 1,
                                       init = ini, percentRandomB = if (ini == "randomBurnin") 50 else 0)),
             silent = TRUE)
    if (inherits(b, "try-error") || length(b@zr) != nrow(s$Y) || !length(b@icl) || !is.finite(b@icl[1])) next
    if (b@icl[1] > best_icl) { best <- b; best_icl <- b@icl[1] }
  }
  if (is.null(best)) stop("no non-degenerate BOS solution")
  list(cl = best@zr, icl = best_icl)
}
fit_mlccub <- function(s) {
  f <- suppressMessages(fit_MLCCUB(s$Y, m = rep(M, J), K = G, EM_iter = NSTART))
  list(cl = f$class, loglik = f$LL)
}
fit_polca <- function(s, use_cov) {
  d <- as.data.frame(s$Y); names(d) <- paste0("y", 1:J); rhs <- "1"
  if (use_cov) { d <- cbind(d, s$W); rhs <- paste(colnames(s$W), collapse = "+") }
  fml <- as.formula(paste("cbind(", paste(names(d)[1:J], collapse = ","), ") ~", rhs))
  f <- poLCA(fml, d, nclass = G, nrep = NSTART, maxiter = 3000, verbose = FALSE, calc.se = FALSE)
  list(cl = f$predclass, loglik = f$llik)
}
fit_mclust <- function(s) list(cl = Mclust(s$Y, G = G, verbose = FALSE)$classification)

# ---- one data set ---------------------------------------------------------------------------------
run_one <- function(id, out_dir) {
  f_out <- file.path(out_dir, sprintf("sim_%04d.rds", id))
  if (file.exists(f_out)) return(invisible(readRDS(f_out)))
  dz <- DESIGN[DESIGN$id == id, ]; scen <- dz$scen; n <- dz$n
  set.seed(100000 + id); s <- gen_data(scen, n)
  rows <- list(); grid <- list()
  add <- function(method, cov, expr) {
    t0 <- Sys.time(); r <- try(expr, silent = TRUE); el <- as.numeric(Sys.time() - t0, units = "secs")
    ok <- !inherits(r, "try-error") && length(r$cl) == n
    rows[[length(rows) + 1]] <<- data.frame(id = id, scen = scen, n = n, rep = dz$rep, method = method, covariates = cov,
      ARI = if (ok) ari(as.vector(r$cl), s$cl) else NA, secs = el,
      loglik = if (ok && !is.null(r$loglik)) r$loglik else NA,
      error = if (ok) "" else if (inherits(r, "try-error")) conditionMessage(attr(r, "condition")) else "wrong length")
  }
  add("oracle", scen == "S2_cov", list(cl = oracle(scen, s)))
  covs <- if (scen == "S2_cov") c(FALSE, TRUE) else FALSE
  for (v in c("A", "B")) for (cv in covs) {
    t0 <- Sys.time()
    fits <- try(fit_urs_grid(s, v, cv, seed = 1000 * id + 10 * (v == "B") + cv), silent = TRUE)
    if (inherits(fits, "try-error")) { add(paste("URS", v), cv, stop(conditionMessage(attr(fits, "condition")))); next }
    rows[[length(rows) + 1]] <- data.frame(id = id, scen = scen, n = n, rep = dz$rep, method = paste("URS", v),
      covariates = cv, ARI = ari(fits[[G]]$cluster, s$cl), secs = fits[[G]]$secs, loglik = fits[[G]]$loglik, error = "")
    grid[[length(grid) + 1]] <- data.frame(id = id, scen = scen, n = n, rep = dz$rep, variant = v, covariates = cv,
      K = seq_along(fits), loglik = sapply(fits, `[[`, "loglik"), npar = sapply(fits, `[[`, "npar"),
      BIC = sapply(fits, `[[`, "BIC"), ICL = sapply(fits, `[[`, "ICL"), secs = sapply(fits, `[[`, "secs"))
  }
  set.seed(200000 + id); add("MLC-CUB", FALSE, fit_mlccub(s))
  for (cv in covs) { set.seed(300000 + id); add("clustord (POM)", cv, fit_clustord(s, cv)) }
  set.seed(400000 + id); add("ordinalClust (BOS)", FALSE, fit_bos(s))
  for (cv in covs) { set.seed(500000 + id); add("poLCA", cv, fit_polca(s, cv)) }
  add("mclust", FALSE, fit_mclust(s))
  res <- list(design = dz, ari = do.call(rbind, rows), grid = do.call(rbind, grid), session = names(sessionInfo()$otherPkgs))
  saveRDS(res, f_out)
  invisible(res)
}

# ---- command line ----------------------------------------------------------------------------------
if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  out_dir <- if (length(args) >= 3) args[3] else file.path(here, "results")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  if (length(args) >= 2) ids <- as.integer(args[1]):as.integer(args[2]) else {
    task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")); per <- as.integer(Sys.getenv("IDS_PER_TASK", "1"))
    ids <- ((task - 1) * per + 1):min(task * per, nrow(DESIGN))
  }
  for (id in ids) run_one(id, out_dir)
}
