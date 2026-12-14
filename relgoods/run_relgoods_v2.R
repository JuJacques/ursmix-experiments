# relgoods, second analysis: the 10 relational-goods items, respondents with complete covariates and
# at most two missing ratings (n = 2292). Covariate sets: "nocov"; "cov", the 12 covariates (gender,
# age and the 10 other substantive covariates of the data set, 23 columns), on the memberships and on
# the uncertainty; "sel", the covariates kept by a backward selection with the BIC (mode "select").
# Each fit: 50 starts (3 k-means, 47 random soft partitions) of 10 GEM iterations for K <= 8, the 5
# best continued to convergence and polished by BFGS; 20 starts and the 3 best for K > 8. Plus the
# split start from the K - 1 solution and, with covariates, the start from the solution without
# covariates. The best penalised log-likelihood is kept. Fits are cached in fits/.
#
# Modes (from this folder):
#   Rscript run_relgoods_v2.R chain A nocov 10     # K = 10, 11, ... until the BIC stopping rule
#   Rscript run_relgoods_v2.R fit A sel 5          # one fit
#   Rscript run_relgoods_v2.R refine A sel 1 14    # split / no-covariate starts, in increasing K
#   Rscript run_relgoods_v2.R select 8             # backward selection of the covariates, 8 cores
#   Rscript run_relgoods_v2.R stab A sel 4 1 10    # stability: multi-start fit with seeds 1..10
#   Rscript run_relgoods_v2.R boot A sel 4 1 5     # parametric bootstrap replicates 1..5
#   Rscript run_relgoods_v2.R mlccub 1 9           # MLC-CUB on the respondents without missing rating
#   Rscript run_relgoods_v2.R urscc A sel 4        # URS refitted on the same respondents
args <- commandArgs(trailingOnly = TRUE)
lib <- Sys.getenv("URSMIX_RLIB"); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
source("ursmix.R")
dir.create("fits", showWarnings = FALSE)

# ---- data ---------------------------------------------------------------------------------------
make_data <- function() {
  data(relgoods, package = "CUB", envir = environment())
  it <- c("WalkOut", "Parents", "MeetRelatives", "Association", "RelFriends", "RelNeighbours",
          "NeedHelp", "Environment", "Safety", "EndofMonth")
  covs <- c("Family", "year.12", "EducationDegree", "MaritalStatus", "residence", "Smoking",
            "WalkAlone", "job", "PlaySport", "pets")
  r <- relgoods[!is.na(relgoods$Gender) & !is.na(relgoods$BirthYear), ]
  r <- r[rowSums(!is.na(r[, it])) >= 8, ]
  n_before <- nrow(r)
  r <- r[complete.cases(r[, covs]), ]
  df <- data.frame(woman = as.numeric(r$Gender == 1), age10 = (2014 - r$BirthYear - 40) / 10,
                   family = r$Family - 4, child12 = r$year.12,
                   educ = factor(r$EducationDegree), marital = factor(r$MaritalStatus),
                   resid = factor(pmin(r$residence, 4)), smoker = r$Smoking,
                   walkalone = r$WalkAlone, job = factor(r$job), sport = factor(r$PlaySport),
                   pets = r$pets)
  X <- model.matrix(~ ., df)[, -1, drop = FALSE]
  list(Y = as.matrix(r[, it]), X = X, df = df, id = r$ID, n_before = n_before)
}
if (!file.exists("fits/data_v2.rds")) saveRDS(make_data(), "fits/data_v2.rds")
D <- readRDS("fits/data_v2.rds")
Y <- D$Y; X <- D$X; n <- nrow(Y); kk <- apply(Y, 2, max, na.rm = TRUE)
# covariates (units of the selection) and their columns in X
UNITS <- lapply(c(woman = "woman", age = "age10", family = "family", child12 = "child12",
                  educ = "educ", marital = "marital", resid = "resid", smoker = "smoker",
                  walkalone = "walkalone", job = "job", sport = "sport", pets = "pets"),
                function(u) grep(paste0("^", u), colnames(X), value = TRUE))

# covariate matrices of a set: list(W = membership columns, Z = uncertainty columns), NULL if none
covset <- function(cs) {
  if (cs == "nocov") return(list(W = NULL, Z = NULL))
  if (cs == "cov") return(list(W = X, Z = X))
  s <- readRDS(sprintf("fits/covset_%s.rds", cs))
  list(W = if (length(s$W)) X[, s$W, drop = FALSE] else NULL,
       Z = if (length(s$Z)) X[, s$Z, drop = FALSE] else NULL)
}

# ---- fits -----------------------------------------------------------------------------------------
fit_path <- function(v, cs, K) sprintf("fits/rg_%s_%s_K%02d.rds", v, cs, K)
nstart_rule <- function(K) if (K <= 8) c(50, 5) else c(20, 3)

run_from <- function(s0, v, K, W, Z, Yd = Y, maxit = 300) {   # one start continued to convergence, then polished
  nd <- nrow(Yd)
  Wm <- if (is.null(W)) matrix(1, nd, 1) else cbind(1, W)
  Zc <- if (is.null(Z)) NULL else scale(Z, scale = FALSE)
  em <- ursmix_em(Yd, kk, K, v, Wm, Zc, s0$Tm, maxit = maxit, tol = 1e-6, par = s0$par, alpha = s0$alpha)
  ursmix_finalize(polish_em(em, Yd, Wm, Zc), nd, Wm, v, K)
}

other_starts <- function(v, cs, K) {
  WZ <- covset(cs); s <- list()
  if (K > 1 && file.exists(fit_path(v, cs, K - 1)))
    s$split <- split_start(readRDS(fit_path(v, cs, K - 1)), Y, WZ$W)
  if (cs != "nocov" && K > 1 && file.exists(fit_path(v, "nocov", K)))
    s$nocov <- cov_start(readRDS(fit_path(v, "nocov", K)), NCOL(WZ$W) * !is.null(WZ$W), NCOL(WZ$Z) * !is.null(WZ$Z))
  s
}

try_others <- function(f, v, cs, K) {
  WZ <- covset(cs); st <- other_starts(v, cs, K); changed <- FALSE
  for (s in names(st)) {
    g <- tryCatch(run_from(st[[s]], v, K, WZ$W, WZ$Z), error = function(e) NULL)
    if (!is.null(g)) {
      f$other_starts[[s]] <- g$logpost
      if (g$logpost > f$logpost + 1e-6) {
        g$candidates <- f$candidates; g$other_starts <- f$other_starts; g$nstart <- f$nstart
        g$secs <- f$secs; f <- g; f$start <- s; changed <- TRUE
      }
    }
  }
  list(fit = f, changed = changed)
}

fit_one <- function(v, cs, K, seed = NULL) {
  p <- fit_path(v, cs, K)
  if (file.exists(p)) return(readRDS(p))
  t0 <- Sys.time(); WZ <- covset(cs); ns <- nstart_rule(K)
  if (is.null(seed)) seed <- 1000 + 100 * (v == "B") + 50 * (cs != "nocov") + K
  f <- ursmix(Y, K, v, W = WZ$W, Z = WZ$Z, nstart = if (K == 1) 1 else ns[1], nbest = ns[2], seed = seed)
  f$start <- "multi"; f$nstart <- ns
  f <- try_others(f, v, cs, K)$fit
  f$secs <- as.numeric(Sys.time() - t0, units = "secs")
  saveRDS(f, p)
  cat(format(Sys.time(), "%d %H:%M"), v, cs, "K =", K, "BIC =", round(f$BIC, 1), "ICL =", round(f$ICL, 1),
      "start:", f$start, "secs:", round(f$secs), "\n")
  f
}

crit_table <- function(v, cs) {
  Ks <- sort(as.integer(sub(".*_K(\\d+)\\.rds$", "\\1", Sys.glob(sprintf("fits/rg_%s_%s_K*.rds", v, cs)))))
  do.call(rbind, lapply(Ks, function(K) { f <- readRDS(fit_path(v, cs, K))
    data.frame(variant = v, covset = cs, K = K, loglik = f$loglik, logpost = f$logpost, npar = f$npar,
               BIC = f$BIC, ICL = f$ICL, start = f$start, secs = f$secs) }))
}

if (length(args) >= 4 && args[1] == "chain") {
  v <- args[2]; cs <- args[3]
  for (K in as.integer(args[4]):25) {
    fit_one(v, cs, K); tb <- crit_table(v, cs)
    if (K >= 8 && K - tb$K[which.min(tb$BIC)] >= 2) break
  }
  write.csv(crit_table(v, cs), sprintf("fits/crit_%s_%s.csv", v, cs), row.names = FALSE)
}
if (length(args) >= 4 && args[1] == "fit") invisible(fit_one(args[2], args[3], as.integer(args[4])))
if (length(args) >= 5 && args[1] == "refine") {
  v <- args[2]; cs <- args[3]
  for (K in as.integer(args[4]):as.integer(args[5])) {
    if (!file.exists(fit_path(v, cs, K))) next
    r <- try_others(readRDS(fit_path(v, cs, K)), v, cs, K)
    if (r$changed) { saveRDS(r$fit, fit_path(v, cs, K)); cat("refine", v, cs, K, "->", r$fit$start, round(r$fit$BIC, 1), "\n") }
  }
  write.csv(crit_table(v, cs), sprintf("fits/crit_%s_%s.csv", v, cs), row.names = FALSE)
}

# ---- backward selection of the covariates with the BIC --------------------------------------------
# From the variant B with K = 3 and the 12 covariates (on the memberships and on the uncertainty),
# each step removes the covariate (all its columns), from the memberships or from the uncertainty,
# whose removal decreases the BIC most; each candidate is estimated from the current estimate.
if (length(args) >= 2 && args[1] == "select") {
  library(parallel); nc <- as.integer(args[2])
  v <- Sys.getenv("SELECT_V", "B"); K <- as.integer(Sys.getenv("SELECT_K", "3")); maxsteps <- as.integer(Sys.getenv("SELECT_MAXSTEPS", "100"))
  f <- readRDS(fit_path(v, "cov", K)); Wc <- colnames(X); Zc <- colnames(X); steps <- NULL
  refit_drop <- function(f, Wc, Zc, Wn, Zn) {
    A <- matrix(f$alpha, length(Wc) + 1, K - 1); A <- A[c(TRUE, Wc %in% Wn), , drop = FALSE]
    p <- f$params; p$gam <- p$gam[Zc %in% Zn]
    s0 <- list(Tm = f$Tm, par = pack_item(p, v), alpha = as.vector(A))
    g <- run_from(s0, v, K, if (length(Wn)) X[, Wn, drop = FALSE] else NULL,
                  if (length(Zn)) X[, Zn, drop = FALSE] else NULL, maxit = 20)   # then direct maximization
    g$Wn <- Wn; g$Zn <- Zn; g
  }
  steps <- data.frame(step = 0, removed = "-", part = "-", BIC = f$BIC, logpost = f$logpost, npar = f$npar)
  repeat {
    if (nrow(steps) > maxsteps) break
    cand <- c(lapply(names(UNITS), function(u) if (any(UNITS[[u]] %in% Wc)) list(u = u, part = "membership")),
              lapply(names(UNITS), function(u) if (any(UNITS[[u]] %in% Zc)) list(u = u, part = "uncertainty")))
    cand <- Filter(Negate(is.null), cand)
    if (!length(cand)) break
    res <- mclapply(cand, function(cd) tryCatch({
      Wn <- if (cd$part == "membership") setdiff(Wc, UNITS[[cd$u]]) else Wc
      Zn <- if (cd$part == "uncertainty") setdiff(Zc, UNITS[[cd$u]]) else Zc
      refit_drop(f, Wc, Zc, Wn, Zn) }, error = function(e) NULL), mc.cores = nc)
    bic <- sapply(res, function(g) if (is.null(g)) Inf else g$BIC)
    b <- which.min(bic)
    cat(format(Sys.time(), "%d %H:%M"), "step", nrow(steps), ": best removal", cand[[b]]$u, cand[[b]]$part,
        "BIC", round(bic[b], 1), "(current", round(f$BIC, 1), ")\n")
    if (bic[b] >= f$BIC) break
    f <- res[[b]]; Wc <- f$Wn; Zc <- f$Zn
    steps <- rbind(steps, data.frame(step = nrow(steps), removed = cand[[b]]$u, part = cand[[b]]$part,
                                     BIC = f$BIC, logpost = f$logpost, npar = f$npar))
    write.csv(steps, "fits/select_steps.csv", row.names = FALSE)
  }
  write.csv(steps, "fits/select_steps.csv", row.names = FALSE)
  saveRDS(list(W = Wc, Z = Zc), "fits/covset_sel.rds"); saveRDS(f, "fits/select_final_B_K03.rds")
  cat("selected: membership", Wc, "| uncertainty", Zc, "\n")
}

# ---- stability: the multi-start estimation repeated with other seeds ----------------------------
if (length(args) >= 6 && args[1] == "stab") {
  v <- args[2]; cs <- args[3]; K <- as.integer(args[4]); WZ <- covset(cs); ns <- nstart_rule(K)
  for (r in as.integer(args[5]):as.integer(args[6])) {
    p <- sprintf("fits/stab_%s_%s_K%02d_r%02d.rds", v, cs, K, r)
    if (file.exists(p)) next
    t0 <- Sys.time()
    f <- ursmix(Y, K, v, W = WZ$W, Z = WZ$Z, nstart = ns[1], nbest = ns[2], seed = 5000 + r)
    saveRDS(list(r = r, logpost = f$logpost, loglik = f$loglik, BIC = f$BIC, ICL = f$ICL,
                 cluster = f$cluster, candidates = f$candidates,
                 secs = as.numeric(Sys.time() - t0, units = "secs")), p)
    cat(format(Sys.time(), "%d %H:%M"), "stab", v, cs, K, "rep", r, "logpost", round(f$logpost, 2), "\n")
  }
}

# ---- parametric bootstrap of the bivariate residuals --------------------------------------------
if (length(args) >= 6 && args[1] == "boot") {
  source("relgoods_diag.R")
  v <- args[2]; cs <- args[3]; K <- as.integer(args[4]); WZ <- covset(cs)
  fit <- readRDS(fit_path(v, cs, K))
  for (b in as.integer(args[5]):as.integer(args[6])) {
    p <- sprintf("fits/boot_%s_%s_K%02d_b%03d.rds", v, cs, K, b)
    if (file.exists(p)) next
    set.seed(7000 + b); t0 <- Sys.time()
    res <- boot_one(fit, Y, WZ$W, WZ$Z)
    res$secs <- as.numeric(Sys.time() - t0, units = "secs"); saveRDS(res, p)
    cat(format(Sys.time(), "%d %H:%M"), "boot", v, cs, K, "rep", b, "\n")
  }
}

# ---- MLC-CUB (CUBClustR, package defaults: 10 random starts) on the respondents without missing
# ratings, and URS models refitted on the same respondents from their estimates --------------------
cc <- which(complete.cases(Y))
if (length(args) >= 3 && args[1] == "mlccub") {
  suppressMessages(library(CUBClustR))
  Yc <- Y[cc, ]; ncc <- nrow(Yc); J <- ncol(Yc)
  for (G in as.integer(args[2]):as.integer(args[3])) {
    p <- sprintf("fits/mlccub_K%02d.rds", G)
    if (file.exists(p)) next
    set.seed(200 + G); t0 <- Sys.time()
    f <- suppressMessages(fit_MLCCUB(Yc, m = kk, K = G))
    f$secs <- as.numeric(Sys.time() - t0, units = "secs")
    f$npar <- G * J * 2 + (G - 1)                                 # as in compare_MLCCUB_models
    f$BIC <- -2 * f$LL + f$npar * log(ncc); f$n <- ncc
    saveRDS(f, p)
    cat(format(Sys.time(), "%d %H:%M"), "MLC-CUB K =", G, "BIC =", round(f$BIC, 1), "secs", round(f$secs), "\n")
  }
}
if (length(args) >= 4 && args[1] == "urscc") {
  v <- args[2]; cs <- args[3]; K <- as.integer(args[4]); WZ <- covset(cs)
  p <- sprintf("fits/urscc_%s_%s_K%02d.rds", v, cs, K)
  if (!file.exists(p)) {
    f0 <- readRDS(fit_path(v, cs, K))
    s0 <- list(Tm = f0$Tm[cc, , drop = FALSE], par = f0$par, alpha = f0$alpha)
    f <- run_from(s0, v, K, if (is.null(WZ$W)) NULL else WZ$W[cc, , drop = FALSE],
                  if (is.null(WZ$Z)) NULL else WZ$Z[cc, , drop = FALSE], Yd = Y[cc, ])
    f$cc <- cc; saveRDS(f, p)
  }
}
