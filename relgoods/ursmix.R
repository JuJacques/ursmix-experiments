# ursmix: finite mixtures of uncertainty rating scale (URS) models
# for clustering multivariate ordinal data (prototype).
#
# Model (class g, item j, individual i, categories 1..k_j):
#   log P(Y=r|g)/P(Y=r-1|g) = (beta0_jr + mu_gj) * exp(-tau_g(j) - z_i' gamma)
#   P(Z_i = g | w_i) = softmax_g(w_i' alpha_g), alpha_1 = 0
# Variant "A": tau_g common to items; variant "B": tau_gj item-specific.
# Constraints: mu_1j = 0, tau_1(j) = 0, thresholds common to classes.

lse_rows <- function(M) { m <- do.call(pmax, as.data.frame(M)); m + log(rowSums(exp(M - m))) }
# fast log-sum-exp for M = outer(s, A) with s > 0: row max is s * max(A)
lse_outer <- function(s, A) { mA <- max(A); s * mA + log(rowSums(exp(outer(s, A - mA)))) }

# ---- parameter (un)packing -------------------------------------------------
# Weak normal prior N(0, prior_sd^2) on the thresholds, locations and uncertainties (not on the
# covariate effects): the estimates are posterior modes, which keeps them finite when a cluster
# answers (almost) always the same category to an item. prior_sd = Inf gives maximum likelihood.
ursmix_dims <- function(k, G, variant, qz, prior_sd = getOption("ursmix.prior_sd", 5)) {
  J <- length(k)
  list(J = J, k = k, G = G, variant = variant, qz = qz, prior_sd = prior_sd,
       nb0 = sum(k - 1), nmu = J * (G - 1),
       ntau = if (G == 1) 0 else if (variant == "A") G - 1 else J * (G - 1))
}

unpack_item <- function(par, d) {
  J <- d$J; G <- d$G; pos <- 0
  b0 <- vector("list", J)
  for (j in seq_len(J)) { b0[[j]] <- par[pos + seq_len(d$k[j] - 1)]; pos <- pos + d$k[j] - 1 }
  mu <- matrix(0, G, J)
  if (G > 1) { mu[-1, ] <- par[pos + seq_len(d$nmu)]; pos <- pos + d$nmu }
  tau <- matrix(0, G, J)
  if (d$ntau > 0) {
    if (d$variant == "A") { tau[-1, ] <- par[pos + seq_len(G - 1)]; pos <- pos + G - 1 }
    else { tau[-1, ] <- par[pos + seq_len(d$ntau)]; pos <- pos + d$ntau }
  }
  gam <- if (d$qz > 0) par[pos + seq_len(d$qz)] else numeric(0)
  list(b0 = b0, mu = mu, tau = tau, gam = gam)
}

# ---- item log-probabilities ------------------------------------------------
# returns n x G matrix of sum_j log P(y_ij | g)  (NA responses skipped)
item_loglik <- function(p, Y, Z, d) {
  n <- nrow(Y); G <- d$G
  zg <- if (d$qz > 0) drop(Z %*% p$gam) else rep(0, n)
  L <- matrix(0, n, G)
  for (j in seq_len(d$J)) {
    obs <- !is.na(Y[, j]); y <- Y[obs, j]; kk <- d$k[j]
    for (g in seq_len(G)) {
      a <- p$b0[[j]] + p$mu[g, j]
      A <- c(0, cumsum(a))
      s <- exp(-p$tau[g, j] - zg[obs])
      L[obs, g] <- L[obs, g] + s * A[y] - lse_outer(s, A)
    }
  }
  L
}

upper_ones <- function(kk) { U <- matrix(0, kk, kk); U[lower.tri(U, diag = TRUE)] <- 1; U }  # (P %*% U)[, m] = sum_{l >= m} P_l

# expected complete-data loglik for item part and its gradient
# log-prior (up to a constant) of the item parameters
npen <- function(d) d$nb0 + d$nmu + d$ntau
log_prior <- function(par, d) if (is.finite(d$prior_sd)) -sum(par[seq_len(npen(d))]^2) / (2 * d$prior_sd^2) else 0
Q_item <- function(par, Tm, Y, Z, d) {
  p <- unpack_item(par, d)
  -sum(Tm * item_loglik(p, Y, Z, d)) - log_prior(par, d)
}

grad_item <- function(par, Tm, Y, Z, d) {
  p <- unpack_item(par, d); n <- nrow(Y); G <- d$G; J <- d$J
  zg <- if (d$qz > 0) drop(Z %*% p$gam) else rep(0, n)
  gb0 <- lapply(d$k, function(kk) numeric(kk - 1))
  gmu <- matrix(0, G, J); gtau <- matrix(0, G, J); ggam <- numeric(d$qz)
  for (j in seq_len(J)) {
    obs <- !is.na(Y[, j]); y <- Y[obs, j]; kk <- d$k[j]; nn <- length(y)
    Zo <- if (d$qz > 0) Z[obs, , drop = FALSE] else NULL
    for (g in seq_len(G)) {
      w <- Tm[obs, g]
      a <- p$b0[[j]] + p$mu[g, j]; A <- c(0, cumsum(a))
      s <- exp(-p$tau[g, j] - zg[obs])
      P <- exp(outer(s, A) - lse_outer(s, A))               # nn x kk
      # d/da_m (m=2..k): s * (1[y>=m] - P(Y>=m))
      Sge <- P %*% upper_ones(kk)                            # P(Y>=m), m = 1..kk
      Ige <- outer(y, 2:kk, ">=") * 1
      Da <- s * (Ige - Sge[, 2:kk, drop = FALSE])           # nn x (kk-1)
      wd <- colSums(w * Da)
      gb0[[j]] <- gb0[[j]] + wd
      gmu[g, j] <- gmu[g, j] + sum(wd)
      # d/d log s = s * (A_y - E[A]) ; d/dtau = -that
      dls <- s * (A[y] - drop(P %*% A))
      gtau[g, j] <- gtau[g, j] - sum(w * dls)
      if (d$qz > 0) ggam <- ggam - colSums(w * dls * Zo)
    }
  }
  out <- unlist(gb0)
  if (G > 1) out <- c(out, gmu[-1, ])
  if (d$ntau > 0) out <- c(out, if (d$variant == "A") rowSums(gtau)[-1] else gtau[-1, ])
  if (d$qz > 0) out <- c(out, ggam)
  if (is.finite(d$prior_sd)) out[seq_len(npen(d))] <- out[seq_len(npen(d))] - par[seq_len(npen(d))] / d$prior_sd^2
  -out
}

# ---- membership part -------------------------------------------------------
log_pi <- function(alpha, W, G) {
  E <- cbind(0, W %*% matrix(alpha, ncol(W), G - 1))
  E - lse_rows(E)
}
Q_alpha <- function(alpha, Tm, W, G) -sum(Tm * log_pi(alpha, W, G))
grad_alpha <- function(alpha, Tm, W, G) {
  P <- exp(log_pi(alpha, W, G))
  -as.vector(crossprod(W, (Tm - P)[, -1, drop = FALSE]))
}

# ---- EM ---------------------------------------------------------------------
ursmix_em <- function(Y, k, G, variant, W, Z, Tm, maxit = 300, tol = 1e-6,
                      par = NULL, alpha = NULL, mstep_it = 5) {
  qz <- if (is.null(Z)) 0 else ncol(Z)
  d <- ursmix_dims(k, G, variant, qz)
  npar_item <- d$nb0 + d$nmu + d$ntau + qz
  if (is.null(par)) par <- rep(0, npar_item)
  if (is.null(alpha)) alpha <- rep(0, ncol(W) * (G - 1))
  ll_old <- -Inf
  for (it in seq_len(maxit)) {
    # M-step (generalised: a few BFGS iterations, warm-started)
    if (G > 1) alpha <- optim(alpha, Q_alpha, grad_alpha, Tm = Tm, W = W, G = G,
                              method = "BFGS", control = list(maxit = mstep_it))$par
    par <- optim(par, Q_item, grad_item, Tm = Tm, Y = Y, Z = Z, d = d,
                 method = "BFGS", control = list(maxit = mstep_it))$par
    # E-step
    L <- item_loglik(unpack_item(par, d), Y, Z, d) + log_pi(alpha, W, G)
    l <- lse_rows(L); ll <- sum(l); lp <- ll + log_prior(par, d)
    Tm <- exp(L - l)
    if (abs(lp - ll_old) < tol * abs(lp)) break
    ll_old <- lp
  }
  list(par = par, alpha = alpha, Tm = Tm, loglik = ll, logpost = lp, iter = it, d = d)
}

# Direct maximisation of the log-posterior (BFGS with the analytic gradient) from an EM solution:
# the generalised EM algorithm slows down near the mode and its stopping rule can stop it far from
# it. W with intercept, Z centred. Returns a list in the format of ursmix_em.
polish_em <- function(em, Y, W, Z, maxit = 3000, reltol = 1e-12) {
  d <- em$d; G <- d$G; na <- ncol(W) * (G - 1); th0 <- c(em$alpha, em$par)
  op <- optim(th0, function(t) -ursmix_loglik_theta(t, Y, W, Z, d), function(t) -ursmix_grad_obs(t, Y, W, Z, d),
              method = "BFGS", control = list(maxit = maxit, reltol = reltol))
  alpha <- op$par[seq_len(na)]; par <- op$par[na + seq_len(length(op$par) - na)]
  L <- item_loglik(unpack_item(par, d), Y, Z, d) + log_pi(alpha, W, G); l <- lse_rows(L)
  list(par = par, alpha = alpha, Tm = exp(L - l), loglik = sum(l), logpost = sum(l) + log_prior(par, d),
       iter = em$iter, d = d, polish_iter = op$counts[2], polish_conv = op$convergence)
}

# Fit with multiple starts. Y: n x J integer matrix (1..k_j). W: membership
# covariates (intercept added), Z: uncertainty covariates (no intercept).
ursmix <- function(Y, G, variant = c("A", "B"), W = NULL, Z = NULL,
                   nstart = 8, short_it = 10, nbest = 1, maxit = 300, tol = 1e-6,
                   init = NULL, seed = NULL, k = NULL, polish = TRUE) {
  variant <- match.arg(variant)
  if (!is.null(seed)) set.seed(seed)
  Y <- as.matrix(Y); n <- nrow(Y)
  if (is.null(k)) k <- apply(Y, 2, max, na.rm = TRUE)
  W <- if (is.null(W)) matrix(1, n, 1) else cbind(1, as.matrix(W))
  if (!is.null(Z)) Z <- scale(as.matrix(Z), scale = FALSE)
  if (G == 1) {
    fit <- ursmix_em(Y, k, 1, variant, W, Z, matrix(1, n, 1), maxit = maxit, tol = tol)
  } else {
    # a start is list(Tm, par, alpha); par and alpha may be NULL (then estimated from Tm)
    mk <- function(T0, par = NULL, alpha = NULL) list(Tm = T0, par = par, alpha = alpha)
    starts <- list()
    Yf <- impute_median(Y)
    km <- kmeans(Yf, G, nstart = 5)$cluster
    starts[[1]] <- mk(diag(G)[km, ])
    # response-style start: k-means on each individual's mean and spread
    sty <- scale(cbind(rowMeans(Yf), apply(Yf, 1, sd)))
    starts[[2]] <- mk(diag(G)[kmeans(sty, G, nstart = 5)$cluster, ])
    # combined start
    starts[[3]] <- mk(diag(G)[kmeans(cbind(scale(Yf), sty), G, nstart = 5)$cluster, ])
    # user start: a soft partition, or a list(Tm, par, alpha) such as split_start() returns
    if (!is.null(init)) starts <- c(list(if (is.list(init)) init else mk(init)), starts)
    while (length(starts) < nstart) {
      Tr <- matrix(rexp(n * G), n, G); starts[[length(starts) + 1]] <- mk(Tr / rowSums(Tr))
    }
    short <- lapply(starts, function(s0) ursmix_em(Y, k, G, variant, W, Z, s0$Tm, maxit = short_it,
                                                   tol = tol, par = s0$par, alpha = s0$alpha))
    # the nbest best short runs are continued to convergence (then polished); the best one is kept
    lp_short <- sapply(short, `[[`, "logpost")
    keep <- order(lp_short, decreasing = TRUE)[seq_len(min(nbest, length(short)))]
    cand <- lapply(short[keep], function(b) {
      f <- ursmix_em(Y, k, G, variant, W, Z, b$Tm, maxit = maxit, tol = tol, par = b$par, alpha = b$alpha)
      if (polish) f <- polish_em(f, Y, W, Z)
      f
    })
    lp_cand <- sapply(cand, `[[`, "logpost")
    fit <- cand[[which.max(lp_cand)]]
    fit$candidates <- list(logpost = lp_cand,
                           cluster = sapply(cand, function(f) max.col(f$Tm, ties.method = "first")))
    return(ursmix_finalize(fit, n, W, variant, G))
  }
  if (polish) fit <- polish_em(fit, Y, W, Z)
  ursmix_finalize(fit, n, W, variant, G)
}

# criteria, partition and parameters of a fit returned by ursmix_em (W includes the intercept)
ursmix_finalize <- function(fit, n, W, variant, G) {
  d <- fit$d
  npar <- d$nb0 + d$nmu + d$ntau + d$qz + ncol(W) * (G - 1)
  Tm <- fit$Tm
  ent <- -sum(Tm * log(pmax(Tm, 1e-300)))
  fit$npar <- npar
  fit$BIC <- -2 * fit$loglik + npar * log(n)
  fit$ICL <- fit$BIC + 2 * ent
  fit$cluster <- max.col(Tm, ties.method = "first")
  fit$params <- unpack_item(fit$par, d)
  fit$variant <- variant; fit$G <- G
  class(fit) <- "ursmix"
  fit
}

# ---- standard errors ---------------------------------------------------------
# Gradient of the observed log-likelihood at theta = c(alpha, par): by Fisher's identity, it is the
# gradient of the expected complete-data log-likelihood with the posterior probabilities computed
# at theta. W includes the intercept, Z is centred (as in ursmix).
ursmix_grad_obs <- function(theta, Y, W, Z, d) {
  G <- d$G; na <- ncol(W) * (G - 1)
  alpha <- theta[seq_len(na)]; par <- theta[na + seq_len(length(theta) - na)]
  L <- item_loglik(unpack_item(par, d), Y, Z, d) + log_pi(alpha, W, G)
  Tm <- exp(L - lse_rows(L))
  -c(if (G > 1) grad_alpha(alpha, Tm, W, G), grad_item(par, Tm, Y, Z, d))
}
ursmix_loglik_theta <- function(theta, Y, W, Z, d) {   # penalised log-likelihood (log-posterior)
  G <- d$G; na <- ncol(W) * (G - 1)
  alpha <- theta[seq_len(na)]; par <- theta[na + seq_len(length(theta) - na)]
  sum(lse_rows(item_loglik(unpack_item(par, d), Y, Z, d) + log_pi(alpha, W, G))) + log_prior(par, d)
}

# Covariance matrix of the maximum likelihood estimator, from the observed information: the Hessian
# is obtained by central finite differences of the analytic gradient of the observed log-likelihood.
# W, Z: the covariates given to ursmix (W without intercept, Z not centred).
ursmix_vcov <- function(fit, Y, W = NULL, Z = NULL, h = 1e-5) {
  Y <- as.matrix(Y); n <- nrow(Y)
  W <- if (is.null(W)) matrix(1, n, 1) else cbind(1, as.matrix(W))
  if (!is.null(Z)) Z <- scale(as.matrix(Z), scale = FALSE)
  d <- fit$d; theta <- c(fit$alpha, fit$par); p <- length(theta)
  H <- matrix(0, p, p)
  for (l in seq_len(p)) {
    e <- numeric(p); e[l] <- h * max(1, abs(theta[l]))
    H[, l] <- (ursmix_grad_obs(theta + e, Y, W, Z, d) - ursmix_grad_obs(theta - e, Y, W, Z, d)) / (2 * e[l])
  }
  H <- (H + t(H)) / 2
  V <- solve(-H)
  nm_alpha <- if (fit$G > 1) paste0("alpha[", rep(c("(Intercept)", colnames(W)[-1]), fit$G - 1), ",",
                                    rep(2:fit$G, each = ncol(W)), "]")
  dimnames(V) <- list(c(nm_alpha, paste0("par", seq_along(fit$par))), c(nm_alpha, paste0("par", seq_along(fit$par))))
  list(vcov = V, se = sqrt(pmax(diag(V), 0)), theta = theta, hessian = H,
       min_eigen = min(eigen(-H, symmetric = TRUE, only.values = TRUE)$values))
}

impute_median <- function(Y) {
  for (j in seq_len(ncol(Y))) Y[is.na(Y[, j]), j] <- median(Y[, j], na.rm = TRUE)
  Y
}

# pack item parameters (inverse of unpack_item)
pack_item <- function(p, variant) {
  G <- nrow(p$mu)
  c(unlist(p$b0),
    if (G > 1) as.vector(p$mu[-1, , drop = FALSE]),
    if (G > 1) { if (variant == "A") p$tau[-1, 1] else as.vector(p$tau[-1, , drop = FALSE]) },
    p$gam)
}

# Start for G + 1 clusters from a fit with G clusters: the largest cluster is split in two by
# k-means on the ratings of its members; the new cluster starts with the location, uncertainty and
# membership coefficients of the split cluster, its prior weight being halved between the two.
split_start <- function(fit, Y, W = NULL) {
  G <- fit$G; n <- nrow(Y); p <- fit$params; variant <- fit$variant
  W <- if (is.null(W)) matrix(1, n, 1) else cbind(1, as.matrix(W))
  c0 <- which.max(colSums(fit$Tm))
  memb <- which(fit$cluster == c0)
  Yf <- impute_median(as.matrix(Y))
  km <- kmeans(Yf[memb, , drop = FALSE], 2, nstart = 5)$cluster
  u <- rep(1, n); u[memb[km == 2]] <- 0
  Tm <- cbind(fit$Tm, 0)
  Tm[, G + 1] <- fit$Tm[, c0] * (1 - u); Tm[, c0] <- fit$Tm[, c0] * u
  p$mu <- rbind(p$mu, p$mu[c0, ]); p$tau <- rbind(p$tau, p$tau[c0, ])
  Afull <- cbind(matrix(0, ncol(W), 1), if (G > 1) matrix(fit$alpha, ncol(W), G - 1) else NULL)
  Afull <- cbind(Afull, Afull[, c0]); Afull[1, c(c0, G + 1)] <- Afull[1, c(c0, G + 1)] - log(2)
  Afull <- Afull - Afull[, 1]
  list(Tm = Tm, par = pack_item(p, variant), alpha = as.vector(Afull[, -1, drop = FALSE]))
}

# Start for a model with covariates from a fit without covariates (same G and variant):
# covariate effects start at zero
cov_start <- function(fit, dW, qz) {
  p <- fit$params; p$gam <- rep(0, qz)
  A <- matrix(0, dW + 1, fit$G - 1); A[1, ] <- fit$alpha
  list(Tm = fit$Tm, par = pack_item(p, fit$variant), alpha = as.vector(A))
}

# ---- simulation -------------------------------------------------------------
rursmix <- function(n, b0, mu, tau, gam = numeric(0), alpha = NULL,
                    W = NULL, Z = NULL, prob = NULL) {
  J <- length(b0); G <- nrow(mu); k <- sapply(b0, length) + 1
  if (is.null(prob)) {
    Wm <- cbind(1, W)
    E <- cbind(0, Wm %*% matrix(alpha, ncol(Wm), G - 1))
    P <- exp(E - lse_rows(E))
    cl <- apply(P, 1, function(pp) sample.int(G, 1, prob = pp))
  } else cl <- sample.int(G, n, replace = TRUE, prob = prob)
  zg <- if (length(gam)) drop(scale(Z, scale = FALSE) %*% gam) else rep(0, n)
  Y <- matrix(NA_integer_, n, J)
  for (j in seq_len(J)) for (g in seq_len(G)) {
    idx <- which(cl == g); if (!length(idx)) next
    A <- c(0, cumsum(b0[[j]] + mu[g, j]))
    s <- exp(-tau[g, j] - zg[idx])
    P <- exp(outer(s, A) - lse_outer(s, A))
    Y[idx, j] <- apply(P, 1, function(pp) sample.int(k[j], 1, prob = pp))
  }
  list(Y = Y, cl = cl)
}

ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  sc <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  e <- sa * sb / choose(n, 2); (sc - e) / ((sa + sb) / 2 - e)
}
