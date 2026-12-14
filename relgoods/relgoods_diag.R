# Diagnostics of a fitted URS mixture (code of R/ursmix.R): fitted marginal and bivariate
# distributions of the items, bivariate residuals (BVR), Kendall's tau-b, parametric bootstrap.
# W and Z are the covariate matrices without intercept and not centred (as given to ursmix), or NULL.

prep_WZ <- function(fit, W, Z, n) {
  list(Wm = if (is.null(W)) matrix(1, n, 1) else cbind(1, W),
       Zc = if (is.null(Z) || fit$d$qz == 0) NULL else scale(Z, scale = FALSE))
}

# prior membership probabilities (n x G) and, for each item, a list over clusters of the n x m_j
# matrices of category probabilities
model_probs <- function(fit, n, W = NULL, Z = NULL) {
  m <- prep_WZ(fit, W, Z, n); d <- fit$d; p <- fit$params
  PI <- if (d$G == 1) matrix(1, n, 1) else exp(log_pi(fit$alpha, m$Wm, d$G))
  zg <- if (d$qz > 0) drop(m$Zc %*% p$gam) else rep(0, n)
  P <- lapply(seq_len(d$J), function(j) lapply(seq_len(d$G), function(g) {
    A <- c(0, cumsum(p$b0[[j]] + p$mu[g, j])); s <- exp(-p$tau[g, j] - zg)
    exp(outer(s, A) - lse_outer(s, A))
  }))
  list(PI = PI, P = P)
}

# observed and fitted frequencies of each item (list of 2 x m_j matrices)
marginal_fit <- function(fit, Y, W = NULL, Z = NULL) {
  n <- nrow(Y); mp <- model_probs(fit, n, W, Z)
  lapply(seq_len(ncol(Y)), function(j) {
    obs <- !is.na(Y[, j]); kk <- fit$d$k[j]
    fitted <- Reduce(`+`, lapply(seq_len(fit$d$G), function(g) colSums(mp$PI[obs, g] * mp$P[[j]][[g]][obs, , drop = FALSE])))
    rbind(observed = tabulate(Y[obs, j], kk), fitted = fitted)
  })
}

tau_b <- function(T) {                       # Kendall's tau-b of a two-way table
  p <- T / sum(T); a <- nrow(p); b <- ncol(p); P <- 0; Q <- 0
  for (i in seq_len(a - 1)) for (j in seq_len(b)) if (p[i, j] > 0) {
    if (j < b) P <- P + p[i, j] * sum(p[(i + 1):a, (j + 1):b])
    if (j > 1) Q <- Q + p[i, j] * sum(p[(i + 1):a, 1:(j - 1)])
  }
  2 * (P - Q) / sqrt((1 - sum(rowSums(p)^2)) * (1 - sum(colSums(p)^2)))
}

# for each pair of items: BVR (Pearson X2 between observed and fitted bivariate tables) and
# Kendall's tau-b of both tables
pair_fit <- function(fit, Y, W = NULL, Z = NULL) {
  n <- nrow(Y); J <- ncol(Y); mp <- model_probs(fit, n, W, Z); out <- NULL
  for (j in 1:(J - 1)) for (l in (j + 1):J) {
    obs <- !is.na(Y[, j]) & !is.na(Y[, l]); kj <- fit$d$k[j]; kl <- fit$d$k[l]
    O <- table(factor(Y[obs, j], 1:kj), factor(Y[obs, l], 1:kl))
    E <- Reduce(`+`, lapply(seq_len(fit$d$G), function(g)
      crossprod(mp$PI[obs, g] * mp$P[[j]][[g]][obs, , drop = FALSE], mp$P[[l]][[g]][obs, , drop = FALSE])))
    out <- rbind(out, data.frame(j = j, l = l, bvr = sum((O - E)^2 / E),
                                 tau_obs = tau_b(unclass(O)), tau_fit = tau_b(E)))
  }
  out
}

# one parametric bootstrap replicate: data simulated from the fit (same covariates, same missing
# ratings), model re-estimated from the fitted parameters, BVR recomputed
boot_one <- function(fit, Y, W = NULL, Z = NULL) {
  n <- nrow(Y); p <- fit$params; d <- fit$d
  prob <- if (d$G == 1) 1 else if (is.null(W)) as.vector(exp(log_pi(fit$alpha, matrix(1, 1, 1), d$G))) else NULL
  sim <- rursmix(n, p$b0, p$mu, p$tau, gam = p$gam, alpha = fit$alpha,
                 W = W, Z = if (d$qz > 0) Z else NULL, prob = prob)
  Ys <- sim$Y; Ys[is.na(Y)] <- NA
  m <- prep_WZ(fit, W, Z, n)
  L <- item_loglik(p, Ys, m$Zc, d) + (if (d$G == 1) 0 else log_pi(fit$alpha, m$Wm, d$G))
  Tm <- exp(L - lse_rows(L))
  em <- ursmix_em(Ys, d$k, d$G, fit$variant, m$Wm, m$Zc, Tm, maxit = 300, tol = 1e-6,
                  par = fit$par, alpha = fit$alpha)
  f <- ursmix_finalize(polish_em(em, Ys, m$Wm, m$Zc), n, m$Wm, fit$variant, d$G)
  pf <- pair_fit(f, Ys, W, Z)
  list(bvr = pf$bvr, ari_true = ari(f$cluster, sim$cl), loglik = f$loglik)
}
