# Export of a fitted model of the second relgoods analysis (run_relgoods_v2.R) to CSV files used by
# the tables and figures of the article. Clusters are numbered by increasing mean expected rating.
# Usage: source("ursmix.R"); source("relgoods_diag.R"); source("relgoods_v2_export.R")
#        export_v2(fit, Y, W, Z, outdir, boot_files = NULL)   (W, Z: covariates without intercept, or NULL)

export_v2 <- function(fit, Y, W, Z, outdir, boot_files = NULL, se = TRUE) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  n <- nrow(Y); J <- ncol(Y); G <- fit$G; d <- fit$d; p <- fit$params
  kk <- d$k

  # ---- profiles at the mean of the uncertainty covariates (z centred: z'gamma = 0) ---------------
  prof <- expand.grid(cl = seq_len(G), item = seq_len(J))
  prof$expected <- prof$modal_prob <- prof$gini <- NA
  for (r in seq_len(nrow(prof))) {
    g <- prof$cl[r]; j <- prof$item[r]
    A <- c(0, cumsum(p$b0[[j]] + p$mu[g, j])); s <- exp(-p$tau[g, j])
    pr <- exp(s * A - max(s * A)); pr <- pr / sum(pr)
    prof$expected[r] <- sum(seq_along(pr) * pr)
    prof$modal_prob[r] <- max(pr)
    prof$gini[r] <- kk[j] / (kk[j] - 1) * (1 - sum(pr^2))
  }
  ord <- order(tapply(prof$expected, prof$cl, mean))          # ord[new] = old
  prof$cluster <- match(prof$cl, ord); prof$item_name <- colnames(Y)[prof$item]
  write.csv(prof[order(prof$cluster, prof$item), c("cluster", "item_name", "expected", "modal_prob", "gini")],
            file.path(outdir, "profiles.csv"), row.names = FALSE)

  # ---- standard errors --------------------------------------------------------------------------
  V <- if (se) ursmix_vcov(fit, Y, W, Z) else NULL
  na <- if (G > 1) ((if (is.null(W)) 0 else ncol(W)) + 1) * (G - 1) else 0
  se_par <- if (se) V$se[na + seq_along(fit$par)] else rep(NA, length(fit$par))
  se_alpha <- if (se && na > 0) V$se[seq_len(na)] else rep(NA, na)
  pos_tau <- d$nb0 + d$nmu                                    # position of the first tau in par

  # ---- clusters: proportions, sizes, uncertainty ------------------------------------------------
  post <- colMeans(fit$Tm); size <- tabulate(fit$cluster, G)
  tau_old <- if (fit$variant == "A") p$tau[, 1] else rowMeans(p$tau)
  tau_se_old <- rep(NA, G)
  if (fit$variant == "A" && G > 1) tau_se_old[-1] <- se_par[pos_tau + seq_len(G - 1)]
  cls <- data.frame(cluster = seq_len(G), old = ord, proportion = post[ord], size = size[ord],
                    tau = tau_old[ord], tau_se = tau_se_old[ord],
                    mean_expected = tapply(prof$expected, prof$cluster, mean),
                    mean_modal_prob = tapply(prof$modal_prob, prof$cluster, mean),
                    reference = ord == 1)
  write.csv(cls, file.path(outdir, "clusters.csv"), row.names = FALSE)

  # ---- covariate effects ------------------------------------------------------------------------
  if (!is.null(W) || !is.null(Z)) {
    cn <- c("(Intercept)", colnames(W))
    if (G > 1) {
      A <- matrix(fit$alpha, length(cn), G - 1); S <- matrix(se_alpha, length(cn), G - 1)
      eff <- do.call(rbind, lapply(2:G, function(g) data.frame(covariate = cn, cluster = match(g, ord),
                                                               estimate = A[, g - 1], se = S[, g - 1])))
      eff$part <- "membership"
    } else eff <- NULL
    gq <- if (d$qz > 0) data.frame(covariate = colnames(Z), cluster = NA, estimate = p$gam,
                                   se = se_par[length(fit$par) - d$qz + seq_len(d$qz)], part = "uncertainty") else NULL
    write.csv(rbind(eff, gq), file.path(outdir, "effects.csv"), row.names = FALSE)

    # average predicted membership probabilities by gender and age (other covariates as observed)
    ages <- seq(20, 80, by = 2); out <- NULL
    if (G > 1 && all(c("woman", "age10") %in% colnames(W))) for (w in 0:1) for (a in ages) {
      Xa <- W; Xa[, "woman"] <- w; Xa[, "age10"] <- (a - 40) / 10
      Pm <- exp(log_pi(fit$alpha, cbind(1, Xa), G))
      out <- rbind(out, data.frame(woman = w, age = a, cluster = match(seq_len(G), ord), prob = colMeans(Pm)))
    }
    write.csv(out, file.path(outdir, "membership_age_gender.csv"), row.names = FALSE)
  }

  # ---- observed and fitted distributions, bivariate residuals -----------------------------------
  mf <- marginal_fit(fit, Y, W, Z)
  write.csv(do.call(rbind, lapply(seq_len(J), function(j) data.frame(item = colnames(Y)[j], rating = seq_len(kk[j]),
                                                                    observed = mf[[j]][1, ], fitted = mf[[j]][2, ]))),
            file.path(outdir, "marginal_fit.csv"), row.names = FALSE)
  pf <- pair_fit(fit, Y, W, Z)
  pf$item_j <- colnames(Y)[pf$j]; pf$item_l <- colnames(Y)[pf$l]
  if (length(boot_files)) {
    B <- do.call(rbind, lapply(boot_files, function(f) readRDS(f)$bvr))
    pf$p_boot <- sapply(seq_len(nrow(pf)), function(r) (1 + sum(B[, r] >= pf$bvr[r])) / (1 + nrow(B)))
    pf$boot_mean <- colMeans(B); pf$B <- nrow(B)
    tot <- rowSums(B)
    attr_tot <- data.frame(stat = c("sum_bvr", "p_boot_sum", "B"),
                           value = c(sum(pf$bvr), (1 + sum(tot >= sum(pf$bvr))) / (1 + length(tot)), length(tot)))
    write.csv(attr_tot, file.path(outdir, "bvr_global.csv"), row.names = FALSE)
  }
  write.csv(pf, file.path(outdir, "pair_fit.csv"), row.names = FALSE)

  # ---- fit summary ------------------------------------------------------------------------------
  summ <- data.frame(variant = fit$variant, covariates = paste(colnames(W), collapse = " "), K = G, n = n, loglik = fit$loglik,
                     logpost = fit$logpost, npar = fit$npar, BIC = fit$BIC, ICL = fit$ICL,
                     min_eigen = if (se) V$min_eigen else NA,
                     max_grad = if (se) max(abs(ursmix_grad_obs(V$theta, Y, if (is.null(W)) matrix(1, n, 1) else cbind(1, W),
                                                                if (is.null(Z)) NULL else scale(Z, scale = FALSE), d))) else NA)
  write.csv(summ, file.path(outdir, "fit_summary.csv"), row.names = FALSE)
  invisible(list(order = ord, clusters = cls, pairs = pf))
}
