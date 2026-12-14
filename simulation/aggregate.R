options(stringsAsFactors = FALSE)  # same behaviour under R 3.6 and R >= 4.0
# Aggregates the files written by sim_full.R into summary tables.
# Usage: Rscript aggregate.R [results folder] [output folder]
args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else "results"
out_dir <- if (length(args) >= 2) args[2] else "summary"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

files <- list.files(res_dir, pattern = "^sim_[0-9]+\\.rds$", full.names = TRUE)
res <- lapply(files, readRDS)
ari <- do.call(rbind, lapply(res, `[[`, "ari"))
grid <- do.call(rbind, lapply(res, `[[`, "grid"))
cat(length(files), "data sets read\n")
write.csv(ari, file.path(out_dir, "sim_ari_rows.csv"), row.names = FALSE)
write.csv(grid, file.path(out_dir, "sim_grid_rows.csv"), row.names = FALSE)

# 1. partitions at the true K: mean and standard deviation of the ARI, failures, computing time
key <- c("scen", "n", "method", "covariates")
ari_sum <- do.call(rbind, lapply(split(ari, ari[key], drop = TRUE), function(d) data.frame(
  d[1, key], reps = nrow(d), failures = sum(is.na(d$ARI)), ARI_mean = mean(d$ARI, na.rm = TRUE),
  ARI_sd = sd(d$ARI, na.rm = TRUE), secs_median = median(d$secs))))
ari_sum <- ari_sum[order(ari_sum$scen, ari_sum$n, -ari_sum$ARI_mean), ]
write.csv(ari_sum, file.path(out_dir, "sim_ari_summary.csv"), row.names = FALSE)

# check: the oracle must have the highest mean ARI in each scenario and sample size
chk <- do.call(rbind, lapply(split(ari_sum, ari_sum[c("scen", "n")], drop = TRUE), function(d) data.frame(
  scen = d$scen[1], n = d$n[1], oracle = max(d$ARI_mean[d$method == "oracle"]),
  best_other = max(d$ARI_mean[d$method != "oracle"]),
  best_method = d$method[d$method != "oracle"][which.max(d$ARI_mean[d$method != "oracle"])])))
chk$oracle_is_upper_bound <- chk$oracle >= chk$best_other - 1e-9
write.csv(chk, file.path(out_dir, "sim_oracle_check.csv"), row.names = FALSE)

# 2. choice of K and of the variant, by BIC and by ICL
sel <- do.call(rbind, lapply(split(grid, grid[c("id", "covariates")], drop = TRUE), function(d) {
  one <- function(crit, variants) { e <- d[d$variant %in% variants, ]; e[which.min(e[[crit]]), c("variant", "K")] }
  do.call(rbind, lapply(c("BIC", "ICL"), function(crit) data.frame(
    id = d$id[1], scen = d$scen[1], n = d$n[1], covariates = d$covariates[1], criterion = crit,
    K_A = one(crit, "A")$K, K_B = one(crit, "B")$K, variant_joint = one(crit, c("A", "B"))$variant,
    K_joint = one(crit, c("A", "B"))$K)))
}))
write.csv(sel, file.path(out_dir, "sim_selection_rows.csv"), row.names = FALSE)
true_variant <- c(S1_noCov = "A", S2_cov = "A", S3_itemB = "B")
ksum <- do.call(rbind, lapply(split(sel, sel[c("scen", "n", "covariates", "criterion")], drop = TRUE), function(d) data.frame(
  d[1, c("scen", "n", "covariates", "criterion")], reps = nrow(d),
  pct_K3_A = 100 * mean(d$K_A == 3), pct_K3_B = 100 * mean(d$K_B == 3), pct_K3_joint = 100 * mean(d$K_joint == 3),
  pct_variant_A = 100 * mean(d$variant_joint == "A"),
  pct_true_variant = if (d$scen[1] %in% names(true_variant)) 100 * mean(d$variant_joint == true_variant[d$scen[1]]) else NA,
  K_joint_distribution = paste(sprintf("%d:%d", 1:6, tabulate(d$K_joint, 6)), collapse = " "))))
write.csv(ksum, file.path(out_dir, "sim_selection_summary.csv"), row.names = FALSE)
print(ari_sum, digits = 3, row.names = FALSE); print(chk, row.names = FALSE); print(ksum, digits = 3, row.names = FALSE)
