# Application to the relational goods data

The data are the `relgoods` data of the R package `CUB`: the 10 relational goods items, for the
respondents with complete covariates and at most two missing ratings (n = 2292). The 12 covariates
(23 columns) are gender, age and the 10 other substantive covariates of the data set.

## Files

- `ursmix.R`: the URS mixture code used for the article.
- `run_relgoods_v2.R`: data preparation and all the fits; its header lists the modes. Fits are
  cached in `fits/`, so that an interrupted run can be resumed.
- `relgoods_pipeline.sh`: fits with the selected covariates, then stability and bootstrap of the
  model with the lowest ICL, run in parallel (`NJ` processes, 8 by default).
- `relgoods_diag.R`: fitted marginal and bivariate distributions, Kendall's tau-b and bivariate
  residuals (BVR) with their parametric bootstrap.
- `relgoods_v2_export.R`: `export_v2()` writes the CSV files describing a fitted model (profiles,
  clusters, effects of the covariates with standard errors, membership probabilities by age and
  gender, marginal and bivariate fit).
- `make_relgoods_v2_figs.py`: figures and tables of the article from these CSV files.

## Steps

Each fit uses 50 starts (3 k-means, 47 random soft partitions) of 10 GEM iterations, the 5 best
being continued to convergence and finished by a direct maximization (BFGS), for K up to 8, and 20
starts with the 3 best continued for K > 8, plus the split start from the solution with K - 1
clusters and, with covariates, the start from the solution without covariates.

    # models without covariates, K = 1, 2, ... until the BIC stopping rule
    Rscript run_relgoods_v2.R chain A nocov 1
    Rscript run_relgoods_v2.R chain B nocov 1
    # variant B with the 12 covariates (K = 1 to 4 in the article), starting point of the selection
    for K in 1 2 3 4; do Rscript run_relgoods_v2.R fit B cov $K; done
    # backward selection of the covariates by the BIC (variant B, K = 3), on 8 cores
    Rscript run_relgoods_v2.R select 8
    # models with the selected covariates, stability (10 seeds) and bootstrap of the BVR (100 replicates)
    nohup ./relgoods_pipeline.sh > pipeline.out 2>&1 &
    # MLC-CUB, K = 1 to 9, on the respondents without missing rating, and URS refitted on them
    Rscript run_relgoods_v2.R mlccub 1 9
    Rscript run_relgoods_v2.R urscc B nocov 6   # and likewise for the other URS models of the comparison

The computing time is long: in the article, one model with eight clusters and 50 starts took about
three hours on one core.

## Results

- `results/relgoods_v2_crit.csv`: log-likelihood, penalized log-likelihood, number of parameters,
  BIC, ICL and computing time of every fitted model (merged from `fits/crit_*.csv`).
- `results/select_steps.csv`: steps of the backward selection of the covariates.
- `results/relgoods_v2_mlccub.csv`: comparison with MLC-CUB.
- `results/export_A_sel_K03/`: outputs of `export_v2()` for the retained model (variant A, selected
  covariates, three clusters).
