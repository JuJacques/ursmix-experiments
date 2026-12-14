# Simulation study: mixtures of URS models vs. existing clustering methods for ordinal data

Design: 6 scenarios x 3 sample sizes (n = 200, 500, 1000) x 100 replicates = 1800 data sets,
J = 12 items with 5 categories, K = 3 clusters.

| Scenario | Data-generating model | Favours |
|---|---|---|
| S1_noCov | URS mixture, variant A, no covariates | URS A |
| S2_cov | URS mixture, variant A, covariates on membership and uncertainty | URS with covariates |
| S3_itemB | URS mixture, variant B (item-specific uncertainty) | URS B |
| S4_POM | latent-class proportional odds model | clustord |
| S5_CUB | MLC-CUB model | MLC-CUB |
| S6_BOS | BOS model | ordinalClust |

Methods (at the true K = 3): URS A and B (with and without covariates in S2), MLC-CUB (CUBClustR),
clustord (POM, with and without covariates in S2), ordinalClust (BOS), poLCA (with and without
covariates in S2), mclust (ratings treated as continuous), and the oracle MAP rule with the true
parameters. For URS A and B, K = 1, ..., 6 is also fitted, to evaluate the choice of K and of the
variant by BIC and ICL.

Common rules: 8 initializations for every method that uses several, except ordinalClust (BOS),
whose SEM-Gibbs runs are much slower: one k-means run and 3 "randomBurnin" runs of 150 iterations
(100 of burn-in), the run with the highest finite ICL being retained. The URS mixtures are estimated
at the posterior mode under a weak N(0, 5^2) prior on thresholds, locations and uncertainties, which
keeps the estimates finite when a cluster always gives the same rating to an item. Likelihood-based stopping
rule of relative size 1e-6 or the closest equivalent; at most 300 iterations (1500 for the plain EM of
MLC-CUB, 3000 for poLCA); computing times recorded.

## Files

- `sim_full.R`: design, data generation, methods, `run_one(id)` (one data set, one file
  `results/sim_XXXX.rds`; finished data sets are skipped).
- `ursmix.R`: the URS mixture code used by the study.
- `bos_gen.R`: simulation from the BOS model.
- `run_local.sh`: the whole study on one multi-core machine, without a scheduler (used for the article).
- `run_array.sh`: SLURM array job (one data set per task), for a cluster where SLURM is usable.
- `aggregate.R`: summary tables from the `results` folder.
- `make_sim_outputs.py`: LaTeX tables and figure of the article from the `summary` folder.

## Requirements

R with the packages clustord, ordinalClust, poLCA, mclust and CUBClustR (not on CRAN; install it from
its source archive with `R CMD INSTALL`). To use packages installed in a personal library, set
`URSMIX_RLIB` to its path. The pilot used R 4.5.3, clustord 2.0.1, ordinalClust 1.3.5.1, CUB 1.1.5,
CUBClustR 1.0.0, poLCA 1.6.0.2 and mclust 6.1.4.

On the server used for the article (Debian 9, whose R is 3.6.3), the same versions are installed in
the user's account, without root: micromamba in `~/.local/bin`, a conda-forge environment `ursmix` in `~/micromamba/envs/ursmix`
(R 4.5.3 and compilers), then clustord, ordinalClust, CUB and CUBClustR built from source
(`install_r.sh`, `install_pkgs.sh`). `run_local.sh` uses this environment.

## Running

    # one data set, or a range of ids (1 to 1800)
    Rscript sim_full.R 1 1
    # the whole study on one machine (38 processes on a 40-core server), from this folder
    nohup ./run_local.sh 38 > run_local.out 2>&1 &
    # or, on a SLURM cluster
    sbatch run_array.sh
    # then
    Rscript aggregate.R results summary
    # tables and figure of the article (Python 3 with pandas and matplotlib)
    python make_sim_outputs.py summary PAPER_FOLDER

The `summary` folder holds the summaries of the 1800 data sets used in the article.

## Computing time

In the pilot (2 replicates per scenario at n = 200, on a shared machine with 2 cores and 3 to 4
concurrent processes), one data set took about 7 to 8 minutes (17 minutes in S2, where several
methods are run with and without covariates); clustord took 37% of the time, the URS fits for
K = 1, ..., 6 32%, and ordinalClust 26%. The time grows roughly linearly with n, so that the full
study needs a few hundred core-hours; with one data set per task, the longest tasks (S2, n = 1000)
should stay well below the 4-hour limit of `run_array.sh`.

Since the pilot, every URS fit is finished by a direct maximisation of the log-posterior (BFGS from
the EM solution, see `polish_em` in `ursmix.R`), as in the real-data analyses. On the same machine, a
full run of data set 1 (S1, n = 200) with this version took 7.7 minutes, of which 45 s for the URS A
fits (K = 1 to 6) and 128 s for the URS B fits, so that the cost of the study is essentially unchanged.

On the 40-core server used for the article (38 processes), the data sets with n = 1000 took 1 h 40 min in median and up to
4 h: clustord takes about 25 min per fit (8 starts) without covariates, and 70 to 85 min with or
without covariates in S2, against about 1 min for the URS fits at the true K. The time therefore
grows much faster than linearly with n, and the full study needs about 1,300 core-hours
(the data sets are run from the largest to the smallest n).
