# Code of the experiments of "Model-based clustering of multivariate rating data with mixtures of uncertainty rating scale models"

This repository contains the code and the summarized results of the simulation study and of the
application to the relational goods data presented in the article

> Jacques, J. Model-based clustering of multivariate rating data with mixtures of uncertainty rating
> scale models. Submitted to *Computational Statistics & Data Analysis*.

The method itself is implemented in the R package
[`ursmix`](https://github.com/JuJacques/ursmix), available on GitHub and submitted to CRAN. The scripts of this
repository use the file `ursmix.R` included in each folder, which is the version of the code used to
produce the results of the article.

## Content

- `simulation/`: simulation study (Section 4 of the article). 6 scenarios, 3 sample sizes and 100
  replicates (1800 data sets), comparing the two variants of the proposed model with MLC-CUB,
  `clustord`, `ordinalClust`, `poLCA` and `mclust`. The folder `summary/` holds the results for the
  1800 data sets, from which the tables and the figure of the article are produced. See
  `simulation/README.md`.
- `relgoods/`: application to the relational goods data of the R package `CUB` (Section 5 of the
  article): covariate selection, choice of the number of clusters with the BIC and the ICL,
  stability of the solutions, bivariate residuals with a parametric bootstrap, and comparison with
  MLC-CUB. The folder `results/` holds the criteria of all the fitted models and the outputs for the
  retained model with three clusters. See `relgoods/README.md`.

## Requirements

R (version 4.5.3 was used) with the packages `CUB`, `clustord`, `ordinalClust`, `poLCA` and `mclust`
from CRAN, and `CUBClustR` (MLC-CUB model, not on CRAN). The tables and figures are produced with
Python 3, `pandas` and `matplotlib`.

## License

GPL-3, see `LICENSE`.
