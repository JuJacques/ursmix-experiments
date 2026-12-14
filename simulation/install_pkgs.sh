#!/bin/bash
# CRAN packages built from source in the ursmix environment, with the versions used for the pilot.
# CUBClustR (not on CRAN) is then installed from its source with: R CMD INSTALL CUBClustR
export PATH=$HOME/micromamba/envs/ursmix/bin:$PATH
export MAKEFLAGS=-j8
Rscript -e '
repos <- "https://cloud.r-project.org"
want <- c(clustord = "2.0.1", ordinalClust = "1.3.5.1", CUB = "1.1.5")
ap <- available.packages(repos = repos)
for (p in names(want)) {
  cur <- if (p %in% rownames(ap)) ap[p, "Version"] else NA
  cat(p, ": CRAN", cur, ", wanted", want[[p]], "\n")
  if (!is.na(cur) && cur == want[[p]]) install.packages(p, repos = repos, dependencies = c("Depends", "Imports", "LinkingTo"))
  else install.packages(sprintf("%s/src/contrib/Archive/%s/%s_%s.tar.gz", repos, p, p, want[[p]]), repos = NULL, type = "source")
}
for (p in c(names(want), "poLCA", "mclust", "numDeriv", "flexclust", "Rcpp", "RcppArmadillo")) cat(p, as.character(packageVersion(p)), "\n")
'
echo INSTALL_PKGS_DONE
