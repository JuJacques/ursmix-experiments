#!/bin/bash
# R 4 in the user's account (no root), with conda-forge binaries and compilers for the packages built from source.
set -e
export MAMBA_ROOT_PREFIX=$HOME/micromamba
cd $HOME/.local && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba
$HOME/.local/bin/micromamba --version
$HOME/.local/bin/micromamba create -y -n ursmix -c conda-forge --override-channels \
  "r-base>=4.4" r-rcpp r-rcpparmadillo r-rcppprogress r-bh r-mass r-nnet r-flexclust r-mclust r-polca \
  r-doparallel r-foreach r-ggplot2 r-reshape2 r-numderiv r-formula \
  gcc_linux-64 gxx_linux-64 gfortran_linux-64 make
$HOME/micromamba/envs/ursmix/bin/R --version | head -1
echo INSTALL_R_DONE
