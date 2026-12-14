#!/bin/bash
# Full simulation study on one multi-core machine, without a scheduler: one R process per data set,
# NJOBS at a time, the largest data sets first. Finished data sets are skipped, so the script can be
# run again after an interruption.
# Usage:  nohup ./run_local.sh [NJOBS] [first id] [last id] > run_local.out 2>&1 &
#         (defaults: 38 processes, data sets 1 to 1800)
NJOBS=${1:-38}; FIRST=${2:-1}; LAST=${3:-1800}
cd "$(dirname "$0")" || exit 1
ENV=${URSMIX_ENV:-$HOME/micromamba/envs/ursmix}
export PATH=$ENV/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs results
echo "$(date '+%F %T') start: data sets $FIRST to $LAST, $NJOBS processes, $(Rscript --version 2>&1 | head -1)"
# id = rep + 100 (size - 1) + 300 (scenario - 1): sorted by sample size, largest first
for id in $(seq "$FIRST" "$LAST"); do echo "$(( (id - 1) / 100 % 3 )) $id"; done | sort -k1,1nr -k2,2n | cut -d' ' -f2 |
  xargs -P "$NJOBS" -I{} sh -c 'f=$(printf "%04d" {}); [ -f results/sim_$f.rds ] || Rscript sim_full.R {} {} results > logs/sim_$f.log 2>&1'
echo "$(date '+%F %T') end: $(ls results | grep -c '^sim_.*\.rds$') data sets done"
