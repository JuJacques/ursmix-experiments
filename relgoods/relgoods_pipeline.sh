#!/bin/bash
# relgoods, second analysis, on the server: waits for the covariate selection, then
#  1. fits with the selected covariates, variant A (K = 1..12) and B (K = 1..10), 8 in parallel,
#  2. split and no-covariate starts in increasing K (one process per variant),
#  3. for the model with the lowest ICL among the fits without covariates and with the selected
#     ones: stability (10 seeds) and parametric bootstrap of the bivariate residuals (100 replicates).
# Usage: nohup nice -n 10 ./relgoods_pipeline.sh > pipeline.out 2>&1 &
cd "$(dirname "$0")" || exit 1
export PATH=$HOME/micromamba/envs/ursmix/bin:$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NJ=${NJ:-8}
log() { echo "$(date '+%d %H:%M') $*"; }

while pgrep -f -- "--args select" > /dev/null; do sleep 60; done
[ -f fits/covset_sel.rds ] || { log "no selected covariate set: stop"; exit 1; }
log "selection done"

{ for K in $(seq 12 -1 1); do echo "A sel $K"; [ "$K" -le 10 ] && echo "B sel $K"; done; } |
  xargs -P "$NJ" -L 1 sh -c 'Rscript run_relgoods_v2.R fit $0 $1 $2 >> logs_sel.out 2>&1'
log "fits with the selected covariates done"

Rscript run_relgoods_v2.R refine A sel 1 12 >> logs_sel.out 2>&1 &
Rscript run_relgoods_v2.R refine B sel 1 10 >> logs_sel.out 2>&1 &
wait
log "split and no-covariate starts done"

read -r V CS K < <(Rscript -e '
  f <- Sys.glob(c("fits/rg_*_nocov_K*.rds", "fits/rg_*_sel_K*.rds"))
  icl <- sapply(f, function(x) readRDS(x)$ICL); b <- basename(f[which.min(icl)])
  m <- regmatches(b, regexec("rg_([AB])_(nocov|sel)_K(\\d+)\\.rds", b))[[1]]
  cat(m[2], m[3], as.integer(m[4]), "\n")')
log "model with the lowest ICL: $V $CS K=$K"

{ for r in $(seq 1 10); do echo "stab $V $CS $K $r $r"; done
  for b in $(seq 1 100); do echo "boot $V $CS $K $b $b"; done; } |
  xargs -P "$NJ" -L 1 sh -c 'Rscript run_relgoods_v2.R $0 $1 $2 $3 $4 $5 >> logs_diag.out 2>&1'
log "stability and bootstrap done"
