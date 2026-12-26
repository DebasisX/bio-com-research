#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
workers=${JOBS:-4}
mode=${1:-check}
case "$mode" in
    check|full) ;;
    *) echo "usage: sh run.sh [check|full]" >&2; exit 2 ;;
esac
(cd baseline && sh build.sh)
python3 baseline/kernel.py
if [ "$mode" = full ]; then
    python3 sample.py --jobs "$workers"
    python3 rank.py
    python3 ablate.py --jobs "$workers"
    python3 ablation_scores.py
    python3 projection.py --jobs "$workers"
    python3 visible.py --jobs "$workers"
    python3 visible.py --distance --jobs "$workers"
    python3 node_replication.py --jobs "$workers"
    python3 ltt.py
    python3 confirm.py --jobs "$workers"
    python3 ranking_diagnostics.py
    python3 frontier.py
    python3 plot.py
fi
python3 verify.py
