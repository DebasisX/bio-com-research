#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
workers=${JOBS:-6}
case ${1:-check} in
    check|full) ;;
    *) echo "usage: sh run.sh [check|full]" >&2; exit 2 ;;
esac
(cd ../ancestry_followup/baseline && sh build.sh)
if [ "${1:-check}" = full ]; then
    python3 limits.py
    python3 roots.py --jobs "$workers"
    python3 support.py --jobs "$workers"
    python3 mix_data.py --jobs "$workers"
    python3 mixture.py
    python3 shift.py --jobs "$workers"
    python3 plot_results.py
fi
python3 verify_adaptive.py
