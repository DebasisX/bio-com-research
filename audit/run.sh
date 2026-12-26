#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
jobs=${1:-4}
(cd ../ancestry_followup/baseline && sh build.sh)
python3 hybrids.py --jobs "$jobs"
python3 quota_audit.py --jobs "$jobs"
python3 verify.py
python3 figure.py
