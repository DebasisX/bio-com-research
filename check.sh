#!/bin/sh
# run from any directory, keeping generated artifacts out of the checkout
set -eu
cd "$(dirname "$0")"
root=$(pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

g++ -std=c++17 -O2 exact/reconstruction_tests.cpp -o "$work/check"
"$work/check"

g++ -std=c++17 -O3 v3_benchmark/direct_check.cpp -o "$work/direct"
"$work/direct" > "$work/direct.txt"
diff -u v3_benchmark/direct.txt "$work/direct.txt"
python3 v3_benchmark/ancestral_benchmarks.py > "$work/exact.txt"
diff -u v3_benchmark/exact.txt "$work/exact.txt"
echo "Exact probability checks passed."

cp -R jc69_benchmark "$work/benchmark"
cd "$work/benchmark"
sh build.sh
python3 kernel.py
python3 checks.py
python3 paired.py --trials 2 --jobs 2
python3 simulate.py --trees 1 --replicates 2 --validation 2 --jobs 2
python3 local_fit.py --trials 2 --replicates 2 --jobs 2
python3 score.py --trials 2 --trees 1 --tests 2 --out small
python3 local_score.py --trials 2 --out small
python3 oracle_check.py --trials 2 --out small
python3 investigate.py --trials 2 --out small
python3 - <<'PY'
import csv
from pathlib import Path

for name, size in [('point_scores',22),('per_stream',40),('selective',48),
                   ('fresh_test',14),('skew_timeline',156),('oracle_check',14)]:
    with (Path('small') / (name+'.csv')).open() as file:
        rows = list(csv.DictReader(file))
    if len(rows) != size:
        raise ValueError(f'{name} has {len(rows)} results, expected {size}')
print('JC69 smoke test passed for all seven settings.')
PY

# verify the stored trials without downloading data or writing to the checkout
cd "$root"
mkdir -p "$work/ancestry_followup/baseline" "$work/adaptive"
cp ancestry_followup/*.py ancestry_followup/run.sh "$work/ancestry_followup/"
cp ancestry_followup/baseline/*.py ancestry_followup/baseline/*.cpp ancestry_followup/baseline/build.sh "$work/ancestry_followup/baseline/"
cp -R ancestry_followup/results ancestry_followup/reference "$work/ancestry_followup/"
cp adaptive/*.py adaptive/run.sh "$work/adaptive/"
cp -R adaptive/results "$work/adaptive/"
sh "$work/ancestry_followup/run.sh" check
python3 "$work/adaptive/verify_adaptive.py"

mkdir -p "$work/audit"
cp audit/*.py "$work/audit/"
cp -R audit/results "$work/audit/"
python3 "$work/audit/verify.py"
