# Ancestral reconstruction

How much of an original string can you recover from a stream of related, imperfect copies? This project starts with two exact coding problems and then measures how much information is lost when the ancestry is unknown and only eight groups can be retained.

All experiments use synthetic four-symbol strings. The code separates reconstruction accuracy, the decision to abstain and the preservation of an estimate in noisy storage.

## Explore the project

| Stage | Question | Implementation and results |
| --- | --- | --- |
| V1 · Independent sites | Is there exactly one string consistent with the per-site error limit? | [C++ solvers and exhaustive tests](exact/) |
| V2 · Inherited errors | Which roots minimize total substitutions under a per-edge limit? | [Tree solver, counterexample and tests](exact/reconstruction_tests.cpp) |
| V3 · Streaming | How do compressed trees, flat weighting and voting compare against the true tree? | [Original benchmark](v3_benchmark/) |
| Calibration | How do rooting, distance uncertainty and reversible decisions affect confidence? | [Calibration and memory tests](calibration/) |
| Shared columns | Does resampling sites jointly across pairs preserve useful uncertainty? | [32-draw experiment](shared_columns/) |
| JC69 likelihood | Which sites are reliable enough to answer after estimating distances from soft likelihoods? | [Latest study](jc69_benchmark/) · [Results](jc69_benchmark/results/) |

## Run the checks

The reference environment uses Linux, Python 3.12 and g++ 14 with C++17 support. The exact C++ tests can run on their own using the [standalone instructions](exact/).

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
./check.sh
```

The check script runs the exhaustive V1 and V2 tests, compares two exact probability calculations with the saved outputs, validates the JC69 solver and runs two small trials in each of seven settings. It builds in a temporary directory and leaves the recorded results untouched.

For the full experiments, run the commands in the relevant subdirectory's README. Each study keeps its own code and reference results so earlier findings can be reproduced. Full reruns can overwrite tracked results. Use a fresh checkout to keep a clean comparison.

## Results from the latest study

The paired comparison used 128 streams of 1,000 sites in each setting. The input order, group assignments, rooting procedure and 32 shared-column draws were held fixed. Only the distances supplied to neighbor joining changed.

| Measure | Expected mismatch | JC69 maximum likelihood |
| --- | ---: | ---: |
| Deep-drift calibration error | 6.654 pp | 0.744 pp |
| Deep-drift forced error | 38.674% | 38.876% |
| Deep-drift Brier score | 0.52541 | 0.51932 |
| Errors with a 95% dominant lineage | 79 | 152 |

![Confidence calibration and error counts grouped by whether the dominant founder differs from the root](jc69_benchmark/results/jc69_results.png)

In deep drift, the adaptive 5% rule answered 633 of 128,000 sites. It made 31 mistakes. The true-tree model assigned an expected error of 6.07% to the same calls, even though it agreed with all 633 choices of symbol. Choosing the 633 sites with the lowest true-tree risk would have reduced expected error to 3.62%. The adaptive 1% rule abstained on every site.

The [oracle comparison](jc69_benchmark/results/oracle_check.csv) measures this gap. The [independent validation](jc69_benchmark/results/fresh_test.csv) covers a separate set of fixed thresholds. These simulations establish neither a universal error guarantee nor a biological intervention.
