# Ancestral reconstruction

How much of an original string can you recover from a stream of related, imperfect copies? This project starts with two exact coding problems and then measures how much information is lost when the ancestry is unknown and only eight groups can be retained.

All experiments use synthetic four-symbol strings. The code separates reconstruction accuracy, the decision to abstain and the preservation of an estimate in noisy storage.

**[Read the technical report](REPORT.md)** · [PDF edition](REPORT.pdf) · [Hybrid-tree experiments](audit/) · [Reproduce the checks](#run-the-checks)

## What the final tests changed

A high-degree vertex anywhere in a fitted tree is a poor indicator of the branching at its root. At a 1% substitution probability, the original rule chose the node policy in 256 of 256 binary-root streams with ternary descendants, and in 2 of 256 streams with the branching reversed. The local test gave 1 and 45 activations respectively. [Equal-size controls, paired errors and rate sweep](audit/) show why neither rule is a reliable detector of root degree.

![How often each rule chose a node across hybrid trees](audit/results/root_choices.png)

The [quota replay](audit/results/quota_comparison.csv) found that capping the easy component at 980 calls reduced error from 1.076% to 0.205% at a cost of one percentage point of coverage. Reallocating those calls to deep streams raised their error to 5.917%. The replay reuses the earlier holdout. The selective guarantee remains scoped to the two specified generators.

## Explore the project

| Stage | Question | Implementation and results |
| --- | --- | --- |
| V1 · Independent sites | Is there exactly one string consistent with the per-site error limit? | [C++ solvers and exhaustive tests](exact/) |
| V2 · Inherited errors | Which roots minimize total substitutions under a per-edge limit? | [Tree solver, counterexample and tests](exact/reconstruction_tests.cpp) |
| V3 · Streaming | How do compressed trees, flat weighting and voting compare against the true tree? | [Original benchmark](v3_benchmark/) |
| Calibration | How do rooting, distance uncertainty and reversible decisions affect confidence? | [Calibration and memory tests](calibration/) |
| Shared columns | Does resampling sites jointly across pairs preserve useful uncertainty? | [32-draw experiment](shared_columns/) |
| JC69 likelihood | Which sites are reliable enough to answer after estimating distances from soft likelihoods? | [Likelihood study](jc69_benchmark/) · [Results](jc69_benchmark/results/) |
| Selective inference | Can we control error when sites in a stream share a fitted tree? | [Ranking and independent calibration](ancestry_followup/) |
| Adaptive roots and mixed streams | What changes when the root degree or difficulty varies? | [Experiments and proofs](adaptive/) · [Results](adaptive/results/) |
| Final audit | Does the branching below the root mislead the selector? | [Hybrid trees and quota replay](audit/) |

## Mixing easy and deep streams

The [mixed-stream study](adaptive/) tested 4,096 held-out streams, half low drift and half deep drift, each with 64 observed leaves and 1,000 scored sites. An independent block of 64 additional sites identified the likely difficulty. The 5% target led to quotas of 1,000 easy sites or 18 deep sites.

| Selection rule at 50.9% total coverage | Overall error | Deep-stream error |
| --- | ---: | ---: |
| Global confidence | 0.271% | 6.388% |
| Separate quotas | 1.076% | 4.948% |
| Equal quotas | 12.082% | 24.160% |

The separate quotas met the target in each calibrated component. The [intermediate-rate tests](adaptive/results/shift.csv) exceeded it at substitution probabilities 0.05 and 0.06. This is a guarantee for the specified generators. The [pointwise bound](adaptive/#a-sharper-limit-on-exact-reconstruction) shows why deep binary streams cannot support 1% error at positive coverage with only generation-six leaves visible.

![Root placement and risk at matched coverage](adaptive/results/adaptive.png)

The [earlier 16-call result](ancestry_followup/results/confirm_selected.csv) used its own independent calibration and test samples. The [follow-up report](ancestry_followup/) explains the difference between ranking globally and ranking within a stream.

## Run the checks

The reference environment uses Linux, Python 3.12 and g++ 14 with C++17 support. The exact C++ tests can run on their own using the [standalone instructions](exact/).

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
./check.sh
```

The check script runs the exhaustive V1 and V2 tests, compares two exact probability calculations with the saved outputs, validates the JC69 solver and runs two small trials in each of seven settings. It also checks the two subsequent studies against their archived stream counts, verifies the finite-tree error bounds and replays selected trials. The final audit recomputes the hybrid and quota tables, replays a stream from each panel and verifies the limiting error floor. The script builds in a temporary directory and leaves the recorded results untouched.

For the full experiments, run the commands in the relevant subdirectory's README. Each study keeps its own code and reference results so earlier findings can be reproduced. Full reruns can overwrite tracked results. Use a fresh checkout to keep a clean comparison.

## Earlier JC69 distance comparison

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
