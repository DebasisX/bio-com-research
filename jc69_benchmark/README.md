# Ancestral reconstruction with soft JC69 distances

The likelihood fit substantially improved confidence calibration under deep drift. It increased forced-choice error there and in the 95% lineage case. In the latter case every changed prediction moved from the correct root to the dominant founder's altered symbol. The hardest remaining issue is identifying which sites are safe to accept.

This is a synthetic four-symbol experiment. The results apply to the specified generators and seeds. No empirical biological sequences are involved.

![Deep drift calibration and dominant-founder error counts](results/jc69_results.png)

## 1. Isolated comparison

The same 128 trials per setting each have 1,000 sites, up to eight centroids and 32 normalized exponential weight draws shared across all pairs. The replay reused the original seed, input order, tie priorities, grouping, merge lengths, likelihoods, perturbations and clock rooting procedure. Only the distances supplied to neighbor joining after compression changed. The mean of the 32 resulting root distributions drives all five metrics. The clock-deficit correction is separate. The original expected-mismatch and oracle scores reproduced the six archived metrics to within 1e-8 in every setting.

| Setting | Old error % | MLE error % | Old ECE | MLE ECE | Old signed | MLE signed | MLE Brier | MLE AURC % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| balanced2 | 1.0562 | 1.0273 | 0.203 | 0.154 | +0.172 | +0.124 | 0.011265 | 0.015816 |
| balanced3 | 0.0453 | 0.0281 | 0.303 | 0.307 | -0.301 | -0.298 | 0.001438 | 0.000166 |
| balanced4 | 0.0516 | 0.0336 | 0.302 | 0.269 | -0.292 | -0.269 | 0.001257 | 0.000044 |
| skew95 | 0.0617 | 0.1188 | 0.345 | 0.294 | -0.345 | -0.291 | 0.002618 | 0.000699 |
| deep | 38.6742 | 38.8758 | 6.654 | 0.744 | -6.654 | -0.679 | 0.519323 | 23.227381 |
| fault_low | 0.0617 | 0.0188 | 0.296 | 0.307 | -0.290 | -0.307 | 0.001432 | 0.000140 |
| fault_high | 0.3242 | 0.1805 | 0.137 | 0.234 | -0.093 | -0.234 | 0.003269 | 0.000735 |

Signed calibration error equals average top confidence minus observed accuracy. A negative sign means underconfidence. Expected calibration error (ECE) uses 15 equal-width bins and weights the absolute gap in each by occupancy. Both use percentage points. Brier is the average sum of squared errors over the four symbols. AURC is mean cumulative error when accepting sites in descending confidence order, averaging over ties. Smaller values are better for error, ECE, Brier and AURC.

In deep drift the ECE drop was 5.910 percentage points and the Brier score fell from 0.525413 to 0.519323. Error rose by 0.202 points with a paired 95% interval of 0.084 to 0.321. AURC rose slightly from 23.1885% to 23.2274%. For the dominant lineage, error rose by 0.057 points with a paired interval of 0.021 to 0.098. These percentile intervals resample 128 entire paired streams 5,000 times. They describe this replay without multiplicity or model-selection corrections. See `results/paired_changes.csv`.

### Why the lineage result matters

In 1,317 positions where the dominant founder differed from the root, forced-choice mistakes grew from 65 to 138. Both methods made 14 mistakes on the remaining 126,683 positions. All 73 changed answers were losses on eight streams. No minority founder had been merged with the dominant founder or the other minority in those streams. The true-tree oracle made 78 mistakes in total. These results localize the regression to inference after compression. They do not identify whether the particular topology, root location or lengths were responsible. See `results/skew_changes.csv` and `results/skew_groups.csv`. In the latter file each triplet gives the tip counts from the three true founders in one retained group. Only post hoc analysis uses these membership labels.

## 2. Selective calls

Two experiments distinguish fitting a threshold to each stream from learning one threshold on independent simulations for a setting. In both, the simulator takes an unweighted MLE tree for a fitted stream and reattaches the sketch's recorded subtrees. It can then regenerate all observed leaves, shuffle arrivals and run the same compressor, noisy representatives where applicable, and 32-draw estimator again. Generating eight leaves alone would omit most compression. This offline step adds a merge history. The simulator knows the synthetic root of each new draw. Threshold fitting never uses the input stream's actual root.

For each target, scan 500 thresholds from 0.500 to 0.999 inclusive by 0.001. Keep the lowest with positive acceptance and a one-sided 95% Clopper–Pearson upper limit at or below the target on pooled synthetic sites. If none qualifies, abstain. A dash means undefined risk when no sites were called. The accepted error is total wrong divided by total accepted. The denominators for coverage include streams on which the rule abstained entirely. The primary lineage scores include the clock edge. Raw scores, fixed cutoffs and a sensitivity check using 0.05/500 for the threshold scan are also recorded where applicable.

### A. Fit on the observed stream

Each of the 128 streams receives its own threshold from 32 parametric replicates of its fitted tree. This procedure uses 32,000 simulation sites per fit. Results below use the final stream unless an arrival is shown. A qualifying stream has a simulated threshold. An active stream actually accepts one or more sites when applying that threshold.

| Setting | Target % | Qualify | Active | Median cutoff | Calls | Wrong | Coverage % | Risk % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| balanced2 | 5 | 128 | 128 | 0.500 | 127,939 | 1,282 | 99.9523 | 1.0020 |
| balanced2 | 1 | 128 | 128 | 0.514 | 127,334 | 986 | 99.4797 | 0.7743 |
| balanced3 | 5 | 128 | 128 | 0.500 | 127,978 | 23 | 99.9828 | 0.0180 |
| balanced3 | 1 | 128 | 128 | 0.500 | 127,978 | 23 | 99.9828 | 0.0180 |
| balanced4 | 5 | 128 | 128 | 0.500 | 128,000 | 43 | 100.0000 | 0.0336 |
| balanced4 | 1 | 128 | 128 | 0.500 | 128,000 | 43 | 100.0000 | 0.0336 |
| skew95 at 8 | 5 | 128 | 128 | 0.500 | 127,999 | 1,284 | 99.9992 | 1.0031 |
| skew95 at 8 | 1 | 104 | 99 | 0.742 | 97,700 | 934 | 76.3281 | 0.9560 |
| skew95 at 100 | 5 | 128 | 128 | 0.500 | 127,985 | 139 | 99.9883 | 0.1086 |
| skew95 at 100 | 1 | 128 | 128 | 0.500 | 127,985 | 139 | 99.9883 | 0.1086 |
| deep | 5 | 24 | 22 | 0.946 | 633 | 31 | 0.4945 | 4.8973 |
| deep | 1 | 0 | 0 | — | 0 | 0 | 0.0000 | — |
| fault_low | 5 | 128 | 128 | 0.500 | 127,981 | 16 | 99.9852 | 0.0125 |
| fault_low | 1 | 128 | 128 | 0.500 | 127,981 | 16 | 99.9852 | 0.0125 |
| fault_high | 5 | 128 | 128 | 0.500 | 127,984 | 223 | 99.9875 | 0.1742 |
| fault_high | 1 | 128 | 128 | 0.500 | 127,984 | 223 | 99.9875 | 0.1742 |

**Deep drift exposes a ranking error.** The 5% procedure accepted 633 sites from just 22 streams. The observed 31 mistakes give 4.897% error. The 95% whole-stream resampling interval was 3.16% to 6.56%. Adjusting the scan by a factor of 500 removed all deep-drift calls.

The new estimator assigned those 633 calls an average error probability of 4.577%. The exact conditional expectation given all tips and the simulated tree was 38.43 mistakes, or 6.070%. All 633 symbols were optimal on their respective sites according to that oracle. If the oracle could choose the 633 most reliable sites across all 128 streams, its mean conditional risk would be 3.624%. Hence the excess on this particular set comes from the choice of sites. The oracle here has more information than the streaming estimator.

For this calculation, average one minus the oracle probability assigned to each action actually taken. To find the best equally sized subset, sort all sites by one minus their maximum oracle probability. The largest pooled prefix at or below 5% mean posterior risk contained 4,255 sites. At 1%, it was empty. These are post hoc, full-tree limits on this realized dataset under the stated model. They are separate from any confidence bound on future streams. See `results/oracle_check.csv`.

At eight observations in the lineage case, the 1% rule with the clock edge gave 0.956% empirical error and 76.33% coverage. Its resampling interval was 0.873% to 1.040%. Without the clock edge applied to the scores, the corresponding numbers were 0.969% and 73.42%. Both fitted simulations use the same stem when generating data. The comparison isolates the effect of using the edge to score observations. At the final checkpoint the simulated thresholds led to identical aggregate outcomes for both targets.

See `results/per_stream.csv` for the range of selected thresholds and whole-stream resampling intervals. `results/per_stream_trials.csv` gives the individual choices, synthetic counts and replay outcomes. These scores describe all sites in the original replay. They are separate from the validation of fixed policies below.

### B. Fit on independent pilot streams

For each setting and measured checkpoint, fit 16 independent pilot trees and generate 32 parametric replicates from each. Use the 512 simulated streams together to learn a single cutoff. Freeze the cutoff before using validation outcomes. Both targets gave the same terminal policy within each setting. For deep drift the smallest nominal upper limit anywhere on the grid was 5.730% at 0.962, from 14 errors in 378 accepted synthetic sites. Neither target qualified. Separately, a fixed 0.95 cutoff on the original deep-drift replay accepted 965 sites with 44 mistakes, a risk of 4.560% at 0.754% coverage. Its whole-stream 95% interval was 3.250% to 5.979%. A fixed 0.99 accepted none.

Each validation observation uses one independent stream from the original generator with a single uniformly sampled site, fixed independently of the outcomes. This makes accepted mistakes binomial conditional on the accepted count for each frozen rule. The last column uses one-sided Clopper–Pearson limits with failure probability 0.05/14 across seven settings and two targets. The paired replay and independent validation answer different questions.

| Setting | Cutoff | Replay coverage % | Replay risk % | Fresh calls / 1,024 | Fresh errors | Upper risk % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| balanced2 | 0.500 | 99.9523 | 1.0020 | 1024 | 8 | 1.858 |
| balanced3 | 0.500 | 99.9828 | 0.0180 | 1023 | 0 | 0.549 |
| balanced4 | 0.500 | 100.0000 | 0.0336 | 1024 | 0 | 0.549 |
| skew95 | 0.500 | 99.9883 | 0.1086 | 1024 | 0 | 0.549 |
| deep | — | 0.0000 | — | 0 | 0 | — |
| fault_low | 0.500 | 99.9852 | 0.0125 | 1024 | 0 | 0.549 |
| fault_high | 0.500 | 99.9875 | 0.1742 | 1024 | 5 | 1.423 |

Six settings passed the simultaneous check at 5% and four at 1%. With zero coverage in deep drift there is no estimate of accepted error. At 1%, the intervals for balanced2 and fault_high were too wide to certify those policies. The 1,024 fresh streams per setting are independent within that setting. Some streams share simulated inputs across settings, which a Bonferroni correction allows. Validation covers these fixed final policies under these synthetic distributions. It does not certify all earlier checkpoints or the per-stream policy.

The original pooled binomial calculation serves as a threshold selection heuristic. Within-stream sites share an estimated tree and compression decisions. Searching over thresholds on the same labels adds a selection effect. Recompressing a simulated tree captures errors possible under that fitted tree and can miss ones caused by ancestry omitted from it. A corrected scan addresses multiplicity alone. For exact confidence-based selection on a new distribution, an independent labeled validation source or an adequate generative assumption remains essential.

### Clock deficit

At every skew95 draw the clock arm adds an edge of length `max(0, H - fitted_height)` above the observed root. The fitted height averages the paths to representative tips, including group offsets. In the code's minus-log-correlation units `H = -G log(1 - 4p/3)`. Multiplying that value by 3/4 gives the conventional JC69 distance. The edge contracts each root distribution toward uniform before averaging. This uses the positive part directly, without a significance cutoff. Even when multiple founders appeared, a positive average deficit occurred on all 46 such streams at arrival 8. The clock edge therefore shrinks confidence even when the observed root is the true root.

At arrival 8 and a fixed 0.99 cutoff the clock changed errors from 809 to 701 as coverage fell from 94.306% to 86.102%. At arrival 100 it left the forced-choice errors at 152, raised ECE from 0.294 to 0.342 points and left the independent-pilot policy's errors at 139. All checkpoints are revisable. No permanent locks are counted.

Under independent draws the probability of seeing only one true founder is the sum of the nth powers of the founder sampling fractions. Missing a specified subset of mass at least v has unconditional probability at most (1-v)^n. Neither expression is a conditional probability after seeing a single inferred centroid. Here the stream is a permutation of 95, 2 and 3 tips, so the exact one-founder probability after eight draws is choose(95,8) / choose(100,8) = 65.3191%. The replay observed 82 of 128 such prefixes.

## 3. Likelihood and numerical checks

A new leaf has a one-hot likelihood. Each fold translates both child likelihoods along their fitted edges, multiplies them pointwise and normalizes the product over the four possible states. A separate array holds raw counts for an older baseline. A dense four-by-four matrix calculation matched all 17,264 close-group folds and 19,217 cap-driven merges in the paired replay.

For normalized four-state likelihoods x and y, let c be their inner product, and z = 4c − 1. With a uniform stationary prior the sum over both hidden states is (1 + λz) / 16, up to the product of the two site normalizers. The weighted objective, dropping constants, is the sum of w log(1 + λz). Its derivative is the sum of w z / (1 + λz). Its second derivative is the negative sum of w z² / (1 + λz)². The fitted pair model assumes subtrees independent given their endpoint states. Disjoint sets of observation indices alone do not ensure that the fitted grouping matches the true tree.

This is a strictly concave fit whenever at least one positively weighted contrast is nonzero. All-zero contrasts give a flat likelihood, flagged explicitly. The solver retains the original lower cap λ = 1/m and the upper boundary 1. It checks boundary optima before running safeguarded Newton steps and bisection. Of 2,118,048 fits including the 13 lineage checkpoints, 46,531 used more than eight iterations. The maximum was 22. There were 805 lower-cap, 4,427 zero-length and zero flat fits. `kernel.py` checks 352 hard fits, 128 boundary cases and 1,920 random soft fits. The largest discrepancy against an independent Brent root solver on soft inputs was 4.663e-15. `checks.py` also checks threshold counts, binomial inversion, likelihood marginalization and 224 tree draws in seven ensemble means.

## 4. Settings and resources

| Setting | Branching | Depth | Per-edge substitution p | Tips | Representative bit fault q |
| --- | ---: | ---: | ---: | ---: | ---: |
| balanced2 | 2 | 5 | 0.01 | 32 | 0 |
| balanced3 | 3 | 3 | 0.01 | 27 | 0 |
| balanced4 | 4 | 3 | 0.01 | 64 | 0 |
| skew95 | 3 initial founders | 3 | 0.01 | 100 | 0 |
| deep | 2 | 6 | 0.21 | 64 | 0 |
| fault_low | 3 | 3 | 0.01 | 27 | 0.0001 |
| fault_high | 3 | 3 | 0.01 | 27 | 0.001 |

The simulation uses uniform independent root symbols and symmetric transitions. The two fault settings share the balanced3 inputs. Noise affects only the two-bit stored representatives after each arrival. The estimates are measured before downstream storage. The experiment makes no claim about LDPC or noisy decoding gates.

Online state includes O(Km + K²) entries. Recording the merge tree adds O(n) edges for offline resimulation. This vectorized evaluation also materializes O(Bm) site weights, O(K²m) pair arrays and O(BK²) distances per query. Blocking pairs and regenerating weights could lower working memory. Intermediate arrays, replay caches and the multistream test harness use more memory than a deployed sketch. Each query takes O(B K² m I + B K³ + B K m) time with I an iteration bound for the pair fits.

## 5. Reproduce the benchmark

The run used Linux, Python 3.12.16, g++ 14.2 with C++17, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. Start in the extracted `jc69_benchmark` folder. The compiled library and large temporary caches are regenerated. Set `--jobs` to fit the available cores. The Python scripts are the entry points below. The archived `run.py`, `stream_test.py`, `evaluate.py`, `experiment.py` and `memory.py` provide unchanged routines from the earlier study.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sh build.sh
python3 kernel.py
python3 checks.py
python3 paired.py --jobs 8
python3 simulate.py --jobs 8
python3 local_fit.py --jobs 8
python3 score.py
python3 local_score.py
python3 oracle_check.py
python3 investigate.py
python3 plot.py
```

Replay seeds start at 71831. Independent tree-fitting, forward simulation, fresh validation, site selection and per-stream calibration use 215327, 912917, 804633, 349155 and 680391. Intervals use 27831. Floating point and tie decisions can differ across builds. `reference/point_scores.csv` is the original pre-swap regression fixture.

See `results/point_scores.csv` for every point estimate, `results/solver_checks.csv` for the numerical audit, `results/per_stream.csv` for adaptive decisions and `results/fresh_test.csv` for independent tests of the frozen decisions. `results/selective.csv` gives the fixed-policy replay, `results/skew_timeline.csv` the repeated checkpoints, and `results/threshold_grid.csv` the pooled simulation counts for the final thresholds. Blank risks or upper limits mean no observations qualified.

### Statistical references

- [NIST on exact binomial confidence limits](https://www.itl.nist.gov/div898/software/dataplot/refman2/auxillar/exacbici.htm)
- [Angelopoulos et al., Learn then Test](https://arxiv.org/abs/2110.01052) on selecting calibrated procedures with multiple testing
