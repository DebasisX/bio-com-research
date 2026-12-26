# Calibrating streaming ancestral reconstruction

## Main result

In the synthetic 95% lineage case, allowing revisions reduced 854 wrong irreversible decisions to 28 final errors at 98.65% coverage. Root averaging alone with revisions reached 11 at 97.84% coverage. Combining root averaging, 16 distance draws, revisions, a three-group check and a discount gave 10 at 95.57% coverage. The combined rule made no decisions during the first 40 observations. Waiting is a material part of this improvement.

Deep drift remained difficult. Combining both inference changes reduced forced error from 47.18% to 39.48% and brought the area under the risk–coverage curve down from 35.07% to 23.93%. No final estimate reached 99% confidence under the combined model or under the true-tree oracle. The 1% error target at positive coverage was therefore untested in this setting.

![Deep-drift risk by fraction answered, followed by coverage and errors during the 95% lineage stream](results/comparison.png)

## Inference ablation

This is a paired 2 × 2 comparison. The four methods use the same eight-group sketches and soft likelihood merges. The two switches are root averaging and distance resampling. The extra oracle receives the exact generating tree. The gate, discount and revision policies are varied separately.

The following tables use final scores before a gate or any storage faults. All values are percentages. Lower is better. Expected calibration error (ECE) uses 15 equal-width bins of maximum class probability. AURC averages the cumulative error rate at every nonzero coverage level, sorting confidence from high to low. Ties are averaged uniformly. Neither metric by itself certifies rare-event performance.

### Deep drift

| Method | Forced error | ECE | AURC | Error at 50% coverage |
| --- | ---: | ---: | ---: | ---: |
| Midpoint | 47.184 | 15.471 | 35.069 | 35.625 |
| Root averaging | 42.144 | 4.989 | 27.094 | 28.538 |
| Distance ensemble | 42.416 | 0.954 | 27.291 | 28.659 |
| Combined | 39.482 | 2.292 | 23.931 | 25.008 |
| True-tree oracle | 37.481 | 0.355 | 21.615 | 22.353 |

The distance ensemble alone gave the lowest ECE among the fitted models. Both switches together yielded the best forced-choice predictions and confidence ranking among the fitted models. At the same 1% coverage, midpoint made 19.45% errors, combined 5.16% and the oracle 4.84%.

### 95% of leaves from one founder

| Method | Forced error | ECE | AURC |
| --- | ---: | ---: | ---: |
| Midpoint | 0.3047 | 0.0800 | 0.00162 |
| Root averaging | 0.1484 | 0.1345 | 0.00076 |
| Distance ensemble | 0.8328 | 0.5220 | 0.00566 |
| Combined | 0.5852 | 0.2569 | 0.00387 |
| True-tree oracle | 0.0609 | 0.0055 | 0.00046 |

The combined approach worsened forced error and ECE in this case. Root averaging without perturbations achieved the lowest forced error among the fitted alternatives. Small differences involving very rare events should be interpreted cautiously.

### Why the gate and revision rule matter

Rows below are the 99% decisions in the 95% lineage scenario. Each cell of the trial-by-site array counts at most once in the two error columns. “Ever wrong” includes a wrong decision at any checkpoint, even one later withdrawn. “Final wrong” includes only decisions active at the end.

| Inference and decision policy | Ever wrong | Final wrong | Final calls | Coverage |
| --- | ---: | ---: | ---: | ---: |
| Midpoint, irreversible | 854 | 854 | 127,520 | 99.63% |
| Midpoint, reversible | 854 | 28 | 126,274 | 98.65% |
| Root averaging, reversible | 838 | 11 | 125,233 | 97.84% |
| Combined, irreversible | 862 | 862 | 127,271 | 99.43% |
| Combined, reversible | 862 | 10 | 124,298 | 97.11% |
| Combined, reversible and gated | 194 | 10 | 122,335 | 95.57% |
| Combined, reversible and discounted | 56 | 10 | 124,298 | 97.11% |
| Combined, reversible with both controls | 32 | 10 | 122,335 | 95.57% |

For the last row, 22 of the 32 ever-wrong sites were unanswered at the end, 10 remained wrong, and zero became correct accepted calls. Midpoint revisions alone ended with 824 unanswered, 28 wrong, and two correct among its 854 ever-wrong sites. Inference can improve a forced prediction without reaching the threshold for a new commitment.

At eight samples, the exact probability of seeing only the dominant founder is C(95,8)/C(100,8) = 65.32% under the random permutation. The independent sampling approximation is 66.34%. In the actual first eight samples only four of 128 trials contained all three founders, but the gate opened in 24. The gate passed at the end in 122/128 deep binary and 75/128 balanced binary trials. Both binary trees have exactly two true founders. This distance test can confuse distant descendants with separate basal lineages. A literal requirement of three true founders would always abstain on those binary trees.

## Threshold checks

The full method combines both inference switches, revisions, the gate and the discount. Each table entry gives observed error among accepted sites followed by coverage. These are pre-storage numbers. A dash means zero decisions. No error estimate exists in that case.

| Case | 95% | 99% | 99.9% |
| --- | ---: | ---: | ---: |
| balanced2 | 0.0110% / 56.93% | 0.0084% / 56.10% | 0.0043% / 54.54% |
| balanced3 | 0.0040% / 97.10% | 0.0000% / 96.42% | 0.0000% / 95.65% |
| balanced4 | 0.0000% / 98.15% | 0.0000% / 96.95% | 0.0000% / 95.56% |
| skew95 | 0.0169% / 97.09% | 0.0082% / 95.57% | 0.0008% / 93.09% |
| deep | 4.9598% / 1.17% | — / 0% | — / 0% |
| fault_low | 0.0032% / 98.04% | 0.0000% / 97.21% | 0.0000% / 96.38% |
| fault_high | 0.0032% / 98.01% | 0.0024% / 96.97% | 0.0000% / 95.20% |

The full method made 74 errors in 1,492 deep-drift calls at 95%, an error rate of 4.96% at 1.17% coverage. A 95% trial-resampling interval for risk was 3.90% to 6.05%. The correct interpretation is a point estimate close to the target, with substantial uncertainty. In 128,000 deep-drift observations the largest oracle confidence was 97.03%. A 99% forced reliability requirement can therefore be uninformative on this sample.

For comparison, the original 19.33% deep-drift figure measures irreversible first crossings (345 errors in 1,785 calls). Midpoint at the end alone produced 261 errors in 1,320 calls. With averaged roots the analogous first-crossing and final counts were 10/164 and 7/122. The combined model crossed 99% once during streaming before applying the gate and discount. That call was wrong and was later withdrawn.

The combined final ECE was lower than midpoint in one of seven cases, deep drift. In the skewed sample the paired ECE change was +0.177 percentage points, with a trial-resampling interval of +0.057 to +0.246. ECE compares all final sites, including abstentions. The accept or reject flag is evaluated separately.

## Storage and revision experiment

At each scheduled checkpoint the latest provisional symbols and confidence flags were re-encoded in the pilot's systematic regular (3,6) LDPC memory. This uses 1,020 bits per block with 512 information coordinates. The code protects a provisional value even when its flag is off. Each tick flips stored bits independently with probability q, including parity. Refresh uses the archived rule for up to three sweeps per tick. The reference and flag are exposed to noise between writes. Re-encoding reads the trusted current inference output. The final record then experiences 256 more ticks.

| q | Wrong at 99% before storage | Wrong after protected storage | Protected error | Raw error |
| --- | ---: | ---: | ---: | ---: |
| 0.0001 | 0 / 124,429 | 8 / 124,426 | 0.0064% | 5.0110% |
| 0.001 | 3 / 124,128 | 1,730 / 123,315 | 1.4029% | 36.1682% |

At q = 0.001 the post-storage 1% target failed. Faults can alter the flag, so denominators vary. Reversibility does not establish an indefinite memory lifetime. Only the representative symbols are subject to inference-stage faults. Likelihood vectors, inference arithmetic, writes and the correction circuitry are trusted. This is a protected checkpoint experiment, with no feedback of erroneous stored values into subsequent inference. The same physical fault trace is used for the other thresholds by linearity. The 99% encoded word is explicitly exercised and cross-checked against the pilot's equivalent error simulation.

## Protocol and implementation choices

The archived v3 pilot uses independent uniform four-state roots, independent sites, and a symmetric channel on each edge. Each trial has 1,000 sites. The root-to-tip depth is fixed within each scenario. Every input stream is shuffled. We replayed 128 paired trials per case with seed 71831, K = 8 and checks every eight arrivals plus the end. The fault rows reuse balanced ternary observations. Outcomes across those rows are paired.

| Scenario | Tree | Leaves | Per-edge p | Per-bit q |
| --- | --- | ---: | ---: | ---: |
| balanced2 | Binary, depth 5 | 32 | 0.01 | 0 |
| balanced3 | Ternary, depth 3 | 27 | 0.01 | 0 |
| balanced4 | Four-way, depth 3 | 64 | 0.01 | 0 |
| skew95 | Depth 3 with 95, 2 and 3 leaves by founder | 100 | 0.01 | 0 |
| deep | Binary, depth 6 | 64 | 0.21 | 0 |
| fault_low | Ternary, depth 3 | 27 | 0.01 | 0.0001 |
| fault_high | Ternary, depth 3 | 27 | 0.01 | 0.001 |

**Root averaging.** The unrooted neighbor-joining tree uses corrected distances L(d) = −log(1 − 4d/3), with the residual signal floored at 1/m. This is the pilot's length scale. For distances above saturation this is regularization. For variance estimation only, mismatch fractions are clipped between 0.5/m and 0.75(1−1/m). The length variance proxy is (4/3)²d(1−d) / [m(1−4d/3)²]. Each tip receives half its mean pairwise variance. For each edge of length L, let a and b be the weighted means of distances from each endpoint to the tips on its own side, using inverse variance weights. The fitted split from the first endpoint is (L+b−a)/2 clipped to [0,L]. The root weight is proportional to exp(−SSE/2) for the weighted residual around a common height.

The implementation caches messages and weighted distance moments for both directions of each edge. It subtracts the stored subtree height from a terminal message length as in the archived model. One split per edge is used. The mixture is exact for those discrete weights and fixed messages. The weights approximate clock fit and do not integrate a continuous root prior, branch-length covariance, or all tree and merging histories. Equal-depth sampling supplies information for the clock. Reversible sequence likelihood alone cannot determine the root in the unrestricted problem.

**Distance ensemble.** We draw 16 independent binomial counts for each unordered distance pair, divide by m, symmetrize, refit neighbor joining, then average probabilities. Each draw is shared between its midpoint and root-averaged arms. The clade memberships and soft messages stay fixed. Pairwise draws ignore the shared sites behind different distances and may produce inconsistent distance triples. This is a sensitivity experiment. A conventional column bootstrap would resample shared site indices across representatives. The per-draw cost includes the O(Km) pass over messages along with O(K³) tree fitting. The streaming state uses dense O(Km + K²) storage. The evaluation cache additionally stores results for every checkpoint.

**Basal proxy.** With λ = 1 − 4p/3 and known simulated sampling depth h, the test looks for three representatives all of whose pair distances exceed the midpoint of the model mismatch fractions for 2h and 2h−2 edge paths. A path of length s has mismatch probability 0.75(1−λ^s). True founder labels are used only for evaluation. This threshold uses a supplied depth and rate. The two-child and three-child Bayes calculations do not imply a universal requirement of three branches.

**Discount and reversibility.** With n observed of a known total N and f₁ singleton groups in the sketch, we used π = (1−n/N)(f₁+1)/(n+1). The shrunk confidence is (1−π)c + π/4. This heuristic falls to zero discount at the end by design. Its effect appears in transient decisions. It assumes the stream size is known. The irreversible policy keeps the first threshold crossing. The reversible policy recomputes at each checkpoint and can withdraw a call or change its base.

**Uncertainty.** We resampled whole trials 5,000 times with replacement, keeping paired methods together. Percentile intervals account for dependence between sites within a trial. A zero-event resampling interval cannot establish a zero population risk. Blank risk fields mean no accepted calls. These comparisons reuse pilot scenarios and need independent validation before claiming general calibration.

## Reproduce

Use Python 3.12 with NumPy 2.3.5. Matplotlib is only needed to redraw the chart. Run from this directory. The first step creates a local simulation cache of approximately 220 MB. The archive omits that cache.

    python3 run.py --jobs 6
    python3 metrics.py
    python3 storage_test.py --jobs 6
    python3 uncertainty.py
    python3 plot.py

The script run.py checks 28 fixtures against direct pruning at each proposed root. The inference run also verifies midpoint agreement with the original algorithm. The file original_stream.csv contains the stream rows needed to compare baseline counts in all 896 test cases. The unchanged v3 source modules are included. Run stream_test.py with a separate output folder if re-running the original five-estimator pilot.

    python3 stream_test.py --jobs 6 --out pilot_repeat

## Results guide

- calibration.csv gives pooled forced-choice accuracy metrics. Rows ending in first99 freeze the first score at or above 99% and use the final score for never-selected sites.
- curves.csv and bins.csv give the risk–coverage curves and the calibration bins. comparison.png shows the main effects.
- selective.csv covers all three thresholds. Method both means root averaging plus distance sampling. Policy revise_both adds the gate and discount. The result column compares the observed point estimate with its target before storage.
- trials99.csv and history99.csv show trial detail and changes across checkpoints. A revision changes an active base directly. A withdrawal turns an active flag off. The restored count includes a once-wrong call that ends correct and active.
- gate.csv compares the gate with observed founder identities. All outputs use the same representative grouping from v3.
- risk_intervals.csv and ece_intervals.csv show trial-resampling intervals. memory_trials.csv and memory_summary.csv record checkpoint faults. All tables are in results.

## Background

- [Felsenstein, 1981. Evolutionary trees from DNA sequences](https://doi.org/10.1007/BF01734359)
- [Felsenstein, 1985. Confidence limits on phylogenies](https://pubmed.ncbi.nlm.nih.gov/28561359/)
- [Guo et al., 2017. On calibration of modern neural networks](https://proceedings.mlr.press/v70/guo17a.html)
