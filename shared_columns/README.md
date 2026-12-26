# Shared-column bootstrap and selective ancestral reconstruction

## Result

The 32-draw estimator reduced final forced-choice errors from 749 to 79 on the 95% lineage streams, compared with 78 for the oracle. Deep-drift error fell from 39.482% to 38.674%. Its deep-drift ECE increased from 2.292 to 6.654 percentage points. The 32-draw minimum with a missing-mass penalty abstained on every deep-drift site at all three thresholds. There is no established guarantee of selective accuracy.

The study reuses the synthetic inputs from the earlier pilot. It has 128 paired trials of 1,000 independent root sites per configuration, with at most eight stored groups. The results describe these tested distributions. Generalization to other trees, distributions or biological systems has not been evaluated.

![Observed accuracy by predicted confidence and the fraction of accepted sites during streaming](results/decision_coverage.png)

## 1. Point predictions

Signed error is mean confidence minus accuracy. Positive values mean overconfidence, negative values mean underconfidence. The expected calibration error (ECE) uses all 15 equal-width bins of maximum class probability, weighted by occupancy. Both are reported in percentage points. The four-class Brier score sums squared errors over states before averaging sites, so it ranges from zero to two. Log loss is measured in nats per site. Lower proper scores are better. Only these scoring calculations protect logarithms against numerical zero. No adjustment for unseen lineages is applied to point predictions.

| Configuration | Prior combined error | New error | Prior ECE | New ECE | New signed error | New Brier | New log loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| balanced2 | 1.0266% | 1.0562% | 0.2407 | 0.2034 | +0.1721 | 0.011464 | 0.017480 |
| balanced3 | 0.0422% | 0.0453% | 0.3246 | 0.3031 | -0.3015 | 0.001704 | 0.004306 |
| balanced4 | 0.0133% | 0.0516% | 0.2846 | 0.3017 | -0.2923 | 0.001763 | 0.004256 |
| skew95 | 0.5852% | 0.0617% | 0.2569 | 0.3453 | -0.3453 | 0.002037 | 0.005707 |
| deep | 39.4820% | 38.6742% | 2.2922 | 6.6537 | -6.6537 | 0.525413 | 0.987471 |
| fault_low | 0.0508% | 0.0617% | 0.3218 | 0.2964 | -0.2898 | 0.001846 | 0.004430 |
| fault_high | 0.1648% | 0.3242% | 0.2839 | 0.1371 | -0.0929 | 0.004532 | 0.007824 |

### Diagnosing the previous result

The earlier code scored the original point predictions before any unseen-mass adjustment. Its checkpoint discount was zero at the final observation. Thus it cannot explain the endpoint ECE. The old combined estimator was underconfident on balanced3, balanced4, fault_low, fault_high and deep. It was overconfident on balanced2 and skew95. In deep drift, moving from the previous distance-only ensemble to the previous combined method shifted signed error from +0.954 to −2.262 points. Its Brier score improved from 0.55569 to 0.52818 in the same comparison. Better probability estimates on average can coexist with a larger gap between confidence and accuracy in bins.

### Paired controls in deep drift

| Estimator | Error | ECE | Signed | Brier | Log loss | AURC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Prior combined, 16 draws | 39.482% | 2.292 | −2.262 | 0.52818 | 0.99323 | 23.93% |
| Independent pairs, one clock root, 32 draws | 41.338% | 1.747 | −1.742 | 0.54470 | 1.01703 | 25.93% |
| Shared columns, hard representatives | 41.404% | 1.776 | −1.755 | 0.54526 | 1.01775 | 26.05% |
| Shared columns, soft groups | 38.674% | 6.654 | −6.654 | 0.52541 | 0.98747 | 23.19% |
| True-tree oracle | 37.481% | 0.355 | −0.034 | 0.50365 | 0.94654 | 21.62% |

Changing to shared weights on the same hard observations moved ECE only slightly. The larger change occurred with soft groups and the associated handling of group heights. A plausible contributor is the use of expected mismatch as evolutionary distance. Two identical uncertain vectors can have large expected mismatch. At a uniform four-state vector the mismatch against another identical vector is 0.75, the saturation point. Agreement between distributions and the chance of equality of independent draws from them measure different things. This could inflate distances. The controls do not identify a single cause.

### Paired changes versus the prior combined model

The deep-drift error change was −0.808 percentage points, with a 95% trial-resampling interval of −1.008 to −0.600. The ECE change was +4.362 points, interval +3.948 to +4.754. For skew95, error changed by −0.523 points, interval −0.602 to −0.448. Its ECE change was +0.088 points, interval −0.006 to +0.169. We resampled whole trials together 5,000 times, recalculating pooled ECE inside each draw. These descriptive intervals do not correct for multiple comparisons or model selection on reused pilot data.

## 2. Selective risk and coverage

Some equations in the proposal were absent, including the exact missing-mass score and trimming level. We use the class with highest mean support. The minimum is its lowest probability over all 32 draws. Let f₁ be the number of currently stored singleton groups among n observations. The main rule uses u = (f₁+1)/(n+2) and score (1−u) times the minimum. This assigns zero guaranteed support to an unseen component. It is a sensitivity rule, not a validated probability bound. Reversible decisions are recomputed at every checkpoint.

| Case | Threshold | Mean, wrong / accepted | Minimum, wrong / accepted | Minimum × (1−u), wrong / accepted | Penalized coverage |
| --- | ---: | ---: | ---: | ---: | ---: |
| skew95 | 95% | 17 / 124,755 | 6 / 122,240 | 6 / 122,162 | 95.44% |
| skew95 | 99% | 9 / 122,856 | 0 / 121,453 | 0 / 63,402 | 49.53% |
| skew95 | 99.9% | 0 / 119,927 | 0 / 118,254 | No calls | 0% |
| deep | 95% | 2 / 50 | No calls | No calls | 0% |
| deep | 99% | No calls | No calls | No calls | 0% |
| deep | 99.9% | No calls | No calls | No calls | 0% |

In deep drift, the mean's 95% calls had 4% observed error but only 0.039% coverage. The highest penalized score was 92.80%. The true-tree oracle accepted 1,990 sites at 95% with 92 mistakes. No deep-drift oracle score exceeded 97.04%. Zero coverage has undefined risk. No mistake observed in a finite sample also cannot certify zero risk.

For skew95 at 99%, the unpenalized minimum had 824 distinct trial-sites with an incorrect live decision at some checkpoint. Each was later withdrawn. The penalized minimum made no decisions through the 96th observation. Only 69 of 128 trials yielded any final decisions at 99%. With even zero singletons, the score cannot exceed (n+1)/(n+2). A 99% call requires at least 98 observations and a 99.9% call at least 998. At n = 100, one singleton alone rules out every 99% call.

Two alternatives are included in selective.csv. The uniform mixture adds u/4 to the penalized minimum. The one-draw trim uses the second smallest site probability, then applies the same penalty. Their skew95 coverages at 99% were 54.67% and 54.20%, respectively, with zero observed final errors. They made no deep-drift calls at the requested thresholds. Trimming by site is a sensitivity analysis and does not specify a common confidence set of trees.

## 3. Which claims follow mathematically?

### Missing probability mass and observing the true root

With independent draws from the true root-child probabilities π, the probability that all n observations come from one child is Σᵢ πᵢⁿ. The expected unseen probability mass is Σᵢ πᵢ(1−πᵢ)ⁿ. Their values differ even when true founder labels are observable. Good–Turing estimates missing mass via singleton frequencies. A smoothed estimate is not automatically an upper confidence limit.

Here sampling is without replacement. With founder counts 95, 2 and 3, the chance of seeing only one founder in eight samples is C(95,8)/C(100,8) = 65.32%. The expected unobserved fraction of the original founder population after eight draws is 4.02%. The mean sketch-based proxy was 50.39%. The proxy uses compressed groups, which need not correspond to true founders. At the end the true missing mass was zero by construction.

### Credal lower bounds and selection

A sample of 32 fitted trees has no automatic 1−δ confidence-set coverage. A complete oracle tree can have more than eight leaves, and branch lengths and omitted subtree histories must be accounted for. A useful condition to test directly is whether the proposed lower score is at most the oracle probability for the selected class.

In deep drift the penalized minimum exceeded oracle support at 6,050 of 128,000 sites, including at least one site in every trial. At 1,977 sites the gap exceeded five percentage points. These are comparisons across all scores, not errors on accepted decisions. In skew95 there were nine violations across five trials. The attempted simultaneous lower bound fails in the tested models.

Let A denote selection with coverage c > 0. Suppose on an event E the oracle support for a selected class is at least 1−α and P(Eᶜ) ≤ δ. Assume the event is measurable with respect to the information used to define the oracle posterior, including any independent randomization. Conditioning on acceptance gives

    P(error | A) ≤ α + (1−α) P(Eᶜ | A)
                 ≤ α + (1−α) min(1, δ/c).

A stronger bound requires conditional control or another justified assumption. No such event was established here. A minimum over bootstrap samples is useful for measuring instability, even without a guarantee.

The binary-channel claim also needs qualification. The 1−p ceiling applies to the average forced accuracy with two directly observed children under the pilot's prior and small p. Conditional on agreement, support is (1−p)² / [(1−p)² + p²/3], or 99.9966% for p = 0.01.

### Information and compression

A valid decomposition uses specified nested information. Let Y be one root symbol, X the full observed sample, T the true rooted model, and Z a randomized compression of X with randomization independent of Y and T conditional on X. Include any model parameters supplied to the estimator in X. For a reported distribution Q given Z, the following identity uses expectation over the specified joint model.

    E KL(P(Y | X,T) || Q(Y | Z))
      = I(Y ; T | X) + I(Y ; X | Z)
        + E KL(P(Y | Z) || Q(Y | Z)).

It follows by inserting P(Y | X) and P(Y | Z) into the log ratio and taking expectations. Separating topology, rooting and sampling requires specifying a joint distribution and information order. They do not automatically give four orthogonal rates. With natural-log expected divergence Δ, the expected absolute error in selected-class probability is bounded by √(Δ/2) using Pinsker and Jensen. On a subset of coverage c the corresponding bound is √(Δ/(2c)). A small global discrepancy can coexist with large errors on a rare subset.

## 4. Experimental specification

The original random seed is 71831. Inputs, shuffles, tie-breaking and representative fault draws are paired. We reproduced the previous error, mean confidence, ECE and area under the risk–coverage curve for five reference methods in all seven settings before comparing the 32-draw method. AURC is the mean of the prefix risks when sites are sorted from highest confidence to lowest, averaging over exact ties.

| Case | Leaves and shape | Substitution per edge | Representative bit fault per arrival |
| --- | --- | ---: | ---: |
| balanced2 | 32, binary depth 5 | 0.01 | 0 |
| balanced3 | 27, ternary depth 3 | 0.01 | 0 |
| balanced4 | 64, four-way depth 3 | 0.01 | 0 |
| skew95 | 100, depth 3, split 95/2/3 | 0.01 | 0 |
| deep | 64, binary depth 6 | 0.21 | 0 |
| fault_low | Same inputs as balanced3 | 0.01 | 0.0001 |
| fault_high | Same inputs as balanced3 | 0.01 | 0.001 |

The earlier soft likelihood updates and representative-based merge choices remain in place. Each trial draws 32 independent rows of 1,000 exponential weights and normalizes each row. The same weights apply to all pairs and all checkpoints of that trial. For distinct groups, weighted expected matches are the weighted sum of the dot products of their normalized four-state site likelihoods. We set the distance diagonal to zero. We use the pilot's corrected length −log(max(1−4d/3,1/m)) for mismatch d.

For each draw we build a neighbor-joining tree. For each edge we fit the split minimizing the unweighted variance of root-to-tip distances. We choose one minimum, drawing uniformly among numerically tied edges. For soft group nodes the stored subtree height is a clock offset. It is not subtracted again from the inferred distances between group nodes. The hard controls use representative tip distances and the original terminal-height correction. Directed distance moments are cached in both directions and one upward likelihood pass is sufficient for the selected root. We keep site likelihood messages unweighted during that pass. No old distance gate, averaging over root edges or heuristic discount enters the new mean.

The soft match formula treats two candidate group states as conditionally independent draws. These vectors are normalized likelihood summaries, not samples from a full joint posterior. Shared weights account for dependence induced by resampling the same columns. They leave uncertainty in previous merges and unsampled groups unresolved. The implementation uses dense likelihoods, computes distance matrices at query time and keeps evaluation results on disk. Storing only weighted pair sums would not supply per-site messages for pruning. The suggested O(BK²) total streaming memory was not demonstrated.

Fault cases measure the same two-bit representative noise during inference as the earlier pilot. All reported scores precede any subsequent LDPC storage. This experiment does not compare memory code families or establish any memory lifetime.

## 5. Reproduction and outputs

Run from the extracted directory using Python 3.12 with NumPy 2.3.5. Matplotlib is needed only for the figure. The temporary draw cache is about 310 MiB for 128 trials. Limit BLAS to one thread per worker for performance.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 experiment.py --jobs 6
    OPENBLAS_NUM_THREADS=1 python3 evaluate.py
    python3 plot_results.py

Use the same --trials count on both experiment.py and evaluate.py for a shorter pilot. The 128-trial run activates comparisons to the prior archived metrics. The original run.py, stream_test.py and memory.py are imported as reference modules. Their command-line entry points belong to the earlier pilot.

The three new 32-draw variants are bin32_clock, shared_hard and shared_soft. The earlier midpoint, root16base, bin16 and both16 methods use the single midpoint, the original clock mixture on one matrix, 16 distance draws with midpoint, and 16 distance draws with clock mixtures. The enclosed CSV files include the following results.

- point_scores.csv, point_trials.csv and bins.csv contain the probability diagnostics.
- paired_changes.csv reports differences relative to each baseline and trial-resampling intervals.
- selective.csv and decision_trials.csv contain threshold decisions. The main rule is min32_mass. Blank risk indicates zero calls. Conditional risk uses the true-tree posterior of the chosen base. Bootstrap intervals can degenerate when no errors are observed.
- envelope_check.csv compares support to the oracle before any threshold. revision.csv and checkpoints.csv describe the evolving live decisions.
- missing_mass.csv compares the proxy with true sampled founder identities, which are withheld from the estimator.

## Background

- [McAllester and Schapire, On the Convergence Rate of Good–Turing Estimators](https://www.schapire.net/papers/good-turing.pdf)
- [El-Yaniv and Wiener, On the Foundations of Noise-free Selective Classification](https://jmlr.csail.mit.edu/papers/v11/el-yaniv10a.html)
- [Felsenstein, Confidence Limits on Phylogenies](https://pubmed.ncbi.nlm.nih.gov/28561359/)
