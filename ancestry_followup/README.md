# Selecting reliable sites in related copies

**A paired replay and independent validation of streaming ancestral reconstruction**

The best improvement came from changing how the system selects sites. On 2,048 previously unseen deep-drift streams, answering the 16 highest-ranked sites in each stream made **1,548 errors in 32,768 calls (4.724%)**. Taking the same number of calls by a single global confidence ranking made **1,701 errors (5.191%)**. The predicted symbols came from the same estimator in both cases.

An independent, ordered calibration test selected the quota of 16 before evaluation. This gives 1.6% coverage at the 5% target. The binary simulation imposes a 2.301% lower bound on the error of even the best-informed call, so a 1% target requires abstention in this setting.

The skewed-stream experiments pinpointed a different problem. Moving a small number of bootstrap roots using known founder identities corrected all 73 previous regressions. The identities are hidden from the estimator. Collapsing weak internal edges recovered 43 of those 73 using observations alone.

![Risk by coverage and skewed-stream error counts](results/ancestry_findings.png)

All results concern simulated, independent four-state sites. The study evaluates inference on a completed stream, independently of long-term storage reliability.

## 1 · What changed in the original 633 calls?

The archived threshold procedure selected 633 sites in 22 of 128 streams. A global sort by the same bootstrap mean selected 633 sites from 60 streams. Only **300 sites appeared in both sets**.

| Selection on the original deep-drift panel | Sites | Observed errors | Expected error given the true tree |
| --- | ---: | ---: | ---: |
| Both policies | 300 | 15 | 4.872% |
| Old stream-specific thresholds only | 333 | 16 | 7.150% |
| Global ranking only | 333 | 11 | 4.396% |
| All old threshold calls | 633 | 31 | 6.070% |
| Global top 633 | 633 | 26 | 4.621% |
| Within-stream rank first | 633 | 31 | 3.954% |
| True-tree oracle | 633 | — | 3.624% |

Expected error for a proposed call is $1-P^*(\hat b_j\mid X,T)$, computed with full-data belief propagation on the generating tree. Observed error compares the call to the actual simulated root. The oracle row lets the oracle choose both the calls and the sites. Ranking the estimator's fixed calls by their true conditional risks gives the same optimum at these two cutoffs. That equality need not hold elsewhere.

**The active streams were relatively short.** Mean fitted height was 2.174 in the 22 active streams and 2.270 in the other 106. All 128 exceeded the generating height of 1.971 in units of $-\log\lambda$. The active group was overconfident by 1.404 percentage points on average against true-tree probabilities. The inactive group was underconfident by 1.064 points. This supports a selection effect. It leaves open how much is due to height, topology and compression. Absolute underestimation of total height cannot explain these data.

See `overlap.csv`, `height_by_stream.csv`, `height_summary.csv` and `ranking.csv` in the results folder.

## 2 · Reliability ranking

Keep each site's bootstrap-mean winning symbol fixed. Let $p_t$ be its probability on draw $t$, $\mu$ the arithmetic mean and $s$ the sample standard deviation over 32 draws. The geometric score uses $\exp(\operatorname{mean}\log p_t)$. The height penalty adds a stem of length $1.645\,\mathrm{SD}(\hat H_t)$ to the mean distribution, giving $1/4+(\mu-1/4)e^{-1.645\,\mathrm{SD}(\hat H_t)}$. This is a specified conservative scoring rule, with no claim of confidence-interval coverage.

For within-stream ranking, sort the sites in each stream by $\mu$. Take the highest-ranked site in every stream before admitting any second-ranked site. Break ties between streams at the same rank by $\mu$, then by stable order. The 633 calls therefore include four or five sites per stream. A fixed integer quota can be applied independently as each stream finishes.

| Ranking rule | Risk at 633 | Risk at 4,255 | Expected AURC | Observed AURC |
| --- | ---: | ---: | ---: | ---: |
| Global mean | 4.621% | 6.123% | 23.229% | 23.227% |
| Mean − 0.5 SD | 4.604% | 6.178% | 23.309% | 23.310% |
| Mean − 1 SD | 4.637% | 6.245% | 23.430% | 23.436% |
| Geometric mean | 4.617% | 6.123% | 23.250% | 23.249% |
| Height penalty | 5.403% | 7.318% | 23.460% | 23.456% |
| **Within-stream rank** | **3.954%** | **5.670%** | **23.109%** | **23.111%** |
| True-tree oracle | 3.624% | 5.000% | 21.547% | — |

The two risk columns are true-tree expectations. AURC averages the risk at every nonempty prefix of the ranking, using group-average loss for exact ties. Lower values are better. The geometric score replaced two of 633 sites. It offered little evidence of an improvement.

Resampling the 128 streams as whole units 2,000 times and redoing the ranking gave a within-stream minus global change of **−0.667 pp** at 633, with a descriptive 95% percentile interval of **[−0.863, −0.447] pp**. At 4,255 it was **−0.453 pp [−0.595, −0.317]**. These exploratory intervals do not correct for method selection.

### Fresh observations

The independent 2,048-stream test panel has 16 times as many sites. The same two coverage fractions correspond to 10,128 and 68,080 calls. This ranking analysis reuses the held-out panel for descriptive comparisons. Only the ordered calibration experiment in section 4 makes a risk-control claim.

| Ranking on fresh streams | Risk at 10,128 | Risk at 68,080 | Expected AURC |
| --- | ---: | ---: | ---: |
| Global mean | 4.494% | 6.071% | 23.290% |
| Mean − 1 SD | 4.565% | 6.154% | 23.490% |
| Geometric mean | 4.495% | 6.072% | 23.311% |
| Height penalty | 5.295% | 7.042% | 23.518% |
| Within-stream rank | 3.930% | 5.647% | 23.175% |
| True-tree oracle | 3.617% | 4.980% | 21.579% |

At 1.6% coverage the global mean, within-stream rank and oracle had true-tree risks of 5.214%, 4.719% and 4.235%. The 16-call policy only needs to rank sites inside the current stream. A plausible explanation for the gain is that streams differ in how sharp their probabilities are. Equal quotas can lose elsewhere if the intrinsic quality of streams varies substantially.

### Memory sensitivity

| Maximum groups | Global risk at 633 | Global risk at 4,255 | Forced empirical error |
| --- | ---: | ---: | ---: |
| 8 | 4.621% | 6.123% | 38.876% |
| 16 | 4.767% | 6.260% | 39.220% |
| 32 | 4.514% | 6.151% | 39.311% |

These use the same 128 original streams with the same draws and order. More groups can change routing, distances, topology and rooting at once. There is no monotone improvement and no identification of a pure memory-loss term. The 32-versus-8 change at 633 was −0.107 pp [−0.244, +0.064].

See `rank_replication.csv`, `paired_rank_changes.csv`, `frontier.csv` and `aurc.csv`.


## 3 · Root placement and the skewed-stream regressions

On the original skewed panel, the simulator generated 95, 2 and 3 observations from three founders. The eight retained groups were pure with respect to founder identity and split 6, 1 and 1 on all 128 streams. Founder identities are available for evaluation only, except in the explicitly labeled diagnostics.

Define the **dominant span** as the minimal subtree joining the six dominant groups. Classify a fitted root as inside that span when it lies on a path between dominant tips and off the path between the two minority tips. A root off both is on the connecting stem. A root on the minority path is counted separately. The distance from root $r$ to a path joining $a,b$ is $[d(r,a)+d(r,b)-d(a,b)]/2$, with tolerance $10^{-9}$.

| Original MLE replay | Eight streams with regressions | Remaining 120 |
| --- | ---: | ---: |
| Streams with at least one draw inside the dominant span | 8/8 | 43/120 |
| Draws inside that span | 69/256 (26.95%) | 109/3,840 (2.84%) |
| Streams with a strict majority of draws there | 0/8 | 0/120 |
| Draws in which the minority groups share a neighbor | 99.61% | 98.98% |

The minority pair shared a neighbor almost everywhere. That observation alone has little diagnostic value. A minority of highly confident draws can change the ensemble. On the 73 changed sites, the dominant founder's symbol received mean probability **99.94%** on the 581 site-draw pairs rooted in the dominant span, versus **47.48%** on the stem. This analysis conditions on the changed sites.

**Counterfactual.** Project only roots inside the dominant span onto the nearest point on the true minority path. Keep every tree, branch length, group likelihood and bootstrap draw. This intervention returned all 73 changes to the correct symbol and introduced zero new errors. It isolates the effect of root placement for this panel. The intervention requires hidden founder membership.

### Which of the proposed changes helped?

| Variant on original skewed streams | Total errors | Recovered among 73 | New errors vs MLE replay |
| --- | ---: | ---: | ---: |
| Original expected mismatch | 79 | 73 | 0 |
| MLE replay | 152 | 0 | 0 |
| Change only the online offsets | 209 | 38 | 97 |
| Refit online lengths and likelihoods with MLE | 209 | 39 | 99 |
| Correlation-weighted clock | 265 | 11 | 126 |
| Collapse weak edges | 108 | 43 | 0 |
| Collapse plus correlation weighting | 229 | 11 | 90 |
| Refit, collapse and weight | 258 | 31 | 141 |
| Restrict root to internal nodes | 133 | 19 | 0 |
| Collapse plus internal-node root | **100** | **51** | **0** |
| Equal total weight for each true founder, diagnostic | 120 | 32 | 0 |
| Project roots using true labels, diagnostic | 79 | 73 | 0 |

Recovered counts restrict attention to the 73 switched sites. Other corrections also affect the total. For example, collapsing edges alone recovered 44 errors overall.

**Length scales.** All distances and offsets use $-\log\lambda$, which is $4t/3$ for conventional JC69 length $t$. The original online merge used the model's one-step height for presumed siblings or half a corrected hard-representative distance for other merges, bounded below by both child heights. Expected mismatch entered at the later distance stage. The online MLE variant estimates $d$ from the two soft subtree messages and uses $h=\max(h_i,h_j,(d+h_i+h_j)/2)$. It then recomputes the subtree likelihoods and downstream distances. The original routing and representatives stay fixed to compare length estimators on identical groupings.

The mean offset **increased** from 0.01578 to 0.01744. All eight original streams still had a root inside the dominant span on at least one draw, now on 37/256 draws. The online refit corrected some of the original errors and introduced more elsewhere. The proposed mismatch in scale does not account for that outcome.

**Weighting.** The clock minimizes weighted variance of distances to tips plus their offsets. The weights minimize $w^\top Rw$ subject to nonnegativity and unit sum, using $R_{ij}=\exp(-d_{ij})+10^{-8}I_{ij}$ and a tiny positive floor. This proxy reduced average dominant weight from 0.750 to 0.523. It increased the total error. A correlation model for states need not be the covariance model of estimated clock residuals.

**Edge collapse.** Each internal edge receives a conditional likelihood contrast with its two directional subtree messages and other lengths fixed. For site contrast $z_j=4\langle L_{u,j},L_{v,j}\rangle-1$ and unit-sum bootstrap weights, use

$$
2m\left[\max_{\lambda\in[1/m,1]}\sum_j w_j\log(1+\lambda z_j)
-\sum_j w_j\log(1+z_j)\right].
$$

Contract all internal edges with a statistic below 2.70554 in one pass, then refit the clock root and recompute belief propagation. The cutoff is heuristic. The same sites chose the tree and the edge lengths, and the null lies on a boundary. No calibrated likelihood-ratio significance claim is made.

### Why the small bias persists

Signed calibration error is mean confidence minus accuracy. Negative values indicate underconfidence. A three-way ancestor can already be an unrooted degree-three vertex. Placing the root inside an edge creates two root children even when no weak internal edge remains.

| Setting | Replay, pp | Collapse, pp | Internal-node root, pp |
| --- | ---: | ---: | ---: |
| Balanced binary | +0.124 | +0.125 | +0.491 |
| Balanced ternary | −0.298 | −0.301 | −0.045 |
| Balanced four-way | −0.269 | −0.289 | −0.017 |
| Skewed | −0.291 | −0.322 | −0.053 |
| Deep binary | −0.679 | −0.530 | +3.937 |
| Low storage noise | −0.307 | −0.313 | −0.056 |
| Higher storage noise | −0.234 | −0.230 | +0.033 |

Of 128,000 ternary sites, 3,739 had exactly one changed founder. Those sites averaged 89.445% confidence and 99.679% accuracy, contributing **−0.299 pp** to the overall gap. In four-way trees the analogous contribution was −0.257 pp. Looking at individual ternary draws where the single changed founder was isolated by the root split, 1.115% of all site-draw pairs met that condition. They averaged 74.88% top confidence and 96.56% accuracy. The draw-level and ensemble statistics use different denominators.

The pattern supports the proposed loss of confidence on isolated changes. Collapsing weak edges alone left the bias in place. Restricting roots to internal nodes reduced it in the low-noise multifurcating cases and caused substantial overconfidence in deep binary trees.

### Replication without hidden labels

Two rules tried to infer the two minority groups before projecting an offending root. A lightest-pair rule picked the unique least numerous pair of terminal siblings comprising at most 10% of observations. On 512 new skewed streams it corrected 155 errors, introduced 446 and raised the total from 589 to 880. An alternative picked the two tips with greatest mean distance to the other groups, including offsets, requiring the same adjacency and size constraint. On 512 different new streams it moved only 2 of 16,384 roots and changed no calls. Edge collapse reduced the respective replay totals from 589 to 512 and 554 to 507.

These are exploratory comparisons with disjoint fresh seeds. The figures in `visible.csv` and `separated.csv` for whether a pair was found or moved describe the attempted intervention in that stream across all comparison arms.

A third independent split (seed 780159) compared five methods on identical streams. The table shows observed counts across all sites. Each stream contributed 1,000 sites.

| Setting | Streams | MLE replay | Collapse | Internal node | Both | Expected mismatch |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Skewed | 512 | 611 | 527 | 556 | 465 | 388 |
| Balanced ternary | 512 | 143 | 140 | 139 | 136 | 286 |
| Balanced four-way | 512 | 83 | 92 | 82 | 81 | 256 |
| Balanced binary | 256 | 2,576 | 2,576 | 2,609 | 2,609 | 2,571 |
| Deep binary | 256 | 100,163 | 100,125 | 102,925 | 102,783 | 100,040 |

For skewed streams the combined rule changed observed error by −0.0285 pp [−0.0436, −0.0156] relative to replay, and reduced signed underconfidence from −0.308 to −0.045 pp. The original expected-mismatch rule made fewer errors there, with a larger calibration gap of −0.354 pp. In deep binary trees the combined rule increased observed error by 1.023 pp [0.885, 1.168] and produced +4.253 pp overconfidence. Intervals are descriptive paired whole-stream percentiles over 4,000 resamples. The results argue against universally forcing the root to be a node.

See `structure.csv`, `skew_switches.csv`, `skew_draw_counts.csv`, `skew_position.csv`, `projection.csv`, `switch_by_position.csv`, `founder_strata.csv`, `outgroups.csv`, `node_replication.csv` and the accompanying stream-level tables.

## 4 · Controlling risk using independent streams

### What failed with fixed thresholds

The pilot defined 12 cutoffs corresponding to the highest 0.25%, 0.5%, 1%, 2%, 5%, 10%, 20%, 30%, 50%, 70%, 90% and 100% of confidence scores. A separate exploratory calibration sample of 4,096 streams per regime tested them in that order. No cutoffs were chosen on the calibration labels.

At the first deep-drift cutoff, 1,413 streams produced 11,548 calls and 464 errors (4.018%). The log evidence at a 5% risk target was 0.051, below $\log 20=2.996$. Even with no errors, the evidence for this particular test was limited by

$$
\log E \le \frac{\alpha\sum_s C_s}{(1-\alpha) L}
=\frac{0.05\cdot11548}{0.95\cdot1000}=0.608.
$$

Here $L$ is a valid upper bound on the number of calls from any one stream. In the skewed case, 18,836 calls were all correct but concentrated in only 21 of 4,096 streams, and the first cutoff still failed. Both sequences stopped there. Avoiding a multiple-testing penalty alone cannot solve this lack of power.

A fixed number $q$ of answers per stream makes $L=q$ and controls the influence of individual streams. After exploring threshold, capped-threshold and quota rules on the initial splits, I froze new sequences of quotas and generated separate calibration and test panels. The main results below use the unmodified JC69 MLE replay and rank by mean confidence in each stream. No oracle probabilities enter the decision rule.

### The test and its assumptions

For a fixed candidate policy let $C_s$ be calls and $W_s$ wrong calls on stream $s$. Assume independent, identically distributed streams from a fixed generator with $0\le W_s\le C_s\le L$. Sites within a stream may be arbitrarily dependent. For $\mathbb E C_s>0$, the target is

$$
R=\frac{\mathbb E W_s}{\mathbb E C_s},\qquad
Z_s=\frac{W_s-\alpha C_s}{L}\in[-\alpha,1-\alpha].
$$

Then $R\le\alpha$ if and only if $\mathbb E Z_s\le0$. This is a ratio of expectations. For a fixed quota it is also the expected fraction wrong per stream.

Test the conservative null $\mathbb E Z_s\ge0$. For each $\eta$ in the fixed set $\{0.025,0.05,0.10,0.20,0.40,0.70,0.90,0.99\}$, form a nonnegative product and average the eight products,

$$
E=\frac18\sum_\eta\prod_s\left(1-\frac{\eta Z_s}{1-\alpha}\right).
$$

Each factor has expectation at most one under the null. Stream independence gives $\mathbb E E\le1$ for the mixture, so Markov's inequality bounds the chance of $E\ge1/\delta$ by $\delta$. In each preordered sequence, stop at the first failure and return the last passing quota. Any false certification requires rejecting the first true null in that sequence. The probability is at most $\delta$ even if risk varies nonmonotonically. The same calibration data may be used across the candidates.

The four sequences are two regimes crossed with two targets. Taking $\delta=0.05/4$ controls the chance of any false certification in this confirmatory family at 5% by a union bound. There is no extra division by the 12 steps within each sequence. Exploratory scans, descriptive intervals and comparisons of alternative estimators are outside this family.

| Regime | Calibration streams | Held-out streams | Ordered quotas, calls per 1,000 |
| --- | ---: | ---: | --- |
| Deep | 8,192 | 2,048 | 5, 8, 10, 12, 13, 14, 15, 16, 17, 18, 20, 25 |
| Skewed | 2,048 | 1,024 | 100, 200, 300, 400, 500, 600, 700, 800, 900, 950, 990, 1,000 |

| Regime | Target | Selected quota | Coverage | Held-out errors / calls | Empirical error | True-tree risk |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Deep | 5% | 16 | 1.6% | 1,548 / 32,768 | 4.724% | 4.719% |
| Deep | 1% | 0 | 0% | 0 / 0 | Undefined | Undefined |
| Skewed | 5% | 1,000 | 100% | 1,166 / 1,024,000 | 0.114% | 0.113% |
| Skewed | 1% | 1,000 | 100% | 1,166 / 1,024,000 | 0.114% | 0.113% |

In deep drift, 16 passed with log evidence 7.220. At 17 the statistic was 4.333, just below the required $\log 80=4.382$. The stopping rule gives the last certified quota on this grid. It does not prove that 17 is unsafe or that 16 is optimal.

**Scope.** This guarantee concerns population-average selective risk for independent future streams with the same distribution as the labeled calibration simulations. There is no guarantee on each individual stream. Of 2,048 held-out deep streams, 947 had zero errors, 742 had one, and 359 had at least two. The skewed experiment observes all 100 samples, so it cannot certify early decisions before minority lineages arrive. The simulations alone provide no guarantee under an unknown sampling mechanism or distribution shift.

### A hard limit for the 1% target

In the binary simulation the root symbol is uniform. Each of its two independent outgoing edges preserves the symbol with probability $1-p$ and substitutes each alternative with probability $p/3$. Even if both child symbols are revealed exactly, the most favorable observation at $p=0.21$ is an agreement. The smallest possible Bayes error over the 16 child pairs is

$$
e_{\min}=\frac{p^2/3}{(1-p)^2+p^2/3}=0.0230118973.
$$

Given both children, their descendants contain no further information about that root symbol. The posterior given any descendant data is a mixture of the 16 child-conditioned posteriors, so its largest entry cannot exceed $1-e_{\min}$. Independent root sites rule out extra cross-site information. Every nonempty selection therefore has conditional error at least **2.301% in expectation**, even with the true tree. A particular finite sample can realize a lower empirical error.

See `ltt_paths.csv`, `policy_diagnostics.csv`, `confirm_paths.csv`, `confirm_selected.csv`, `confirm_errors.csv` and `quota_distribution.csv`. The stream error columns in `confirm_errors.csv` follow the quota order for the corresponding regime.

### Statistical background

The ordered test follows [Angelopoulos et al., Learn then Test](https://arxiv.org/abs/2110.01052). The product construction is a fixed-bet mixture in the framework of [Waudby-Smith and Ramdas, Estimating means of bounded random variables by betting](https://arxiv.org/abs/2010.09686). The finite-product argument above gives the test used here directly. The data and measurements are from this project.


## 5 · Reproducing the study

The archive contains the source for this follow-up, the unchanged baseline modules and three reference CSVs from the [original benchmark](https://github.com/DebasisX/bio-com-research/tree/59e680bde471b8bcd55f7ff9302b6e4f20a275c3/jc69_benchmark), the figure and the measured results. All result filenames above are relative to `results/`. Regenerating raw streams requires no network access. Compiled objects and caches are excluded.

The reference run used Python 3.12, g++ 14 on Linux and the pinned packages in `requirements.txt`. In a fresh extraction, set up the dependencies and run the fast checks.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
sh run.sh check
```

The checks compare JC69 fits to Brent solutions, compare 60 edge contrasts to dense matrix pruning, verify 48 weighted clock optima against numerical minimization, regenerate two original streams, enumerate the 16 first-child pairs and recompute all 34 ordered tests from 13,312 calibration and test rows. These rows contain the per-stream error counts at all 12 quotas. They suffice to verify the selected policies without storing every simulated site.

For the full rerun, use a separate extraction to preserve the supplied tables. The command below rebuilds the results, creates roughly 1.3 GiB of intermediate data and limits numerical libraries to one thread per worker.

```sh
JOBS=7 sh run.sh full
```

To reproduce the optional full comparison with the older replay, first complete the full run and then use the included baseline generator. The original comparison on this machine matched **1,792,000 calls and their maximum probabilities exactly** across both methods, all seven scenarios and 128 streams per scenario. Last-bit differences across compilers are possible.

```sh
python3 baseline/paired.py --only-end --jobs 7 --cache cache/archived
python3 verify.py --archived cache/archived
```

### Simulation design

Uniform independent root symbols, symmetric substitutions to each of three other symbols and independent edges conditional on their parent. The observed leaves arrive in random order. The original paired panel uses seed 71831 with 128 trials per scenario. Balanced binary uses branching 2 and depth 5. Ternary and four-way trees use depth 3. Skewed uses depth 3 with 95, 2 and 3 leaves across the founders. These scenarios use per-edge substitution probability 0.01. Deep uses binary branching, depth 6 and probability 0.21. The two fault cases use the same latent ternary streams, perturbing stored representative bits at rates 0.0001 and 0.001 per insertion. These fault cases concern the routing sketch only.

The main estimate uses eight groups and 32 shared exponential-weight draws across 1,000 sites. Each soft centroid stores a normalized subtree likelihood. Shared column weights generate one distance matrix per draw. Each draw uses neighbor joining and fits the minimum-variance clock root before computing the posterior. Bootstrap variability describes the compressed data used by the estimator. It does not provide a confidence set for the true tree.

| Scripts | Purpose |
| --- | --- |
| `sample.py`, `rank.py` | Original 8, 16 and 32-group replays and exploratory splits 920462 and 920463 |
| `structure.py`, `ablate.py`, `ablation_scores.py` | Frozen routing, refitted merge lengths, clock weights, contraction and calibration |
| `projection.py` | Intervention using hidden founder identities |
| `visible.py`, `node_replication.py` | Disjoint follow-up panels 780149, 780151 and 780159 |
| `ltt.py`, `confirm.py` | Exploratory threshold tests and independent confirmation using seeds 3910027 and 3910028 |
| `ranking_diagnostics.py`, `frontier.py`, `plot.py` | Paired resampling, held-out rankings, quota distribution and figure |
| `verify.py` | Numerical checks, independent recomputation and optional archive comparison |

The stored predictions are end-of-stream outputs. The benchmark harness deliberately retains intermediate arrays for diagnostics. Its disk and process memory use should not be interpreted as the storage budget of a deployed estimator. The dense messages alone require order $Km$ values. Storing all distance draws adds order $BK^2$ values and retaining site weights or complete support draws adds order $Bm$.

