# Adaptive roots and mixed streams

How should the reconstruction algorithm choose a root when the number of founders is unknown? Can a fixed error target survive a mixture of easy and difficult streams? These experiments use synthetic four-state strings with independent sites and uniform root symbols.

**Main findings**

- The degree-four BIC rule preserved most of the performance on deep binary trees. It often ignored a plausible three-way root. The degree-three variant recovered more of the skewed-stream errors.
- A separate rule using agreement across bootstrap draws reduced 300 errors to 216 on a fresh skewed panel. It made 593 errors against 521 for the original estimator in the higher storage-noise setting.
- The exact pointwise error floor at depth six is **2.92058%** with only the leaves visible. Revealing the first two children would lower the floor to 2.30119%.
- The mixture experiment uses an independent 64-site sample to choose a difficulty class for 1,000 scored sites. The two calibration distributions are deliberately well separated. Intermediate noise levels test the boundary of that assumption.

![Root strategies and selective performance](results/adaptive.png)

The [final audit](../audit/) changes root and descendant branching independently. It shows that the majority rule can track descendant geometry, even with leaf count fixed. The [technical report](../REPORT.md) derives the infinite-depth limit and replays a smaller easy quota.

## A sharper limit on exact reconstruction

Let the branching factor be $b$, the depth be $g$, and $0<p<3/4$. Each edge independently preserves its parent's symbol with probability $1-p$ and switches to each other symbol with probability $p/3$. Assume a known complete tree, uniform priors, generation-$g$ leaves only, and no information shared across sites.

Let $q_g$ be the largest possible single-symbol posterior across **all** patterns of observed leaves. The following recursion gives its exact value.

$$
q_0=1,\qquad a_g=\frac p3+\left(1-\frac{4p}3\right)q_g,\qquad
q_{g+1}=\frac{a_g^b}{a_g^b+3((1-a_g)/3)^b}.
$$

**Proof.** For a normalized child likelihood $v$, the incoming likelihood for parent symbol $i$ is proportional to $f(v_i)=p/3+(1-4p/3)v_i$. A one-hot leaf therefore gives a largest-to-smallest message ratio of $(1-p)/(p/3)$. Multiplying $b$ messages bounds every pairwise odds ratio by the product of those bounds. When all leaves agree, all $b$ ratios attain their maxima in the same direction, with the three alternatives tied.

The generation-zero leaves therefore give a finite bound $R_1=((1-p)/(p/3))^b$ at depth one. This starts the finite-ratio induction for every $g\ge 1$.

Inductively, suppose a child likelihood has component ratios at most $R$ and put $u=\min_i v_i$. Its maximum is at most $\min(Ru,1-3u)$. Thus its outgoing ratio is bounded by

$$
\frac{f(\min(Ru,1-3u))}{f(u)}.
$$

This increases up to $u=1/(R+3)$ and decreases thereafter. The maximizing vector is $(R,1,1,1)/(R+3)$ up to permutation. The unanimous leaf configuration attains it by the induction hypothesis. Multiplying $b$ copies attains the parent ratio simultaneously against all alternatives. A ratio bound $R'$ implies maximum posterior at most $R'/(R'+3)$, giving the displayed recurrence and equality. This also explains why a bound on the largest coordinate alone would miss a needed step concerning the three alternatives.

| Leaves observed at generation | Highest posterior | Minimum conditional error |
| --- | ---: | ---: |
| 1 | 97.69881% | 2.30119% |
| 2 | 97.21910% | 2.78090% |
| 3 | 97.11110% | 2.88890% |
| 6 | 97.07942% | 2.92058% |

These values use $b=2$ and $p=0.21$. The earlier bound from revealing the first-generation children holds at every depth by conditional averaging. The recurrence sharpens it when only later leaves are observed. The bound concerns the conditional probability of error before observing the true root. A finite test sample can realize a lower fraction of errors. Additional cross-site constraints or earlier observations change the calculation.

[Exact calculations](results/limits.csv) use rational arithmetic. [Independent verification](limits.py) enumerates 198,384 labeled patterns across small trees and checks the unanimous extremum by dense matrix propagation through depth six.

## Root geometry

A three-way root can be a degree-three vertex of an unrooted tree. Contracting an internal edge in an unrooted binary tree instead produces a vertex of degree at least four. These are different sets of root candidates. Even a deep binary simulation can have a contracted edge somewhere in its fitted tree.

The replay keeps the previous $K=8$ online sketch, 32 bootstrap draws, 1,000 sites and clock offsets. The online compressor uses the nominal edge rate as in the baseline. The root selector itself receives only the fitted tree and the offsets. It sees no founder labels, generating topology or regime flag.

1. Fit the JC69 pair distances and neighbor-joining tree for each shared-column draw. Apply the [previous conditional weak-edge rule](../ancestry_followup/README.md) with cutoff 2.70554. This cutoff is a heuristic after topology selection.
2. Minimize the mean squared residual of root-to-tip distances plus offsets about their mean. The analytic edge optimizer includes limiting endpoints so the infimum of an open edge is well defined. The continuous candidate has loss $V_e$. Also compute the minimum node loss $V_n$ over vertices with degree at least four or, separately, three.
3. Select the node if it exists and $k\log(V_n/V_e)\le c$ for $k$ retained groups. Otherwise use the continuous root. The loss floor is $10^{-24}$. The one-parameter penalties are $c=2$ for AIC and $c=\log k$ for BIC. The mean height and fitted noise variance are common to the alternatives. With eight groups the penalties are 2 and 2.079.
4. Compute the posterior on that draw, average the 32 posterior vectors and then make the call.

This is a Gaussian clock-residual score using [the AIC and BIC penalty convention](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/AIC.html). Shared ancestry makes the residuals dependent and the tree was estimated from the same sites. The scores are heuristic model comparisons. They do not constitute a likelihood-ratio significance test or a posterior over root positions.

### Paired errors on the earlier panels

| Rule | Original skew, 128k | Replication skew, 512k | Replication binary deep, 256k |
| --- | ---: | ---: | ---: |
| JC69 replay | 152 | 611 | 100,163 |
| Collapse, continuous root | 108 | 527 | 100,125 |
| Collapse, always internal node | 100 | 465 | 102,783 |
| BIC, degree ≥ 4 | 115 | 553 | 100,136 |
| AIC, degree ≥ 4 | 115 | 553 | 100,135 |
| BIC, degree ≥ 3 | 108 | 491 | 100,181 |
| AIC, degree ≥ 3 | 108 | 491 | 100,165 |

On the replication panel, a degree-four candidate existed on 100% of skewed draws. BIC selected it on just **1.53%**. With degree three allowed, the rate was **39.08%**. In deep drift, 23.58% of draws had a degree-four candidate somewhere, and the two BIC node-selection rates were 0.134% and 3.186%. A weak edge elsewhere need not identify the root. The experiment did not label any specific fitted edge as the true basal edge.

The earlier MLE refit kept the online representatives, memberships and greedy merge order fixed by assertion. Changing the fitted merge lengths and likelihoods led to the 209 errors. Changed merge order cannot explain them. In the earlier 152-to-108 comparison, 44 errors were corrected overall, of which 43 belonged to the 73 original regressions.

[All root comparisons](results/root_scores.csv) · [Per-stream results](results/root_streams.csv.gz) · [Implementation](roots.py)

### Fresh test of a stream-wide decision

After inspecting the earlier panels, I added one heuristic. If more than 16 of 32 draws contain a vertex of degree at least four after contraction, root all of that stream's contracted trees at their best internal vertex, allowing degree three. Otherwise keep continuous rooting. This measures the presence of a multifurcation anywhere in the tree. It does not require the same split to recur. A second variation applies degree-three BIC on the qualifying streams. Both use only observed data.

Seed 780211 generated **256 new streams per row**, each with 1,000 sites. The two fault settings reuse the latent ternary streams with different representative-bit fault rates. They are paired conditions.

| Setting | Streams qualifying | Replay errors | Continuous after collapse | Always node | Majority then node | Majority then BIC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Balanced binary | 1 | 2,553 | 2,553 | 2,588 | 2,552 | 2,553 |
| Balanced ternary | 256 | 91 | 85 | 73 | 73 | 84 |
| Balanced four-way | 255 | 34 | 25 | 24 | 24 | 25 |
| Skew 95% | 256 | 300 | 256 | 216 | 216 | 242 |
| Deep binary | 8 | 99,305 | 99,313 | 102,299 | 99,333 | 99,308 |
| Lower fault rate | 256 | 95 | 111 | 108 | 108 | 110 |
| Higher fault rate | 247 | 521 | 552 | 593 | 593 | 593 |

Relative to replay, majority then node changed skew error by **−0.0328 percentage points** with a paired 95% percentile interval [−0.0547, −0.0141]. Deep error changed by **+0.0109 points** [−0.0246, +0.0516]. The higher fault setting worsened by 72 calls. The exploratory intervals resample whole streams 4,000 times. An interval spanning zero does not establish equivalence. Keep the baseline available, particularly with noisy representatives.

[Fresh scores](results/support_scores.csv) · [Per-stream results](results/support_streams.csv.gz) · [Implementation](support.py)


## Mixed streams and selective risk

A fixed quota is unchanged by a strictly increasing recalibration **within** a stream, provided that ties are resolved identically. Using confidence to decide a partial last round across streams can break that invariance. Fitting a different tree can reorder sites within a single stream, so neither ranking scheme removes all height or topology effects.

Exchangeability alone does not prove a fixed quota is optimal. For example, sample each stream independently with two calibrated confidences, either $(.99,.98)$ or $(.90,.80)$ with equal probability. Given one stream of each kind and a total budget of two calls, taking one from each has 5.5% expected error. Taking both from the first has 1.5% expected error. A global ranking by true correctness probabilities minimizes expected errors at a fixed total count. Per-stream quotas can be valuable when the estimated probabilities are difficult to compare.

The original [deep-drift data](../ancestry_followup/results/height_summary.csv) also distinguish relative and absolute height. The 22 active streams had shorter fitted heights on average than the other 106. All 128 exceeded the true height. The observed ranking improvement is consistent with differences in sharpness, without identifying a single nuisance shift as the cause.

### Experiment

Two complete binary trees have identical depth six, 64 leaves and 1,000 scored sites per stream. The easy component has per-edge substitution probability 0.01 and the deep component has 0.21. To separate selection from rooting, this experiment uses the original JC69 replay with continuous clock rooting, independently of the new rooting variants.

The estimator also sees 64 independent auxiliary sites from the same tree. It measures mean pairwise disagreement over these sites and chooses the deep model when that value is at least 0.4. This auxiliary sample costs 6.4% as many sites as the scored block. The threshold and the two nominal rate choices are fixed in advance. The selected rate enters the original sketch's sibling rule. The held-out estimator receives neither a true class flag nor a true tree. This design uses prior knowledge of the two possible models.

- Labeled calibration uses 8,192 independent streams per component and simulates the estimator under its correct rate. The test panel has 2,048 new streams of each kind. At test time, the observed auxiliary score selects both the nominal rate and the quota. The independent auxiliary data allow us to account for wrong routing separately.
- For each component and each target $\alpha$, test quotas in a fixed order. The easy grid is 250, 500, 750, 850, 900, 925, 950, 960, 970, 980, 990, 1,000. The deep grid is 5, 8, 10, 12, 13, 14, 15, 16, 17, 18, 20, 25.
- Reserve $10^{-5}$ in probability units for routing errors. For quota $q$, each calibration stream supplies its wrong fraction $W_s/q$ among its top $q$ predictions. At $a=\alpha-10^{-5}$ the test averages $\prod_s[1+\eta(a-W_s/q)/(1-a)]$ over the eight fixed bets in the [previous study](../ancestry_followup/README.md). The independent stream products have expectation at most one under the null that expected error is at least $a$.
- Stop each sequence at the first statistic below 80. Return the last passing quota or zero. Markov's inequality bounds the probability of rejecting a true null by $1/80$. Any false certification in one sequence requires rejecting its first true null. A union bound over four sequences gives a family error probability of at most 5%. No independence of sites within an error count is needed for this test. The result is for this family of four sequences only.

The test uses [Learn then Test](https://arxiv.org/abs/2110.01052) and [betting on bounded means](https://arxiv.org/abs/2010.09686). It controls population-average risk under the stated distributions. It makes no per-stream error promise.

### Held-out measurements

| Target | Easy quota | Deep quota | Coverage | Errors / calls | Overall error | Easy error | Deep error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5% | 1,000 | 18 | 50.9% | 22,432 / 2,084,864 | 1.076% | 1.006% | 4.948% |
| 1% | 990 | 0 | 49.5% | 10,608 / 2,027,520 | 0.523% | 0.523% | Undefined |

At 5% the deep quota of 18 passed with log evidence 5.445. The next candidate, 20, failed at 0.592 against the required 4.382. The earlier 16-call result remains tied to its own calibration run. The new 18-call result uses fresh seeds and a new calibration family. It does not establish that 18 is optimal. In the new test, 1,824 of 36,864 deep calls were wrong.

All three methods below use the same fitted calls and exactly 2,084,864 answers. The global and equal-rank rows are descriptive comparisons. The global method can inspect all confidence scores across the panel.

| How the 5% experiment allocated calls | All selected sites | Deep selected sites | Deep coverage |
| --- | ---: | ---: | ---: |
| Global confidence | 0.271% error | 6.388% error | 3.892% |
| Separate quotas | 1.076% error | 4.948% error | 1.800% |
| Equal quotas | 12.082% error | 24.160% error | 50.900% |

Global ranking produced the fewest total mistakes. The separate quotas kept the observed error below 5% in both components. These objectives lead to different decisions. In the 1% experiment, the separate rule answered only easy streams on this holdout. The corresponding global ranking had just 0.084% overall error but 5.105% error on the deep calls.

### What if the router is wrong?

A single auxiliary column has pairwise disagreement $D\in[0,48/63]$ for 64 four-state leaves. The maximum follows from equal symbol counts. For any leaf, $2^{h-1}$ other leaves are at distance $2h$. Hence, with $\lambda=1-4p/3$,

$$
\mu_p=\mathbb E D=\frac{1}{63}\sum_{h=1}^{6} 2^{h-1}\frac34(1-\lambda^{2h}).
$$

The expectations are 0.09554 and 0.70939. The [one-sided Hoeffding bound](https://cs229.stanford.edu/notes_archive/cs229-notes-all/hoeffding.pdf) over the 64 independent auxiliary columns gives

$$
d_p=\exp\left(-2\cdot64\left[\frac{\mu_p-0.4}{48/63}\right]^2\right).
$$

The upper misrouting probabilities are $1.33\times10^{-9}$ and $6.82\times10^{-10}$ after rounding upward. There were zero misroutes among all 20,480 calibration and held-out samples. The bound uses the independent columns, without treating the 2,016 pairs as independent.

For class proportions $\pi_r$, nominal quotas $q_r$ and misrouting bounds $d_r$, define

$$
G=\sum_r\pi_r(1-d_r)q_r,\qquad
F=\sum_r\pi_r d_r q_{1-r}.
$$

The correctly routed call mass is at least $G$, while the wrongly routed mass is at most $F$. Independence of the auxiliary block and payload conditional on class preserves the calibrated correct-route risk. Allowing every misrouted call to be wrong yields, on the simultaneous calibration event and for $G>0$,

$$
R=\frac{\mathbb E W}{\mathbb E C}\le a+(1-a)\frac{F}{G+F}.
$$

At the 5% target both pure-component bounds are below 5%, so all mixtures of these two fixed components are covered. At the 1% target the bound for an equal mixture is below 1%. A purely deep population has $G=0$ there. Any calls caused by misrouting deep streams into the easy class remain subject to the 2.92058% pointwise floor. The 1% result is an aggregate guarantee for the specified mixture, with no 1% certification for deep calls.

[Routing scores](results/gate.csv) · [Ordered tests](results/quota_tests.csv) · [Held-out comparisons](results/mixture_scores.csv) · [Risk bounds](results/mixture_bounds.csv) · [Calibration counts](results/calibration_streams.csv.gz) · [Held-out counts](results/held_streams.csv.gz)

### Stress test outside the two calibrated models

Keep the estimators and quotas fixed. Generate 256 additional streams per rate with the same tree. Each stream in a row uses the indicated intermediate rate, so it falls outside both calibrated components.

| Substitution probability | Streams routed deep | Coverage at 5% target | Error at 5% target | Error at 1% target |
| --- | ---: | ---: | ---: | ---: |
| 0.03 | 0 | 100% | 3.152% | 2.690% |
| 0.05 | 24 | 90.794% | 5.397% | 4.948% |
| 0.06 | 212 | 18.678% | 6.257% | 6.297% |
| 0.10 | 256 | 1.800% | 0.456% | No calls |

Changing the frequency of the two calibrated generators is different from adding a third generator. The latter produced clear violations here. [Stress test data](results/shift.csv) and [source](shift.py) give the exact counts. Intermediate rates require their own validation or an explicit model of uncertainty across rates.

## Reproduce or audit

Run from the repository root using the [pinned dependencies](../requirements.txt), Python 3.12 and a C++17 compiler on Linux.

```sh
sh adaptive/run.sh check
```

The quick check verifies the finite-tree bounds, small analytic clock examples, all 30 prior controls, sampled replay outputs and the stored results. It reconstructs all four calibration paths from the per-stream error counts using an independent computation. The repository-wide `./check.sh` also covers the previous projects in a temporary directory.

For a full run, work in a fresh checkout because the command rewrites result files. The full experiment generates local intermediate arrays under `adaptive/cache/` which Git ignores.

```sh
JOBS=7 sh adaptive/run.sh full
```

| Source | Inputs and outputs |
| --- | --- |
| [roots.py](roots.py) | Root candidates and paired comparison, seeds 71831 and 780159 |
| [support.py](support.py) | Stream-level majority rule, fresh seed 780211 |
| [limits.py](limits.py) | Exact posterior ceiling and independent small-tree enumeration |
| [mix_data.py](mix_data.py) | Calibration seed 869911 and holdout seed 869912 |
| [mixture.py](mixture.py) | Fixed quota tests, misrouting bounds and matched-count comparisons |
| [shift.py](shift.py) | Four extra substitution rates, seed 869919 |
| [verify_adaptive.py](verify_adaptive.py) | Verification against compressed CSVs and regenerated streams |
| [plot_results.py](plot_results.py) | Figure built from the stored summary tables |

The compressed CSVs contain stream-level observations. In calibration records, `step_1` through `step_12` are error counts for the corresponding class's quota grid in order. In the holdout table, policy suffixes `5` and `1` identify the nominal target percentage, and `cost` is the sum of true-tree conditional error probabilities over the selected sites. Unanswered sets have undefined selective risk.
