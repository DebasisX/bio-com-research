# Ancestral reconstruction from related copies

**Exact limits, compressed inference and selective prediction**

Technical report · DebasisX/bio-com-research · 26 December 2026

## Abstract

A copying process can produce many observations of the same early mistake. We study how accurately one can recover a hidden four-symbol string when copies share a tree, the tree may be unknown, and an estimator can retain only eight groups.

We first solve two deterministic reconstruction problems and derive a sharp posterior bound for complete trees. In a binary tree with a substitution probability of 0.21 per edge, the conditional error for even the most informative generation-six leaf pattern is **2.92058%**. This rules out 1% population error at any positive coverage under that model.

We then fit distances between compressed subtree likelihoods and rank sites within streams. On a mixture of two specified generators, an independently calibrated policy answered **50.9%** of sites with **1.076%** observed error overall and **4.948%** on deep streams. A global confidence ranking made fewer errors overall but exceeded the deep-stream target. Hybrid trees reveal a separate weakness. The presence of a high-degree vertex anywhere in a fitted tree is a poor indicator of how many children the root has.

## What the results establish

| Question | Evidence | Scope |
| --- | --- | --- |
| Is a root unique? | Exhaustive comparisons | Bounded substitutions |
| How certain can a call be? | Sharp pointwise inequality | Known complete tree |
| How well can we rank sites? | Paired simulations | Eight retained groups |
| Which calls meet a risk budget? | Independent calibration | Two specified generators |

In the [first streaming experiment](v3_benchmark/), one founder contributed 95 of 100 leaves. Majority vote missed all 1,317 sites where that founder differed from the root. The compressed estimator missed 28.63% of those sites. This diagnostic uses hidden labels only to evaluate the predictions.

**Decision.** We retain the discrete two-component claim. The rate sweep and storage experiments identify where the model fails. They provide no certificate for a continuous range of rates. All data are simulated strings. The study makes no claims about biological interventions.

[Exact solvers](exact/) · [Likelihood study](jc69_benchmark/) · [Site selection](ancestry_followup/) · [Mixed streams](adaptive/) · [Hybrid tests](audit/)

<!-- page -->

## 1. Two exact reconstruction problems

Let n denote the number of input strings or tree nodes, m the string length and k a nonnegative error budget. Every observed string has the same length over the alphabet A, T, G, C. A substitution changes one position. We use two distinct meanings of the budget.

### Independent columns

At most k copies may disagree with the original at each position. A candidate symbol is feasible precisely when it has at least n − k votes in that column. As the feasible set is the Cartesian product of the column sets, the answer is unique exactly when every column has one qualifying symbol. The implementation returns IMPOSSIBLE for both empty and non-singleton solution sets.

With copies ATGC, ATTC and ATGC and k = 1, only ATGC qualifies. Removing one ATGC makes G and T both possible at the third position. Row-major counting takes O(nm) time and O(m) extra space.

### Shared budgets on a known tree

A parent array specifies a rooted tree. An empty entry hides that node's string. Every edge may change at most k positions across the entire string. Among feasible assignments, minimize the sum of all edge Hamming distances. Distinct minimizing roots give AMBIGUOUS. Multiple histories sharing the same optimal root yield that root.

Prune branches without observations and fill unanimous columns at zero cost. For a remaining column, let D(u,c) be the minimum substitutions below u with symbol c at u, temporarily ignoring edge budgets. A contradictory observation has infinite cost. Each child v contributes its minimum over symbols x, including the substitution from c to x.

$$
D(u,c)=\sum_{v\in\mathrm{children}(u)}\,\min_x\{D(v,x)+\mathbf{1}_{x\ne c}\}.
$$

The per-column minimum at the root is a lower bound. Charge the excess over that minimum when choosing the root. On an edge from parent symbol c to child symbol x, charge the chosen term minus its minimum. These nonnegative charges telescope to the total excess over the column bound. Iterative deepening finds the first feasible total. A memoized state retains the column, remaining slack and remaining edge budgets.

**Regression test.** For parent indices [−1, 0, 1, 0, 0], two hidden nodes followed by GA, TA, AT and k = 1, the unique root is AA at cost 3. A separate assignment vector per column prevents later recursion from overwriting a pending parent's label.

The search can take exponential time. The [C++ comparisons](exact/reconstruction_tests.cpp) passed 276,212 independent-column cases and 205,056 tree cases. These counts describe the tested inputs, with no claim of polynomial runtime for trees.

<!-- page -->

## 2. A sharp limit from the first generations

In the stochastic model, sites start independently and uniformly. Each edge independently keeps a symbol with probability 1 − p and sends it to each alternative with probability p/3, with 0 < p < 3/4. At depth one a most frequent child symbol maximizes the posterior. Counting all child patterns with uniform tie breaking gives these [exact results](v3_benchmark/exact.txt) at p = 0.01.

| Children | Forced error per site | All 1,000 sites correct |
| --- | ---: | ---: |
| 2 | 1.000000% | 0.004317% |
| 3 | 0.023200% | 79.29248% |
| 4 | 0.010176% | 90.32416% |

With two children, a disagreement is a tie. Abstaining on disagreements lowers conditional error to 0.003401% at 98.0133% coverage. The average forced error and the smallest attainable conditional error answer different questions.

### Theorem for complete trees

Let Q denote the greatest posterior probability of any root symbol over all leaf patterns in a complete b-ary tree of a given depth. Only the final generation is visible. With $f(u)=p/3+(1-4p/3)u$, this maximum satisfies

$$
Q_0=1,\qquad a=f(Q_g),\qquad Q_{g+1}=\frac{a^b}{a^b+3((1-a)/3)^b}.
$$

**Proof.** A one-hot leaf produces largest-to-smallest likelihood ratio $(1-p)/(p/3)$ after crossing one edge. Multiplying b messages gives the finite bound $R_1=((1-p)/(p/3))^b$. Agreement attains it against each of the three alternatives at once.

At every later step let R bound all component ratios of a normalized child likelihood v, and let u be its smallest component. Its largest component is at most $\min(Ru,1-3u)$. After crossing an edge the ratio is at most

$$
\frac{f(\min(Ru,1-3u))}{f(u)}.
$$

The first branch increases up to $u=1/(R+3)$ and the second decreases thereafter. The maximizing child vector is proportional to (R, 1, 1, 1), attained inductively by unanimous leaves. Multiplying b such messages with the same favored symbol attains the parent ratio. A ratio bound R implies a maximum normalized coordinate of R/(R+3), giving the recursion.

The [enumerator](adaptive/limits.py) independently checks 198,384 labeled patterns on small trees. Together with the two exact solvers this gives **679,652 exact checks**. The depth-six result follows from the proof and exact arithmetic.

<!-- page -->

## 3. The limiting error and what it means

For the binary model with p = 0.21, consider the ratio r of the likelihood of unanimous A leaves given one particular alternative root to their likelihood given A. The previous theorem makes this pattern extremal. Crossing an edge and combining the two independent child messages gives

$$
r_0=0,\qquad r_{g+1}=\left(\frac{7+93r_g}{79+21r_g}\right)^2,\qquad 1-Q_g=\frac{3r_g}{1+3r_g}.
$$

| Observed depth | Largest posterior | Minimum conditional error |
| --- | ---: | ---: |
| 1 | 97.698810% | 2.301190% |
| 2 | 97.21910% | 2.78090% |
| 3 | 97.11110% | 2.88890% |
| 6 | 97.079420% | 2.920580% |
| Limit | 97.079031% | 2.920969% |

### Selecting the fixed point

The recurrence is increasing on [0, 1]. Starting from zero the iterates rise and remain bounded above by every nonnegative fixed point. Continuity gives convergence to the least such point. Substituting $x=\sqrt{r}$ into the fixed-point equation yields

$$
(x-1)(21x^2-72x+7)=0,\qquad x_*=\frac{72-\sqrt{4596}}{42}.
$$

Thus the limiting ratio is 0.010029521629. The error floor increases from 2.920579752188% at depth six to 2.920968731449% in the limit, a difference of **0.000388979 percentage points**. The [numerical check](audit/verify.py) compares six rational iterates with the posterior recursion, then verifies the closed form with high-precision decimal iteration.

### Consequence for abstention

For each observed pattern, the conditional error of any chosen symbol is at least 1 − Q. Selection based on other independent sites or independent randomization cannot improve that site's conditional posterior. Averaging over any set of calls with positive probability preserves the lower bound. The same conclusion holds for a procedure that only sees a compressed version of the leaves.

Even an oracle given the full tree must abstain at a 1% target on this deep component. A finite test panel can still realize fewer errors by chance. The limit describes the best possible evidence at a single observed generation. Earlier observations or a structured prior change the problem.

**Asymptotic context.** Here $b(1-4p/3)^2=1.0368$. The Kesten–Stigum condition in [Mossel and Peres](https://arxiv.org/abs/math/0107033) guarantees persistent information about the root in level counts. Our bound asks how certain even the most informative leaf pattern can make a single call.

<!-- page -->

## 4. Estimating ancestry with eight groups

For an incoming string, compare its Hamming distances to retained representatives. Merge close observations and, when the budget is exceeded, merge the closest pair. Retain the larger group's representative, an estimated height, and four likelihoods per site. For each merge, propagate both child likelihoods over their fitted edges, multiply and normalize. A dense matrix calculation checked all 36,481 folds and merges in the [paired replay](jc69_benchmark/).

### Distance between uncertain endpoints

At site j, let $x_j$ and $y_j$ be normalized four-state likelihoods for two fitted groups. Let $\lambda$ be the path contraction. Define $z_j = 4\langle x_j,y_j\rangle - 1$. A uniform prior and the symmetric transition matrix give a pair likelihood proportional to $1+\lambda z_j$ when the two fitted subtrees are conditionally independent given their endpoints. With normalized site weights $w_j$, the log likelihood and curvature are

$$
\ell(\lambda)=\sum_j\, w_j\log(1+\lambda z_j),\qquad
\ell''(\lambda)=-\sum_j\,\frac{w_j z_j^2}{(1+\lambda z_j)^2}.
$$

Uniform messages have $z_j = 0$ and contribute no distance information. For any nonzero contrast of positive weight the objective is strictly concave on its finite interior. The solver flags a flat likelihood, checks endpoints on [1/m, 1] and uses safeguarded Newton steps. On 1,920 random soft fits, the maximum discrepancy from an independent Brent solver was 4.663 × 10⁻¹⁵. In the full replay 46,531 of 2,118,048 fits took more than eight iterations.

### From distances to calls

Each of 32 draws assigns independent exponential weights to the sites and normalizes them. Every pair uses the same weights within that draw. Neighbor joining uses distances in units of minus log contraction. A clock fit accounts for group heights. Tree pruning gives the root probabilities, averaged across draws. Fitted groups and roots can still be wrong.

| Paired result | Expected mismatch | Likelihood fit | True tree |
| --- | ---: | ---: | ---: |
| Deep forced error | 38.674% | 38.876% | 37.481% |
| Deep calibration error | 6.654 pp | 0.744 pp | 0.355 pp |
| Deep Brier score | 0.52541 | 0.51932 | 0.50365 |
| Skewed errors / 128,000 | 79 | 152 | 78 |

The [paired scores](jc69_benchmark/results/point_scores.csv) hold grouping, arrival order and weights fixed. Calibration uses 15 equal-width bins weighted by occupancy. Brier score sums squared probability errors over four states. Calibration improved in deep drift even as forced error rose. With K groups the online estimator stores O(Km + K²) entries. Offline replay adds a merge history. The vectorized query also allocates O(Bm + K²m + BK²) workspace for B draws.

<!-- page -->

## 5. Testing root geometry on hybrid trees

In the [skewed replay](ancestry_followup/), 73 additional mistakes came from just eight streams after changing distances. A diagnostic using hidden founder labels for root placement removed all 73. Contracting weak edges recovered 43 of those mistakes using observations alone. A separate panel then favored a rule that switches to internal-node rooting when a majority of draws contain any vertex of degree at least four.

We varied the root and descendant branching factors independently. The first digit in each pattern is the number of root children. Each subsequent digit gives the branching at the next level. All policies share each stream's eight-group sketch, 32 draws and tie priorities.

![Node selection across the primary patterns and equal-size controls](audit/results/root_choices.png)

| Pattern | Leaves | Anywhere / 256 | Local / 256 | Wrong anywhere | Wrong local |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2222 | 16 | 3 | 0 | 2,639 | 2,639 |
| 2333 | 54 | 256 | 1 | 2,591 | 2,582 |
| 3222 | 24 | 2 | 45 | 226 | 228 |
| 3333 | 81 | 255 | 90 | 141 | 139 |

**At p = 0.01**, each row contains 256,000 sites. The local rule requires more than 16 continuous clock roots within 1/16 of fitted height of an internal vertex. Both rules then use the best internal vertex for each draw. The table counts policy activations. An endpoint of the continuous optimizer can coincide with the chosen node.

The anywhere rule follows descendant branching even with the leaf count held fixed. The local test stayed off in 211 of 256 ternary-root streams with binary descendants. Its error differences from the original rule are small. The paired 95% resampling intervals in percentage points are [−0.01484, 0.00664] for 2333 and [−0.00079, 0.00273] for 3222. Both include zero.

[Trigger counts](audit/results/root_choices.csv) · [Paired scores](audit/results/hybrid_scores.csv) · [Design and sensitivity tests](audit/)

<!-- page -->

## 6. Root averaging and selective ranking

After contracting weak edges, we compare the best continuous clock root and the best vertex of degree at least three. With k retained groups and residual variances for the node and edge denoted by $V_n$ and $V_e$, the per-draw BIC comparison uses

$$
\Delta=k\log(V_n/V_e)-\log k,\qquad w_n=(1+\exp(\Delta/2))^{-1}.
$$

The existing BIC rule already averages over the 32 draws, picking the node on each draw where the difference is nonpositive. The blend also mixes node and edge probabilities **within** each draw using the displayed weight. Both rules are heuristic because the clock residuals are correlated. The [rate sweep](audit/results/hybrid_scores.csv) pools the two hybrid patterns 2333 and 3222 at each rate.

| p | Sites | Continuous | Anywhere | Local | BIC | Blend |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 512,000 | 2,808 | 2,817 | 2,810 | 2,825 | 2,810 |
| 0.03 | 256,000 | 4,426 | 4,464 | 4,418 | 4,406 | 4,425 |
| 0.06 | 256,000 | 10,153 | 10,309 | 10,103 | 10,127 | 10,123 |
| 0.10 | 256,000 | 20,199 | 20,893 | 20,250 | 20,205 | 20,229 |
| 0.15 | 256,000 | 37,615 | 38,634 | 37,639 | 37,600 | 37,607 |

Entries count wrong symbols. At p = 0.10, the anywhere test chose a node on 128/128 binary-root hybrids and 0/128 ternary-root hybrids. Just two of the 256 streams were within two votes of a tie. Instability at the majority threshold cannot explain most failures. No alternative wins across all rates.

### Which sites should be answered?

Hold the chosen symbols fixed and compute each call's conditional error using the true tree. On the [128-stream deep panel](ancestry_followup/results/rank_replication.csv), the original stream-specific thresholds accepted 633 sites from just 22 streams at 6.070% oracle risk. Sorting all scores together selected 633 sites with only 300 in common.

| Ranking | Oracle risk at 633 calls | Oracle risk at 4,255 calls |
| --- | ---: | ---: |
| Global mean confidence | 4.621% | 6.123% |
| Within-stream rank | 3.954% | 5.670% |
| True-tree risk for fixed calls | 3.624% | 5.000% |

Within-stream ranks survive strictly increasing score transformations within a stream. They closed 66.9% of the first ranking gap. In an [independent test](ancestry_followup/results/confirm_selected.csv), a calibrated quota of 16 per deep stream made 1,548 errors in 32,768 calls, or 4.724% at 1.6% coverage. Difficulty can vary in a mixture, motivating separate quotas.

<!-- page -->

## 7. A risk guarantee for two generators

Each stream has 64 leaves on a depth-six binary tree. The two components have p = 0.01 and p = 0.21. We use the original continuous clock estimator here, independently of the rooting experiments. The auxiliary router selects both the nominal rate for grouping and the number of sites to answer. A separate set of 1,000 scored sites supplies the ranked calls.

### Independent calibration across streams

For a fixed positive quota q, let $W_s$ count wrong calls in stream s and let $X_s = W_s/q$ be its error fraction. This has mean equal to population error per call because every stream makes q calls. Calibration simulates 8,192 independent streams per component under the correct rate. Arbitrary dependence among sites in a stream is allowed. For target risk $\alpha$, reserve 0.00001 for routing. Test each candidate quota at the adjusted risk $a = \alpha - 10^{-5}$ using the statistic

$$
E=\frac{1}{8}\sum_{\eta}\,\prod_s\,\left(1+\eta\,\frac{a-X_s}{1-a}\right).
$$

The eight bets are 0.025, 0.05, 0.1, 0.2, 0.4, 0.7, 0.9 and 0.99. Under the null of mean error at least a, each factor is nonnegative with expectation at most one. Independence across streams gives the same bound for each product and the mixture. Markov's inequality bounds the probability of E reaching 80 under this null by 1/80.

Each [predefined sequence](adaptive/results/quota_tests.csv) stops at the first failed test. Rejecting any true null in a sequence entails rejecting its first true null. A union bound over two components and two targets limits family-wise error to 5% without a monotonicity assumption. For example, 18 deep calls passed at the 5% target and 20 failed, although their observed calibration error was 4.903%.

### Routing without using the scored sites

Let D be mean pairwise disagreement over 64 independent auxiliary columns. Route to deep at D ≥ 0.4. A column is bounded by 48/63, attained by four equally frequent symbols. Grouping pairs by distance to their common ancestor gives the expectation and a one-sided Hoeffding bound on misrouting probability.

$$
\mu_p=\frac{1}{63}\sum_{h=1}^{6}\,2^{h-1}\frac{3}{4}\left(1-(1-4p/3)^{2h}\right),\qquad
d_p=\exp\left[-128\left(\frac{\mu_p-0.4}{48/63}\right)^2\right].
$$

For the easy and deep components the means are 0.09554 and 0.70939. The [routing bounds](adaptive/results/gate.csv) are at most 1.33 × 10⁻⁹ and 6.82 × 10⁻¹⁰ respectively. Independence of auxiliary and scored columns within each component lets the correct-route calibration apply after routing.

<!-- page -->

## 8. The cost of answering more sites

Index the easy and deep components by 0 and 1. For component i, let $\pi_i$ be its population share, $q_i$ its quota and $d_i$ its misrouting bound. Per stream, G bounds the expected number of correctly routed calls from below and F bounds misrouted calls from above. Allow every misrouted call to be wrong. On the simultaneous calibration event, when G is positive, the selective population risk satisfies

$$
G=\sum_i\,\pi_i(1-d_i)q_i,\qquad F=\sum_i\,\pi_i d_i q_{1-i},\qquad
R\leq a+(1-a)\,\frac{F}{G+F}.
$$

The bound increases with misrouted calls and decreases with correctly routed calls. The ratio is linear-fractional in the easy share, so checking both endpoints suffices for positive quotas. The [5% endpoints](adaptive/results/mixture_bounds.csv) pass with 1,000 easy calls and 18 deep calls. At 1%, the 990/0 policy passes for an equal mixture. A purely deep population has G = 0 there and has no 1% certificate.

### Matched calls and a smaller easy quota

The held-out panel contains 2,048 independent streams per component. All routed correctly. We replayed the original decisions, then compared a cap of 980 easy calls with a policy that transferred the unused calls to the deep component. Each row uses the same predictions.

| Selection | Calls | Coverage | Overall error | Deep error |
| --- | ---: | ---: | ---: | ---: |
| Equal quotas, 509/509 | 2,084,864 | 50.9% | 12.082% | 24.160% |
| Global confidence | 2,084,864 | 50.9% | 0.271% | 6.388% |
| Original, 1,000/18 | 2,084,864 | 50.9% | 1.076% | 4.948% |
| Cap, 980/18 | 2,043,904 | 49.9% | 0.205% | 4.948% |
| Refill, 980/38 | 2,084,864 | 50.9% | 0.334% | 5.917% |

**Why the cap helps.** On easy streams, 20,241 of 20,608 errors occurred where the two children of the root disagreed. The cap skipped 36,130 of the 40,579 disagreement sites and removed 18,250 errors overall. Child symbols were used only for this retrospective breakdown.

The 980 and 18 steps both passed the original ordered tests. Their routing bound also passes at both endpoints. The observed size of the gain is exploratory because we reused the holdout. The 38-call refill lies outside the calibrated grid and exceeded the deep target. The 1% policy answered 49.5% of all sites with 0.523% observed error and no deep calls.

[Original test panel](adaptive/results/mixture_scores.csv) · [Quota replay](audit/results/quota_comparison.csv) · [Per-stream counts](audit/results/quota_streams.csv.gz)

<!-- page -->

## 9. Limits and reproducibility

### Distribution shift

The [intermediate-rate test](adaptive/results/shift.csv) applies the two-component rule unchanged to 256 streams at each new rate. Coverage and error below refer to the 5% target. The deep route answers only 18 sites per stream. As its share rises, the selected set changes dramatically.

| Actual p | Routed easy / 256 | Coverage | Observed error |
| --- | ---: | ---: | ---: |
| 0.03 | 256 | 100.000% | 3.152% |
| 0.05 | 232 | 90.794% | 5.397% |
| 0.06 | 44 | 18.678% | 6.257% |
| 0.10 | 0 | 1.800% | 0.456% |

Mean disagreement is increasing in p on the stated interval. Inverting an upper confidence bound on disagreement can bound p under the same tree model. With 64 columns, the 95% one-sided radius is about 0.117. Adding that to the mean at 0.21 exceeds the 0.75 saturation limit. A rate ladder would need a rule for this case plus control of the selected estimator's risk **between** grid points. Monotonicity of the mean disagreement alone supplies neither.

### Which state experiences faults?

In the [storage panel](adaptive/results/support_scores.csv), the low and high bit-flip probabilities were 0.0001 and 0.001 per arrival. Errors changed from 95 to 111 to 108 at the lower rate, and from 521 to 552 to 593 at the higher rate, moving from replay to contraction to the majority rule. These paired totals locate performance changes without identifying a causal mechanism.

Each representative uses two bits per symbol. After t independent cycles at bit rate q, a retained bit differs with probability $u=(1-(1-2q)^t)/2$. The two one-bit changes each have probability u(1 − u) and the double change has probability u². This channel treats the three alternatives differently. Faults perturb future merge choices through representatives and cached Hamming distances. The immediate likelihood vectors and heights stay intact. A direct JC69 correction to a likelihood tip would therefore model a different process.

### Protected checkpoints

The [separate memory experiment](calibration/) encodes provisional calls and confidence flags with a regular (3,6) low-density parity-check code. After 256 additional refresh cycles at q = 0.001, 1,730 of 123,315 flagged symbols were wrong (1.403%), compared with 36.168% in raw storage. Faults can also change which symbols are flagged. Reliable arithmetic and trusted writes remain assumptions.

**Research boundary.** The certification covers the specified synthetic mixture and the calibrated estimator. It concerns mean error among calls on future matched streams. It does not ensure a maximum error on every stream, continuous-rate robustness or long-term storage reliability.

<!-- page -->

## Evidence and method references

### How to trace a number

The [archived milestone](https://github.com/DebasisX/bio-com-research/commit/a58f0e2ebacb96a38e6eb849cd1911a155f11c67) supplies the reference solvers, paired studies and calibration data. The hybrid controls and quota replay build on those files.

| Result | Implementation | Verification or data |
| --- | --- | --- |
| Unique and optimal roots | [C++17 solvers](exact/reconstruction_tests.cpp) | [Examples and test domains](exact/) |
| Forced and pointwise limits | [Exact recursion](adaptive/limits.py) | [Finite bounds](adaptive/results/limits.csv) |
| Soft pair distances | [Numerical kernel](jc69_benchmark/kernel.py) | [Paired scores](jc69_benchmark/results/point_scores.csv) |
| Site ranking | [Selection study](ancestry_followup/) | [Rank replication](ancestry_followup/results/rank_replication.csv) |
| Calibration and routing | [Quota tests](adaptive/mixture.py) | [Routing bounds](adaptive/results/mixture_bounds.csv) |
| Root geometry | [Hybrid generator](audit/hybrids.py) | [Stream records](audit/results/hybrid_streams.csv.gz) |
| First-generation ties | [Holdout replay](audit/quota_audit.py) | [Error breakdown](audit/results/quota_comparison.csv) |

### Reproduce the results

Use a clean checkout with Python 3.12 and a C++17 compiler. Install the pinned [requirements](requirements.txt) and run `./check.sh` from the repository root. The script builds in temporary storage, checks saved tables, exercises the likelihood kernel and regenerates selected streams. The [audit instructions](audit/) give the full simulation command `sh audit/run.sh 4`. The 4,096 new generator streams, 512 archived controls and 4,096 quota replays are separate from the exact checks.

### Method background

The results above come from the repository's simulations, proofs and tests. The following works describe the underlying statistical methods.

**Tree reconstruction.** E. Mossel and Y. Peres. [Information flow on trees](https://arxiv.org/abs/math/0107033). arXiv math/0107033.

**Tree likelihoods.** J. Felsenstein (1981). [Evolutionary trees from DNA sequences](https://doi.org/10.1007/BF01734359). Journal of Molecular Evolution 17, 368–376.

**Tree fitting.** N. Saitou and M. Nei (1987). [The neighbor-joining method](https://doi.org/10.1093/oxfordjournals.molbev.a040454). Molecular Biology and Evolution 4, 406–425.

**Site weighting.** D. B. Rubin (1981). [The Bayesian Bootstrap](https://people.eecs.berkeley.edu/~jordan/sail/readings/rubin.pdf). Annals of Statistics 9, 130–134.

**Bounded averages.** W. Hoeffding (1963). [Probability inequalities for sums of bounded random variables](https://doi.org/10.1080/01621459.1963.10500830). Journal of the American Statistical Association 58, 13–30.

**Risk control.** A. N. Angelopoulos and colleagues. [Learn then Test](https://arxiv.org/abs/2110.01052). arXiv 2110.01052.

**Betting tests.** I. Waudby-Smith and A. Ramdas. [Estimating means of bounded random variables by betting](https://arxiv.org/abs/2010.09686). arXiv 2010.09686.
