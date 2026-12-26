# Tests of root geometry and selective coverage

[Technical report](../REPORT.md) · [Frozen adaptive study](../adaptive/) · [Regeneration script](run.sh)

The degree test anywhere in a contracted tree is a poor indicator of root arity. With a binary root and ternary descendants it activated in 256 of 256 streams. With the arities reversed it activated in 2 of 256. The continuous clock root's proximity to a vertex reduces these false activations. The price is low sensitivity to actual ternary roots at the default radius.

![Fraction choosing the internal-node rule, with controls for leaf count](results/root_choices.png)

## Experimental design

Each digit gives the number of children of every internal vertex at the corresponding depth. For example, 2333 has two root children and three children at each of the next three levels, producing 54 leaves. Every edge acts independently on 1,000 independent uniform four-state sites. At a substitution, the other three states have equal probability. Arrival order is random.

| Panel | Patterns | Streams per pattern and rate | Total |
| --- | --- | ---: | ---: |
| Primary, p = 0.01 | 2222, 2333, 3222, 3333 | 256 | 1,024 |
| Same 36 leaves, p = 0.01 | 2332, 3223, 2323, 3232 | 256 | 1,024 |
| Rate sweep, p = 0.03, 0.06, 0.10, 0.15 | Four primary patterns | 128 | 2,048 |
| Archived controls | skew95, deep | 256 | 512 |

For each new stream the NumPy seed is `[471103, int(pattern), round(100*p), index]`. The tree fitting tie breakers use this key extended by 988. The two controls reproduce seed 780211 from the [support panel](../adaptive/support.py). Each policy sees the same compressed groups, site weights, shared tie priorities and 32 fitted trees for each stream. The compressor uses the panel's nominal rate and keeps at most eight groups. The selector sees only the fitted geometry and group offsets. The true root and true-tree posterior enter scoring only. Different generator rows use independent streams.

### Root candidates

After the [archived weak-edge contraction](../ancestry_followup/structure.py), choose a continuous root by minimizing the variance of all fitted distances to group tips plus the stored height offsets. The continuous optimizer includes edge endpoints. A second candidate minimizes the same criterion over internal vertices of degree at least three. An activation means the selector chose the **node policy**. The two policies can agree on a position or on every call. A high activation count alone says nothing about the error rate.

| Label | Operation |
| --- | --- |
| replay | Original continuous fit before contraction |
| edge, node | Continuous and vertex policies after contraction |
| anywhere | Choose the node policy if more than 16 of 32 trees have any vertex of degree at least four |
| local | Choose the node policy if more than 16 continuous roots are within 1/16 of fitted height of an internal vertex |
| narrow, wide | Change the relative radius to 1/32 or 1/8 |
| bic | Choose node or edge separately in each draw with the degree-three BIC rule, then average the probabilities |
| blend | Average both posteriors inside each draw with smooth weights, then average over draws |

For a point on an edge, every path to an internal vertex passes through an endpoint. Take the shorter distance to an internal endpoint and divide it by the mean fitted root-to-tip distance including group offsets. If neither endpoint is internal, the gap is infinite. For the three distance thresholds, a strict majority switches the entire stream to the best node in each draw. The nearest vertex used by the trigger need not be that best node.

For the last two policies let $V_n,V_e$ be node and continuous residual variances, floored at $10^{-24}$, with $k$ retained groups. Define $\Delta=k\log(V_n/V_e)-\log k$. The hard rule chooses a node for $\Delta\le0$. The smooth rule gives it weight $1/(1+\exp(\Delta/2))$. If no candidate exists, both use the continuous fit. Correlated tips and topology selection make these heuristic weights. The earlier degree-three BIC arm already averaged the posteriors after a per-draw discrete choice.

### How to read the tables

- [root_choices.csv](results/root_choices.csv) counts stream activations and the proportion of individual draws meeting each criterion. The `near_half` columns count streams with 14–18 qualifying draws inclusive. For BIC the majority count is diagnostic only. The mean node weight describes the soft blend.
- [hybrid_scores.csv](results/hybrid_scores.csv) records wrong symbols, observed error, signed confidence minus accuracy, true-tree conditional risk of the chosen symbols and paired error differences relative to `anywhere`. Intervals are descriptive 2.5th and 97.5th percentiles over 4,000 within-panel resamples of complete streams, seed 7401. They do not adjust for exploring multiple rules.
- [hybrid_streams.csv.gz](results/hybrid_streams.csv.gz) contains the 4,608 underlying rows. `bias` and `oracle` are in percentage points and percent respectively. The oracle uses the full synthetic tree.
- [quota_comparison.csv](results/quota_comparison.csv) and [quota_streams.csv.gz](results/quota_streams.csv.gz) replay the 4,096 [held-out records](../adaptive/results/held_streams.csv.gz) with seed 869912. The original auxiliary route and global call count are retained. The script checks both original policies against archived error counts and summed oracle costs. It labels disagreements between the two children of the root after ranking the calls. No such labels enter selection.

### Quota comparison

The original 5% ordered tests [passed](../adaptive/results/quota_tests.csv) through 1,000 easy and 18 deep calls, including the 980-call easy step. Thus the 980/18 pair is covered by the same simultaneous calibration event and passes the two endpoint routing bounds. The observed advantage of this pair was explored on an existing holdout. A new independent sample would be needed to confirm the size of that advantage. The 980/38 comparison deliberately restores total calls and is outside the tested quota grid.

## Reproduction

From the repository root, install the [pinned packages](../requirements.txt) and run `./check.sh` for a non-destructive check. To regenerate all six result files in place, run `sh audit/run.sh 4` with the desired worker count. The full job reuses the compiled likelihood kernel. It reads the frozen studies and never overwrites their result files.

[verify.py](verify.py) checks both generators against the original, tests the storage channel, verifies the fixed point with decimal and rational arithmetic, recomputes all aggregate tables, checks five policies against the 512 earlier control streams and replays a representative stream in each panel. It also verifies the mixture endpoints and selected quota records. The 4,096 new simulated streams are separate from the 679,652 exact checks.

To rebuild the printed report from [the manuscript](../REPORT.md), install `python3 -m pip install -r audit/report-requirements.txt` and run `python3 audit/render.py`. PDF rendering is optional for all numerical checks.
