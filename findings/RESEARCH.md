# Ancestral reconstruction under a memory limit

**Debasis Sikdar**  
Research findings, 29 December 2026

How much of an original string can we recover when related copies arrive one at a time and we can keep only eight groups? In our simulations, summarizing every observation preserved more useful information than retaining a random sample of eight. The strongest reason to use the method is that it keeps a tree-based estimate available as the stream grows.[^overview]

## The principal finding

Across 8,192 fresh streams, each method made 4,169,728 predictions. The 32-draw estimator made 46,958 errors. Sampling eight observations and fitting a tree made 75,585. That is **28,627 fewer mistakes, a 37.87% relative reduction**. Eight likelihood summaries take more memory than eight raw observations. This comparison measures what the summaries buy at a fixed group count.

The same estimator made 770 more mistakes than streaming vote and 1,861 more than full UPGMA. Voting also used less memory and time in the 64-observation test. A user who only needs a symbol prediction has a strong reason to start with voting.

## Which method fits the job?

| Requirement | Choice supported by these tests | Reason |
|---|---|---|
| Keep a tree-based estimate with eight groups | Eight-group sketch | Uses evidence from the whole stream. |
| Minimize selected error with all inputs available | Full UPGMA | Lowest pooled error on equal-depth trees. |
| Minimize runtime and memory | Streaming vote | Lowest measured latency and RAM at 64 inputs. |
| Reduce the cost of the sketch | One fitted tree | Much faster, with a small pooled error penalty. |

## Scope of the evidence

All strings were simulated. The 98.8738% headline accuracy covers **50.9% of sites**. When required to answer every site, the estimator achieved 78.3425%. The evidence supports specific engineering tradeoffs. It does not establish real-world biological accuracy or priority over all published methods.

[^overview]: DebasisX, [Paired study, observed rates](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/rates.csv) and [64-input runtime measurements](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/benchmark/performance.csv), December 2026.

# 1. Why related copies are difficult to interpret

An error near the start of a copying process can appear in many descendants. Suppose a symbol changes from A to G in one branch, then that branch supplies 95 of 100 observed copies. A large majority for G may reflect just one early change. Counting votes treats those copies alike. A tree can represent their common history.

In a deliberately skewed simulation, one founder contributed 95% of observations. On the 1,317 positions where that founder differed from the original, voting missed every position. The compressed estimator missed 28.63%. This subset was identified using hidden simulation labels. Its error reduction cannot be extrapolated to ordinary positions.[^skew]

## What the algorithm retains

1. **Read one copy.** Measure its disagreement with each retained representative. A close match can merge immediately. Otherwise, when a ninth group arrives, merge the closest pair.
2. **Keep a summary.** Each group stores a representative, count, estimated height, symbol counts and four likelihood values per position. The likelihoods preserve evidence for alternatives that a single chosen symbol would discard.
3. **Estimate relatedness.** Fit distances between uncertain groups under the four-state JC69 model. Neighbor joining proposes a tree. A clock fit places the root using distances and estimated group heights.
4. **Average and rank.** Reweight positions 32 times, fit trees and average the resulting root probabilities. Choose the most probable symbol at each position, rank by confidence and apply the quota.

Different draws can yield the same tree. All draws use the same compressed groups. They explore uncertainty after compression and cannot recover every discarded relationship.

## Three separate questions

**Accuracy** asks how often the chosen symbol is right. **Calibration** asks whether confidence matches actual correctness. **Coverage** asks how often the method answers. A method can improve one while losing ground on another. For example, on the earlier deep panel, likelihood fitting reduced calibration error from 6.654 to 0.744 percentage points while forced error rose from 38.674% to 38.876%.[^fit]

[^skew]: DebasisX, [technical report](https://github.com/DebasisX/bio-com-research/blob/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/REPORT.md), opening diagnostic and sections 1 and 4.
[^fit]: DebasisX, [paired likelihood results](https://github.com/DebasisX/bio-com-research/blob/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/jc69_benchmark/results/point_scores.csv). See also Felsenstein, [tree likelihoods](https://doi.org/10.1007/BF01734359), and Saitou and Nei, [neighbor joining](https://doi.org/10.1093/oxfordjournals.molbev.a040454).

# 2. What even perfect information about the tree cannot fix

## Exact recovery under hard error limits

The first solver counts votes independently at each position. With N observations and at most k wrong copies per position, any possible original must have at least N − k votes. Recovery is unique only if exactly one symbol qualifies at every position.

The second solver shares a change budget across all positions on each tree edge. It minimizes total changes subject to those budgets. Different histories can lead to the same root. Only a tie between distinct optimal roots creates ambiguity. The search can take exponential time. The repository reports 276,212 independent-column checks, 205,056 budgeted-tree checks and 198,384 small-tree likelihood checks.[^exact]

## A ceiling on confidence

Now assume independent sites, a uniform prior over four symbols and a complete binary tree. Each edge changes a symbol with probability 0.21, equally among the three alternatives. Only the last generation is observed. The proof bounds every likelihood ratio and shows that unanimous leaves attain the greatest possible confidence in a root symbol.

Let r be the likelihood of those leaves under one alternative root divided by their likelihood under the favored root. Start at r = 0. At each generation replace r by ((7 + 93r)/(79 + 21r))². The smallest conditional error is 3r/(1 + 3r).

| Observed depth | Maximum confidence | Minimum conditional error |
|---:|---:|---:|
| 1 | 97.698810% | 2.301190% |
| 3 | 97.111102% | 2.888898% |
| 6 | 97.079420% | 2.920580% |
| Infinite-depth limit | 97.079031% | 2.920969% |

Even the best possible evidence at depth six cannot support 1% population error at any positive coverage under these assumptions. A finite test may do better by chance. This is a bound on the most favorable pattern. Average accuracy across sites can be much lower.

The limiting quadratic has precedent. Equation 3.7 of Külske, Rozikov and Khakimov gives 21x² − 72x + 7 = 0 with q = 4, m = 3 and θ = 79/7 after multiplication by 7. The project applies this limit to abstention. Priority for the finite-depth formulation remains unresolved.[^potts]

[^exact]: DebasisX, [exact solvers](https://github.com/DebasisX/bio-com-research/tree/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/exact) and [finite-tree checks](https://github.com/DebasisX/bio-com-research/blob/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/adaptive/limits.py). Together these cover 679,652 checks, separate from random streams.
[^potts]: Külske, Rozikov and Khakimov, [Potts model on a Cayley tree](https://arxiv.org/pdf/1310.6220), equations 3.4 and 3.7. See [the project proof](https://github.com/DebasisX/bio-com-research/blob/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/REPORT.md), sections 2–3.

# 3. How we tested the claim

## Three studies answered different questions

| Study | Design | What it establishes |
|---|---|---|
| Original replay | 4,096 prior streams and 512 fresh streams at 64 observations | Reproduces 18 archived call and error totals. Measures timing and RAM. |
| Scaling pilot | Eight streams at each of seven sizes, 64 to 4,096 observations | Locates memory pressure. Too few streams to rank small accuracy differences. |
| Paired comparison | 8,192 new primary streams and 768 larger stress tests | Tests five accuracy contrasts and reports large-size behavior separately. |

The pilot suggested the ensemble led all five competitors, with 171 errors versus 192 for UPGMA on the four common sizes. The pilot had only 32 independent streams there. The fresh primary comparison multiplied that count by 256 and reversed the ranking against three competitors. We use the larger study for the main conclusion.[^design]

## Matched inputs and coverage

Each primary size had 2,048 streams. We tested 64, 128, 256 and 512 observations, with half the streams at a per-edge change probability of 0.01 and half at 0.21. Each new observation contributed a shuffled 1,000-symbol string. A separate 64-position pilot measured mean pairwise disagreement. A score of at least 0.4 routed a stream to the difficult quota. All 8,960 routes agreed with the simulated difficulty.

Each method answered 1,000 easy positions or its own 18 highest-ranked difficult positions per stream. Equal counts make performance comparable while allowing the methods to choose different positions. The five alternatives used one uniformly weighted tree on the sketch, plurality voting, a random reservoir of eight observations followed by neighbor joining (NJ), full NJ, or full average linkage (UPGMA).

## Protecting the comparison

We set the sample sizes, primary measure and test family before scoring. The plan was recorded locally without external registration. Predictors read only the simulated observations. A separate scorer compared the saved calls to the original strings. The study recorded 52,224 method–stream results across both panels.[^plan]

[^design]: DebasisX, [original replay](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/benchmark/reproduction.csv) and [scaling pilot](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/scaling/accuracy.csv). Memory repeats used the same inputs.
[^plan]: DebasisX, [analysis plan](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/plan.md), [routing checks](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/routing.csv) and [per-stream records](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/counts.csv.gz).

# 4. Two accuracy advantages survived the larger test

The ensemble’s selected error was 1.1262%. The closest competitor was its own single-tree variant. The largest advantage came from replacing a reservoir of eight raw observations with the full group-based method. Of the tested methods, UPGMA had the lowest observed error both with and without selection.[^primary]

| Method | Mistakes on selected sites | Selected error | All-site error |
|---|---:|---:|---:|
| Full UPGMA | 45,097 | 1.0815% | 20.4738% |
| Full NJ | 45,723 | 1.0965% | 21.2664% |
| Streaming vote | 46,188 | 1.1077% | 21.0259% |
| **Eight groups, 32 draws** | **46,958** | **1.1262%** | **21.6575%** |
| Eight groups, one tree | 47,161 | 1.1310% | 21.6926% |
| Eight sampled inputs, NJ | 75,585 | 1.8127% | 32.4809% |

## How large are the differences?

Gain is competitor error minus ensemble error in percentage points. Positive values favor our method. Each 0.01 percentage point equals one fewer mistake per 10,000 calls.

| Comparison | Gain | 99% interval | Adjusted p |
|---|---:|---:|---:|
| Eight sampled inputs | +0.68654 | +0.67048 to +0.70261 | <0.0001 |
| One tree | +0.00487 | +0.00015 to +0.00959 | 0.00793 |
| Streaming vote | −0.01847 | −0.03154 to −0.00540 | 0.00056 |
| Full NJ | −0.02962 | −0.04007 to −0.01917 | <0.0001 |
| Full UPGMA | −0.04463 | −0.05423 to −0.03503 | <0.0001 |

Sites share fitted trees. To respect that dependence, we grouped whole streams into 1,024 independent blocks, each with one stream per size and difficulty combination. Two-sided paired t tests used within-block error-count differences. We adjusted five p-values with Holm’s method at 5% family-wise significance. All five comparisons passed, two in favor of the ensemble and three against it.

The individual 99% intervals give nominal simultaneous coverage of at least 95% by Bonferroni adjustment. A paired bootstrap with 10,000 resamples put each interval on the same side of zero. These comparisons concern the pooled selection policy only.[^stats]

[^primary]: DebasisX, [observed rates](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/rates.csv), primary panel. Each method made 4,169,728 selected calls and 8,192,000 forced calls.
[^stats]: DebasisX, [paired effects, intervals and adjusted tests](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/primary.csv). Per-size comparisons are exploratory.

# 5. Where the extra information helped

## Summaries versus eight individual observations

Of 28,627 mistakes avoided against eight sampled inputs, **22,891 came from the difficult calls**. That is nearly 80% of the gain from just 1.77% of the selected positions. On these calls the error rate fell from 38.34% to 7.29%. A random sample can miss entire branches. Group likelihoods can retain evidence from observations no longer held individually.[^decomp]

The comparison changes the stored representation, distance fitting, rooting and averaging together. It measures the benefit of that whole combination. It cannot assign all of the gain to compression, and a group uses more bytes than a raw observation.

| Method | Easy errors out of 4,096,000 | Difficult errors out of 73,728 |
|---|---:|---:|
| Eight sampled inputs, NJ | 47,316 | 28,269 |
| Eight groups, one tree | 41,525 | 5,636 |
| Eight groups, 32 draws | 41,580 | 5,378 |
| Streaming vote | 41,198 | 4,990 |
| Full NJ | 41,396 | 4,327 |
| Full UPGMA | 41,270 | 3,827 |

## Is averaging worth the cost?

Compared with the same sketch using one tree, 32 draws prevented 258 difficult errors and added 55 easy errors. The net benefit was **203 mistakes avoided in 4.17 million predictions**, roughly one per 20,540 calls. The original 64-input timing test found that 32 draws took 3.32 times as long. Use the extra draws when that small expected gain warrants the cost.

## Where simpler methods win

All observations lie at the same depth in these simulations. UPGMA’s equal-rate assumption suits this design. Streaming vote uses every observation without estimating branches. Both methods beat the ensemble overall. At 64 observations, the ensemble made 195 fewer errors than voting. At 512, it made 547 more. Those size-specific counts illustrate why the pooled result matters. The tests do not establish a single cause for the reversal.

[^decomp]: DebasisX, [primary counts by difficulty](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/rates.csv) and [timings](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/benchmark/performance.csv). The difficult group provides 73,728 of 4,169,728 selected calls.

# 6. Why the overall error hides difficult cases

Consider two streams, one easy and one difficult. The original policy accepts 1,000 calls from the first and 18 from the second. Even if three difficult calls fail, only three of 1,018 aggregate calls are affected. The difficult error would be 16.67%. That is why the subgroup needs its own denominator.

## Observed error for the 32-draw method

| Inputs | Streams | Selected error | Difficult errors / calls | Difficult error |
|---:|---:|---:|---:|---:|
| 64 | 2,048 | 1.071% | 869 / 18,432 | 4.715% |
| 128 | 2,048 | 1.120% | 1,174 / 18,432 | 6.369% |
| 256 | 2,048 | 1.150% | 1,571 / 18,432 | 8.523% |
| 512 | 2,048 | 1.164% | 1,764 / 18,432 | 9.570% |
| 1,024 | 256 | 1.170% | 274 / 2,304 | 11.892% |
| 2,048 | 256 | 1.200% | 296 / 2,304 | 12.847% |
| 4,096 | 256 | 1.262% | 349 / 2,304 | 15.148% |

The first four sizes form the main comparison. The last three are a separate stress test. The earlier pilot recorded 12 errors in 72 difficult calls at 4,096 observations. The new estimate uses 32 times as many difficult calls and confirms that the original 5% target does not carry over mechanically.[^stress]

## More observations also mean a deeper tree

Doubling the input count adds a generation. The path from each observation to the original grows longer, and the same eight groups must summarize more branches. Either change could affect accuracy. To isolate memory pressure, vary the group budget at a fixed depth and separately sample different numbers of observations from a common tree.

Across the 768 larger streams, voting made 4,393 errors, the ensemble 4,732, one tree 4,815 and eight sampled observations 9,216. Each method answered 390,912 sites. Voting also had lower difficult error than the ensemble, 10.11% versus 13.30%. These are descriptive comparisons. We excluded full trees because they had failed to complete reliably under the cap.

[^stress]: DebasisX, [new per-size counts](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/rates.csv) and [eight-stream pilot](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/scaling/scaling.csv). Coverage was 50.9% overall and 1.8% on difficult streams.

# 7. When the memory advantage appears

At 64 inputs, the full methods used slightly less peak resident memory than the ensemble. At 128, both full methods used more. At 512, the ensemble used **32.06% less peak RAM than UPGMA and 42.24% less than full NJ**. The percentages use unrounded medians from the same scaling experiment.[^memory]

| Inputs | Eight groups, 32 draws | Full UPGMA | Full NJ |
|---:|---:|---:|---:|
| 64 | 32.00 MiB | 30.81 MiB | 31.06 MiB |
| 128 | 32.00 MiB | 32.97 MiB | 33.67 MiB |
| 256 | 31.98 MiB | 37.51 MiB | 39.97 MiB |
| 512 | 32.03 MiB | 47.14 MiB | 55.45 MiB |
| 1,024 | 32.01 MiB | 1 of 3 completed | Hit cap |
| 2,048 | 31.81 MiB | Hit cap | Hit cap |
| 4,096 | 32.02 MiB | Hit cap | Hit cap |

Values use three process peaks at 64–512 and for the sketch at 1,024 and 4,096. Other cells use one launch unless indicated. The one completed UPGMA run at 1,024 peaked at 69.45 MiB. The 160 MiB limit applies to virtual address space, including mapped libraries. Peak resident memory measures physical pages held at one time. A process can exhaust address space while using less resident memory.

## Why a small group count can cost more at first

At 1,000 sites, eight groups store 392,000 bytes of representative symbols, likelihoods and counts, plus their distance table and object overhead. The 64 raw inputs need only 64,000 bytes. At 4,096 inputs, a single full square matrix of double-precision distances requires 128 MiB. This explains why the full implementations become expensive.

For K groups and M sites, the stored estimator state grows as O(KM + K²). The tested full methods retain O(NM + N²) data for N observations. Temporary tree-draw buffers add memory. The program also batches 64 pilot columns across all inputs. The roughly flat measured peak over this range does not prove a constant bound for the whole process.

[^memory]: DebasisX, [repeat peaks](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/scaling/repeat_summary.csv) and [first-pass results](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/scaling/scaling.csv). Raw worker logs and failures are in the memory archive.

# 8. Runtime and the price of confidence

At 64 observations, averaging trees cost an extra 20.56 milliseconds per stream over the single-tree version. Streaming vote finished fastest. These timings come from the separate 64-input benchmark. They should not be treated as pooled timings across the statistical study.[^perf]

| Method | Median ms | P95 ms | Peak MiB | Replay error |
|---|---:|---:|---:|---:|
| Eight groups, 32 draws | 29.42 | 40.37 | 31.93 | 1.076% |
| Eight groups, one tree | 8.87 | 13.17 | 31.34 | 1.074% |
| Eight groups, midpoint | 6.89 | 13.14 | 29.00 | 1.167% |
| Eight sampled inputs, NJ | 1.16 | 1.49 | 28.77 | 1.465% |
| Streaming vote | 1.11 | 1.66 | 28.39 | 1.084% |
| Full NJ | 13.44 | 23.54 | 30.76 | 1.079% |
| Full UPGMA | 10.76 | 18.84 | 30.48 | 1.067% |

Each method ran on one thread on an AMD EPYC 9V74. The timing pass used 16 warm-ups followed by 128 streams. P95 is the 95th percentile. Times include input reads, the pilot, estimation and ranking. They exclude startup, simulation and scoring against hidden truth. RAM includes Python, NumPy and temporary workspace.

## Why the two studies give different answers

The original replay used 4,096 streams at 64 observations. On a further 512 streams of that size, the ensemble made just one more error than the single-tree version in 260,608 calls. That narrow result gave little reason to pay for 32 draws. The larger paired study pooled four sizes and detected a small advantage. Even in that study the single-tree variant made 16 fewer errors at size 64. The best choice depends on the expected size mix.

## A memory failure we corrected

An early full NJ run retained temporary arrays through a recursive Python reference. We released the reference after each completed fit. We compared 918 completed outputs byte for byte before using the fix. The final scaling figures use the corrected implementation. An allocation failure counts as an incomplete run and never as an incorrect prediction.

[^perf]: DebasisX, [latency and resident memory](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/benchmark/performance.csv), [64-input replay](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/benchmark/metrics.csv) and [benchmark package](https://github.com/DebasisX/bio-com-research/blob/main/findings/archives/Ancestry-Benchmark.zip).

# 9. What the original risk guarantee covers

The original calibration addressed a specific concern. If an estimator makes many easy predictions, its average error can look small even when it fails often on the difficult ones. The reference experiment therefore calibrated separate quotas on 8,192 independent streams per difficulty at depth six. A mixture of betting tests bounded the mean error of each fixed quota across streams. A fixed test order and a correction across targets and groups controlled the chance of certifying an unsafe choice.[^cal]

A separate sample of 64 sites determined the difficulty. A Hoeffding bound limited routing error under the two specified generators. The claim concerns the calibrated estimator and its expected error among answered sites under those assumptions. It does not promise that every individual stream stays below 5%.

## What happens when the selection policy changes?

| Policy on the original holdout | Coverage | Overall error | Difficult error |
|---|---:|---:|---:|
| Answer 509 on every stream | 50.9% | 12.082% | 24.160% |
| Rank globally across streams | 50.9% | 0.271% | 6.388% |
| Answer 1,000 easy and 18 difficult | 50.9% | 1.076% | 4.948% |
| Limit easy calls to 980, keep 18 difficult | 49.9% | 0.205% | 4.948% |
| Reallocate to 980 easy and 38 difficult | 50.9% | 0.334% | 5.917% |

The calibrated quotas cut observed error by 91.09% relative to equal quotas. Global ranking produced lower overall error but exceeded the difficult target. It also required access to predictions across the panel. The 980-call replay reused the holdout, so the observed 99.795% accuracy is exploratory. Reallocating the 20 saved calls increased difficult error.[^replay]

## Two other failure modes

At intermediate change rates of 0.05 and 0.06, overall errors reached 5.397% and 6.257%. On hybrid trees, a rule triggered by a high-degree node anywhere selected a node in 256 of 256 binary-root streams with ternary descendants, versus 2 of 256 when the branching was reversed. The rule tracked descendants more closely than root geometry.[^shift]

[^cal]: DebasisX, [adaptive calibration](https://github.com/DebasisX/bio-com-research/tree/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/adaptive). Method background includes [Learn then Test](https://arxiv.org/abs/2110.01052) and [bounded-mean betting](https://arxiv.org/abs/2010.09686).
[^replay]: DebasisX, [holdout policy comparison](https://github.com/DebasisX/bio-com-research/blob/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/audit/results/quota_comparison.csv).
[^shift]: DebasisX, [intermediate rates](https://github.com/DebasisX/bio-com-research/blob/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/adaptive/results/shift.csv) and [hybrid root choices](https://github.com/DebasisX/bio-com-research/blob/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/audit/results/root_choices.csv).

# 10. How this compares with published work

## What established software already does

IQ-TREE estimates ancestral states on a supplied or inferred tree and reports site probabilities. FastML reconstructs ancestral sequences from alignments and accounts for gaps and uncertainty. These capabilities matter when the input includes insertions, deletions or uncertain sites. Our experiments use aligned, equal-length four-symbol strings and estimate the root from streaming summaries.[^tools]

We tested local implementations of full NJ and UPGMA with likelihood pruning. Neither implementation represents an entire production package. We have no direct performance measurement against IQ-TREE, FastML or PAML. No global rank follows from beating one sampling baseline.

## Why published percentages differ

| Reference | Published result | What differs |
|---|---|---|
| Blanchette et al., 2004 | About 99% | Simulated nonrepetitive mammalian regions, with alignment and gap errors. |
| Paten et al., 2008 | 97.5% | A particular simulated ancestral node on a different phylogeny. |
| Greedy Selection of Species, 2010 | 99.43% | Mean across 100 simulations using 24 species and a 20,000-base ancestor. |
| This paired study | 98.8738% selected, 78.3425% forced | Only 50.9% answered in the first figure. Deep and easy synthetic streams were equally frequent. |

The numerical comparison is contextual. A fair ranking needs the same tree information, evolutionary process, alignment treatment, input budget and coverage.[^prior]

## What recent work adds

Extant-sequence cross-validation tests reconstructions by hiding observed sequences. It supplies an empirical check where historical roots are unknown. Recent studies also examine variation among sites and lineages, and sampling-aware inference addresses biased sampling of character states. These directions motivate distinct tests of our assumptions. They answer different questions from the eight-group benchmark.[^modern]

[^tools]: [IQ-TREE command reference](https://iqtree.github.io/doc/Command-Reference), ancestral reconstruction section. Ashkenazy et al., [FastML](https://academic.oup.com/nar/article/40/W1/W580/1079062), Nucleic Acids Research, 2012.
[^prior]: [Blanchette et al.](https://genome.cshlp.org/content/14/12/2412.full.pdf), pp. 2414–15. [Paten et al.](https://genome.cshlp.org/content/18/11/1829.full.pdf), accuracy comparison. [Greedy Selection of Species](https://doi.org/10.1371/journal.pone.0008985), CFTR simulation.
[^modern]: [Extant sequence cross-validation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10978691/), 2024. [Evolutionary heterogeneity](https://pmc.ncbi.nlm.nih.gov/articles/PMC12046983/), 2025. [SAASI](https://www.nature.com/articles/s41467-026-72851-5), 2026.

# 11. Where the findings apply

## A decision for someone processing a stream

If a system must keep a tree-based summary as observations arrive, the eight-group method is worth testing. At 512 inputs it used 32.03 MiB compared with 47.14 MiB for UPGMA. On the larger accuracy panel at that size, the ensemble made 735 more selected errors than UPGMA in 1,042,432 calls. This gives a concrete cost for the measured memory saving. The two measurements used separate runs.

If the only outputs needed are symbols and their ranks, keep a voting baseline. It ran faster, used less memory and made fewer errors in the pooled study. If a 5% difficult-case target is mandatory, the original quota must be revalidated for the intended population before relying on it.

## Two related research questions

**Can saved estimates survive storage faults?** The earlier LDPC experiment protected provisional predictions and flags with an error-correcting code. After 256 additional refresh cycles at bit-flip probability 0.001, 1,730 of 123,315 flagged symbols were wrong, or 1.403%, compared with 36.168% in raw storage. Faults can also change which symbols are flagged. This experiment concerns preserving an estimate after reconstruction.[^storage]

**How does chromatin prediction relate?** Nair and colleagues used regulatory sequence and gene expression to predict accessibility in held-out cell types. Across 123 contexts their best model scored 0.76 area under the precision–recall curve, compared with about 0.69 previously. The ResNet without mean accessibility scored 0.700. This shows why a strong simple baseline and feature comparisons matter. AUPRC cannot be compared numerically with our selected accuracy.[^chrom]

## What would change the recommendation?

Compare methods under matched retained bytes as well as a common process cap. Hold tree depth fixed when changing sample count. Evaluate unequal branch lengths and biased sampling on independent simulations. Compare established software with identical inputs and uncertainty rules. For every claim, report the share answered, difficult-case error, memory and time together.

[^storage]: DebasisX, [checkpoint study](https://github.com/DebasisX/bio-com-research/tree/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/calibration) and [research boundary](https://github.com/DebasisX/bio-com-research/blob/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73/REPORT.md), section 9.
[^chrom]: Nair, Kim, Perricone and Kundaje, [integrating DNA sequence and gene expression](https://doi.org/10.1093/bioinformatics/btz352), Bioinformatics 35 (2019), sections 3.1–3.4.

# 12. How to verify the results

All three studies are in the [findings folder](https://github.com/DebasisX/bio-com-research/tree/main/findings). The paired study supplies the main statistical evidence. The other packages preserve earlier assumptions, timing runs, failures and comparisons. Each archive contains the source subset used in that experiment. Inputs can be regenerated from the recorded seeds.[^files]

| Question | File to inspect | Check |
|---|---|---|
| Which differences survived correction? | [Primary effects](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/primary.csv) | Compare the direction, interval and adjusted p-value. |
| What if every site must be answered? | [Rates](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/rates.csv) | Select the primary panel, both difficulties and full coverage. |
| How do the large runs differ? | [Stress tests](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/paired/rates.csv) | Compare the large panel and the four streaming methods. |
| When does memory cross over? | [Repeated measurements](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/scaling/repeat_summary.csv) | Compare each process peak and the median at each size. |
| Was the original result reproduced? | [Replay checks](https://github.com/DebasisX/bio-com-research/blob/main/findings/data/benchmark/reproduction.csv) | Match both call and error totals in all 18 rows. |

## Reproduce the evidence

Download the paired study archive, extract it and open its README. The quick audit reads the compressed stream records and recalculates the primary statistics. The full rerun builds the native likelihood routine, generates new copies of the fixed trials, runs the estimators and verifies the raw calls. Use a fresh extraction to preserve the archived outputs.

The test environment used Linux, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and g++ 14.2.0. The complete study requires roughly 5 GiB of scratch space. The memory cap applies to each predictor separately. Other runtime builds may need a different baseline allocation.

## What is ready to claim

On the specified simulated streams the ensemble reduced selected errors by 37.87% relative to sampling eight observations and by 0.43% relative to one fitted tree. The tested full methods and voting achieved lower pooled error. The practical case for the method is retaining tree-based evidence under a group budget as the number of observations grows.

[^files]: DebasisX, [source revision 22cfcf0](https://github.com/DebasisX/bio-com-research/tree/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73), [benchmark](https://github.com/DebasisX/bio-com-research/blob/main/findings/archives/Ancestry-Benchmark.zip), [scaling](https://github.com/DebasisX/bio-com-research/blob/main/findings/archives/Memory-Scaling.zip) and [paired study](https://github.com/DebasisX/bio-com-research/blob/main/findings/archives/Paired-Study.zip). All data are synthetic.

