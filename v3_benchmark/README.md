# Streaming ancestral reconstruction

This benchmark tests a specific interpretation of the proposed algorithm on synthetic four-symbol strings. It separates a final forced choice, an irreversible decision with abstention, and subsequent storage faults. It does not establish a biological intervention or a general optimality result.

## Findings

With 95 of 100 leaves from one founder and K = 8, the final streaming estimate made 390 mistakes across 128,000 sites. Majority vote made 1,317. At the 1,317 sites where that founder differed from the root, the streaming method missed 28.63% and the majority vote missed 100%. That subset is a diagnostic selected using the true history. It is excluded from the input to every estimator.

The irreversible 99% rule had a different outcome. In this same case, checking every eight arrivals and once at the end yielded 854 wrong commitments in 127,520 decisions. Among those 854, the final forced choice would correctly resolve 568. Checking only at the end yielded 28 wrong commitments in 126,274 decisions. A lower count of mistakes comes with lower coverage. At K = 64 the corresponding wrong counts were 849 and 28.

In the deep binary case, 345 of 1,785 sites committed at K = 8 were wrong (19.33%). At K = 64 the rule committed only two of 128,000 sites. A large score on a fitted tree can be misleading. Model selection, root placement and irreversible merges contribute uncertainty.

### Conditional forced-choice error

Values are expected errors in percent under the exact oracle posterior, averaged over the simulated observations. The two columns for the streaming rule use the same input draws. ESS uses K = 8. In the fault rows the streaming and ESS representatives are noisy, and all numbers here precede the separate storage test.

| Case | Oracle | Offline NJ | Stream 8 | Stream 64 | Flat ESS | Vote |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Balanced binary | 1.0453 | 1.0477 | 1.0518 | 1.0481 | 1.0477 | 1.0453 |
| Balanced ternary | 0.0234 | 0.0514 | 0.0290 | 0.0583 | 0.0342 | 0.0234 |
| Balanced four-way | 0.0117 | 0.0257 | 0.0507 | 0.0429 | 0.1069 | 0.0117 |
| 95% one founder | 0.0616 | 0.3389 | 0.3028 | 0.3250 | 1.0216 | 1.0224 |
| Deep binary | 37.5148 | 40.4521 | 47.0300 | 40.9558 | 38.6230 | 38.4235 |
| Fault rate 0.0001 | 0.0234 | 0.0514 | 0.0545 | 0.0467 | 0.0335 | 0.0234 |
| Fault rate 0.001 | 0.0234 | 0.0514 | 0.2548 | 0.3043 | 0.0831 | 0.0234 |

For any called base a, the true-tree posterior P gives conditional risk 1 − P(a). The paired excess risk for that call is max P − P(a). This uses the oracle only to evaluate a prediction after it is made. The average of these paired differences is an estimate of expected regret. The observed fraction wrong is also available. It can fall below the realized oracle error in finite samples. Tiny differences should be interpreted with their trial-level standard errors.

### Exact checks

The independent uniform root model uses p = 0.01 unless specified. With three directly observed children and p below 3/4, exactly two changed children incur conditional error 7/9. The changed symbols agree with probability 1/3 and force an error. Otherwise all three symbols tie. Three changed children always incur an error. The result is (7 p² − 4 p³)/3. This gives 79.29248% exact recovery of 1,000 independent sites. Observing only the nine grandchildren gives 78.82440% on the true tree.

The Python calculation groups equivalent sibling arrangements, tracks their multiplicities, and checks total mass with integer arithmetic. A separate C++ calculation enumerates 262,144 ordered leaf patterns and all 64 assignments to the three hidden child labels for the ternary depth-two case. Their results agree to the precision shown.

The patterns AAG / AAT / TTT and TTG / TTA / AAA have identical aggregate counts. Each three-letter group denotes siblings. The true tree assigns 99.32325% probability to A for the first pattern and to T for the second. A count-only summary of all nine observations cannot represent both posteriors.

The four-leaf example in exact.txt allows either end of the internal edge to be the root, with equal prior probabilities. Each placement has identical leaf likelihood for all 256 patterns. This example has no equal-depth restriction. The streaming simulations below impose one.

## Reproduce the results

Python 3.12 and NumPy 2.3.5 were used. Run in the extracted directory. Using one worker instead of six gives the same seeded trials. The exact Python script uses only the standard library. The optional C++ check requires a compiler supporting unsigned 128-bit integers.

    python3 ancestral_benchmarks.py
    g++ -std=c++17 -O3 direct_check.cpp -o direct_check
    ./direct_check
    python3 stream_test.py --jobs 6 --k 8 --out rerun8
    python3 stream_test.py --jobs 6 --k 64 --out rerun64

The output folders results and results64 contain the original runs. Each has a summary, raw trial rows and settings. Reruns write fresh CSV files to the directory passed to --out. No downloads or real sequence data are involved.

## Experimental choices

Each of 128 trials uses 1,000 independent uniform root symbols. Each edge independently changes each symbol with probability p, choosing uniformly among the other three. All leaves have the same depth. Each trial shuffles arrival order. Every method sees the same leaf strings. The oracle also knows the rooted tree and true parameters. The two K settings share input sequences. Fault cases reuse the balanced ternary data so the fault effect can be compared directly.

| Scenario | Shape | Leaves | p | q per bit per tick |
| --- | --- | ---: | ---: | ---: |
| balanced2 | Binary depth 5 | 32 | 0.01 | 0 |
| balanced3 | Ternary depth 3 | 27 | 0.01 | 0 |
| balanced4 | Four-way depth 3 | 64 | 0.01 | 0 |
| skew95 | Depth 3, three founders with 95, 2 and 3 leaves | 100 | 0.01 | 0 |
| deep | Binary depth 6 | 64 | 0.21 | 0 |
| fault_low | Ternary depth 3 | 27 | 0.01 | 0.0001 |
| fault_high | Ternary depth 3 | 27 | 0.01 | 0.001 |

For skew95, the first founder has five groups of 10 and five of nine. The other founders have one group each. Founder substitutions occur naturally. The model does not force a change on every site. For deep, the value of b(1 − 4p/3)² is 1.0368. Six levels are a finite stress case, not a study of an asymptotic phase transition.

### Five estimators

1. Oracle uses pruning on the true rooted tree and the true transition rule.
2. Offline NJ fits neighbor joining to corrected mismatch fractions and uses midpoint rooting. It retains all leaves.
3. Stream maintains dense per-group likelihoods and one representative. It rebuilds the fitted tree every eight arrivals and at the last arrival. It uses the same midpoint rule. Each irrevocable commitment is the first prediction with maximum score at least 0.99. The final forced-choice estimate is computed separately, even at locked sites.
4. Flat ESS shares group routing with the streaming method. Each group histogram receives a factor of 1 / (1 + (n − 1)ρ), where n is group size and ρ = (1 − 4p/3)² is a sibling correlation proxy.
5. Vote uses unweighted base counts. Ties use shared pseudorandom priorities independent of the true state. The normalized vote and ESS scores are frequencies. They do not have guaranteed posterior calibration.

For the reference and offline baselines, selective decisions use the final scores only. The final-only columns also apply this convention to the streaming algorithm. Compare forced errors or like-for-like coverage before interpreting selective errors.

### Approximations in the streaming method

The two-edge mismatch probability is s = 2p − 4p²/3. An observation joins the nearest representative if its mismatch fraction is at most s + 2√(s(1−s)/m). Otherwise it starts a new group. On overflow, the nearest pair is merged. The representative of the larger group survives. This is an online proxy for a medoid. Exact medoids would require additional information.

Branch lengths use −log(max(1−4d/3, 1/m)) for mismatch fraction d. Neighbor joining yields an unrooted tree. The midpoint of a longest path supplies an estimated root under the equal-depth assumption. Negative limbs are clipped and a small positive floor avoids zero-probability conflicts. A close join assumes at least one edge of height. Other joins use half the corrected distance. A merge is at least as high as its children. Likelihood messages are multiplied after propagation to that height. Terminal lengths in a rebuilt tree are reduced by the height already represented in each merged group. The groups are never split again.

These choices fix modeling details left open in the proposal. Exact pruning on a fixed fitted tree does not integrate uncertainty over that tree or recover alternatives discarded during merging. The dense implementation uses O(Km + K² + m) working storage for the streaming state. The benchmark driver separately keeps all synthetic tips for the offline methods. A representative comparison requires examining up to m symbols here. No claim of sparse memory or constant update time is made.

### Fault experiment

The inference and storage stages run in sequence. During streaming, the two bits of each active representative symbol flip independently with probability q at each arrival. Distances update accordingly. The counts, likelihood arithmetic, locks during inference and offline data remain trusted. This tests a subset of internal faults.

At handoff, each site uses a lock bit and two symbol bits, with zero placeholder bits when unlocked. Every method receives the same 256-tick fault trace for both raw and protected data within a trial. The protected arm uses a fixed regular (3,6) binary LDPC code with 1,020 total bits and 512 information coordinates per block. Its parity bits also experience noise. Each tick has at most three parallel updates, flipping a bit when all three adjacent checks fail. The code and refresh logic are illustrative. No expansion property, threshold or long-horizon guarantee is asserted.

For a linear code with syndrome-based updates, the residual error relative to a valid word is independent of the word. The implementation simulates that error and tests equivalence against an explicitly encoded random payload. A changed state means the lock bit changed or a committed base was altered. A change only to placeholder bits on an unlocked site does not count. End-of-run state differences exclude transient errors repaired earlier.

| q | K = 8 raw states changed | K = 8 protected states changed |
| ---: | ---: | ---: |
| 0.0001 | 9,493 / 128,000 | 11 / 128,000 |
| 0.001 | 62,304 / 128,000 | 2,633 / 128,000 |

### Reading the CSV files

- forced_error_pct measures realized final mistakes before storage. whole_exact_pct counts trials with no forced-choice mistake.
- conditional_error_pct and conditional_regret_pp use the oracle posterior as described above. regret_pp is the realized paired difference. The suffix se_pp is the standard error across 128 paired trials in percentage points.
- coverage_pct, error_given_commit_pct and wrong_commits describe the actual lock policy. The final_ columns evaluate a single check at the end. A blank selective error means that no site was committed.
- early_wrong_final_right counts wrong early commitments for which the final forced call was correct, whether or not the final score exceeded the gate.
- raw_ and ldpc_ columns describe storage. A reference can be unchanged and still differ from the original ancestor.
- In trials.csv, counts are per trial. conditional_error, conditional_regret and conditional_bad_commits are sums of probabilities over sites. The first founder is always defined before shuffling.

## Background reading

- [Felsenstein, 1981, Evolutionary trees from DNA sequences](https://doi.org/10.1007/BF01734359)
- [Saitou and Nei, 1987, The neighbor-joining method](https://pubmed.ncbi.nlm.nih.gov/3447015/)
- [Roch, 2011, Phase transition in distance-based phylogeny reconstruction](https://arxiv.org/abs/1108.5781)
- [Chilappagari and Vasić, 2007, Fault tolerant memories based on expander graphs](https://doi.org/10.1109/ITW.2007.4313061)
