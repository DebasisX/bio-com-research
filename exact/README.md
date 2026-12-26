# Exact reconstruction problems

The [C++17 file](reconstruction_tests.cpp) contains both solvers in separate namespaces, examples and brute-force oracles. It assumes valid inputs and uses the alphabet A, T, G and C.

## V1 · Independent sites

Given equal-length copies and a nonnegative integer k, find the unique original string for which at most k copies disagree at each position. Return IMPOSSIBLE if no solution exists or if multiple solutions qualify.

| Copies | k | Result |
| --- | ---: | --- |
| ATGC, ATTC, ATGC | 1 | ATGC |
| ATGC, ATTC | 1 | IMPOSSIBLE |

A symbol needs at least n − k votes in its column. Exactly one symbol must qualify per column. The solver runs in O(nm) time and uses O(m) auxiliary space.

## V2 · Inherited errors

A parent array specifies one rooted tree. The root has parent −1. An empty string denotes an unobserved node. All observed strings have the same positive length. Assign strings to every unobserved node so that each edge changes at most k symbols. Minimize the total number of changes across all edges.

Return IMPOSSIBLE if there is no feasible assignment, AMBIGUOUS if distinct root strings attain the minimum, or the unique optimal root. Multiple internal assignments can share a single root.

The solver removes unobserved branches and unanimous sites, computes a per-column parsimony lower bound, and searches by increasing excess cost. Runtime can grow exponentially. The exhaustive comparisons cover small instances.

### Regression case

```text
copies = ["", "", "GA", "TA", "AT"]
parent = [-1, 0, 1, 0, 0]
k = 1
optimal root = "AA"
minimum cost = 3
```

Each recursive column owns its own assignment vector. The older shared vector allowed a deeper column to overwrite the parent state for a pending branch.

## Validation

Run these commands from this directory.

```sh
g++ -std=c++17 -O2 reconstruction_tests.cpp -o check
./check
```

The corrected build passes six examples, 276,212 V1 inputs and 205,056 V2 inputs. To reproduce the old bug, compile the same file with the flag below. This diagnostic build intentionally exits with a failure status when it finds mismatches.

```sh
g++ -std=c++17 -O2 -DREPRODUCE_ORIGINAL reconstruction_tests.cpp -o before
./before
```
