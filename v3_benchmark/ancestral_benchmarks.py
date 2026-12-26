#!/usr/bin/env python3
"""Small, exact benchmarks for ancestral reconstruction on a four-state tree.

Run with Python 3.10+ using only the standard library.
    python3 ancestral_benchmarks.py
    python3 ancestral_benchmarks.py --sites 1000 --p 0.01 --threshold 0.99

The root has an independent, uniform prior at each site. Each edge changes its
parent's symbol with probability p, uniformly over the other three symbols.
Only the leaves are observed. Each row averages over every possible leaf pattern
and the hidden states. Probabilities are rational until display. This is a
reference for inference, with no simulation of the storage or streaming policy.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import factorial, prod

BASES = "ATGC"
STATES = range(4)


def channel(p):
    """Return unscaled weights for changing, copying and the common divisor."""
    return p.numerator, 3 * (p.denominator - p.numerator), 3 * p.denominator


def upward(likelihood, weights):
    """Marginalize a child label, leaving a likelihood for each parent label."""
    change, same, _ = weights
    common = change * sum(likelihood)
    return tuple(common + (same - change) * value for value in likelihood)


def unit(i):
    return tuple(int(r == i) for r in STATES)


def expand(records, b, weights):
    """Group patterns by permutations of siblings, retaining multiplicities."""
    messages = [upward(v, weights) for _, v, _ in records]
    for group in combinations_with_replacement(range(len(records)), b):
        # the multiplicity includes the arrangements inside every child tree
        mult = factorial(b) // prod(factorial(n) for n in Counter(group).values())
        mult *= prod(records[g][2] for g in group)
        counts = tuple(sum(records[g][0][i] for g in group) for i in STATES)
        likelihood = tuple(prod(messages[g][r] for g in group) for r in STATES)
        yield counts, likelihood, mult


def score(records, b, depth, weights, threshold):
    # accumulate joint masses for both observations and coarsened histograms
    hist = defaultdict(lambda: [0] * 4)
    mass = hit = selected = errors = patterns = 0
    for counts, joint, mult in records:
        best = max(joint)
        total = sum(joint)
        mass += total * mult
        hit += best * mult
        patterns += mult
        if best * threshold.denominator >= threshold.numerator * total:
            selected += total * mult
            errors += (total - best) * mult
        sums = hist[counts]
        for r in STATES:
            sums[r] += mult * joint[r]
    edges = sum(b ** level for level in range(1, depth + 1))
    assert patterns == 4 ** (b ** depth)
    assert mass == 4 * weights[2] ** edges
    # same prior and known shape, but allocation of tips to subtrees is hidden
    hist_hit = sum(max(sums) for sums in hist.values())
    vote_hit = sum(sums[counts.index(max(counts))] for counts, sums in hist.items())
    assert hit >= hist_hit >= vote_hit
    return (Fraction(mass - hit, mass), Fraction(mass - hist_hit, mass),
            Fraction(mass - vote_hit, mass), Fraction(selected, mass),
            Fraction(errors, selected) if selected else None)


def pct(value):
    if value is None:
        return "n/a"
    return f"{100 * float(value):.7g}%"


def summary(row, sites):
    err, hist, vote, coverage, selective = row
    exact = float(1 - err) ** sites
    print(" ".join(f"{s:>13}" for s in
                   (pct(err), pct(hist), pct(vote), pct(exact), pct(coverage), pct(selective))))


def tree_checks(p, threshold, sites):
    weights = channel(p)
    leaves = [(unit(i), unit(i), 1) for i in STATES]
    print(f"p = {float(p):g}, sites = {sites}, commit at posterior >= {float(threshold):g}")
    print("Rooted regular trees with b children per internal node, d levels of edges.")
    print("b d      BP error    hist error    vote error   whole exact      coverage  answer error")
    for b in (2, 3, 4):
        direct = list(expand(leaves, b, weights))
        row = score(direct, b, 1, weights, threshold)
        if b == 2:
            assert row[0] == p
            if p == Fraction(1, 100) and threshold == Fraction(99, 100):
                agree = (1 - p) ** 2 + p ** 2 / 3
                assert row[3] == agree and row[4] == p ** 2 / (3 * agree)
        if b == 3:
            assert row[0] == (7 * p ** 2 - 4 * p ** 3) / 3
        assert row[0] == row[1] == row[2]
        print(b, 1, end=" ")
        summary(row, sites)
        indirect = score(expand(direct, b, weights), b, 2, weights, threshold)
        assert indirect[0] >= row[0]
        print(b, 2, end=" ")
        summary(indirect, sites)
    print("BP uses the true rooted tree. Hist is optimal given only total counts.")
    print("Vote picks a most frequent symbol. Whole exact assumes independent sites")
    print("and forced BP calls. Coverage and answer error use the threshold for BP.")


def group_likelihood(groups, weights):
    # subgroups are sets of siblings, with each subgroup's parent a child of the root
    messages = []
    for group in groups:
        tips = [upward(unit(BASES.index(s)), weights) for s in group]
        child = tuple(prod(t[r] for t in tips) for r in STATES)
        messages.append(upward(child, weights))
    return tuple(prod(m[r] for m in messages) for r in STATES)


def show_posterior(values):
    return "  ".join(f"{s} {pct(Fraction(v, sum(values)))}" for s, v in zip(BASES, values))


def compression_check(weights):
    a = ("AAG", "AAT", "TTT")
    t = ("TTG", "TTA", "AAA")
    assert Counter("".join(a)) == Counter("".join(t))
    print("\nSame total counts, different sibling groups within a known subtree")
    for groups in (a, t):
        print(" | ".join(groups), "  ", show_posterior(group_likelihood(groups, weights)))


def rooting_check(weights):
    # two hidden nodes joined by one edge, each adjacent to two labeled tips
    tips = [upward(unit(i), weights) for i in STATES]
    mass = known = hidden = 0
    print("\nRoot is equally likely to be either endpoint of the internal edge.")
    for a, b, c, d in product(STATES, repeat=4):
        left = tuple(tips[a][i] * tips[b][i] for i in STATES)
        right = tuple(tips[c][i] * tips[d][i] for i in STATES)
        from_r = upward(right, weights)
        from_l = upward(left, weights)
        lu = tuple(left[i] * from_r[i] for i in STATES)
        lv = tuple(right[i] * from_l[i] for i in STATES)
        assert sum(lu) == sum(lv)
        mixed = tuple(x + y for x, y in zip(lu, lv))
        if (a, b, c, d) == (0, 0, 1, 1):
            print("AA | TT, left root    ", show_posterior(lu))
            print("AA | TT, right root   ", show_posterior(lv))
            print("AA | TT, unknown root ", show_posterior(mixed))
        mass += sum(mixed)
        known += max(lu) + max(lv)
        hidden += max(mixed)
    assert mass == 8 * weights[2] ** 5
    assert hidden <= known
    print("Equal leaf likelihoods verified for all 256 patterns.")
    print("Known root location, per-site error  ", pct(Fraction(mass - known, mass)))
    print("Hidden root location, per-site error ", pct(Fraction(mass - hidden, mass)))
    print("Gap in percentage points             ", f"{100 * (known - hidden) / mass:.8g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=Fraction, default=Fraction(1, 100))
    parser.add_argument("--threshold", type=Fraction, default=Fraction(99, 100))
    parser.add_argument("--sites", type=int, default=1000)
    args = parser.parse_args()
    if not 0 < args.p < Fraction(3, 4):
        parser.error("p must lie strictly between 0 and 0.75")
    if not 0 <= args.threshold <= 1 or args.sites < 1:
        parser.error("threshold must be in [0, 1] and sites must be positive")
    tree_checks(args.p, args.threshold, args.sites)
    compression_check(channel(args.p))
    rooting_check(channel(args.p))


if __name__ == "__main__":
    main()
