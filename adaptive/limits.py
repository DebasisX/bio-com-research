"""Tight leaf-only pointwise error floor for uniform symmetric four-state trees."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import argparse
import numpy as np

from common import OUT, write_table


def ceiling(p, b, depth):
    if not (0 < p < .75 and b >= 1 and depth >= 0):
        raise ValueError("requires a positive contraction, positive branching and nonnegative depth")
    q = Fraction(1)
    for _ in range(depth):
        a = p/3 + (1-4*p/3)*q
        q = a**b / (a**b + 3*((1-a)/3)**b)
    return q


def check_enumeration(p, b, depth):
    """Exact integer pruning over all labeled leaf configurations on small trees."""
    same = 3*(p.denominator - p.numerator)
    change = p.numerator
    messages = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    for _ in range(depth):
        pushed = [tuple(change*sum(t)+(same-change)*v for v in t) for t in messages]
        messages = []
        for children in product(pushed, repeat=b):
            value = [1]*4
            for child in children:
                for j in range(4):
                    value[j] *= child[j]
            messages.append(tuple(value))
    q = ceiling(p, b, depth)
    assert len(messages) == 4**(b**depth)
    assert all(max(v)*q.denominator <= sum(v)*q.numerator for v in messages)
    assert max(messages[0])*q.denominator == sum(messages[0])*q.numerator
    return len(messages)


def consensus_matrix(p, b, depth):
    channel = np.full((4, 4), p/3)
    np.fill_diagonal(channel, 1-p)
    post = np.array([1., 0., 0., 0.])
    for _ in range(depth):
        post = (channel @ post)**b
        post /= post.sum()
    return post[0]


def results():
    rows = []
    for p in (Fraction(1,100), Fraction(21,100)):
        for b in (2, 3, 4):
            for depth in range(1, 7):
                q = ceiling(p, b, depth)
                assert abs(consensus_matrix(float(p), b, depth) - float(q)) < 1.e-14
                rows.append(dict(p=float(p), children=b, depth=depth,
                          upper_posterior=float(q), minimum_expected_error_pct=100*float(1-q)))
    return rows


def verify():
    n = sum(check_enumeration(p, b, d)
            for p in [Fraction(1,100), Fraction(21,100), Fraction(7,10)]
            for b, d in [(2,1), (2,2), (2,3), (3,1), (4,1)])
    print("exact labeled patterns checked", n)
    print("binary depth-six minimum conditional error", float(1-ceiling(Fraction(21,100),2,6)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    verify()
    write_table("limits.csv", results(), args.out)
