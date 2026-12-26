"""Independent 64-tip binary streams with a separate difficulty sample."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import time

import numpy as np

from common import B, HERE, M, base, old
from design import all_draws

CAL, HOLD = 869911, 869912
N_CAL, N_HOLD = 8192, 2048
CACHE = HERE / "cache"
RATES = (.01, .21)
NAMES = ("easy", "deep")
DEPTH = 6
K = 8
AUX = 64
CUTOFF = .4
QUOTAS = ((250, 500, 750, 850, 900, 925, 950, 960, 970, 980, 990, 1000),
          (5, 8, 10, 12, 13, 14, 15, 16, 17, 18, 20, 25))
LEVEL = .05 / 4
RESERVE = 1.e-5
TARGETS = (.05, .01)


def mismatch(tips):
    # average unordered-pair hamming fraction, computed from four counts per column
    n = len(tips)
    agree = sum((np.sum(tips == v, axis=0)**2) for v in range(4))
    return float((n*n - agree).mean() / (n * (n-1)))


def gate_bounds(p):
    n = 2**DEPTH
    lam = 1 - 4*p/3
    mu = sum(2**(h-1) * .75*(1-lam**(2*h)) for h in range(1, DEPTH+1)) / (n-1)
    high = .75*n/(n-1)
    assert (p == RATES[0] and mu < CUTOFF) or (p == RATES[1] and mu > CUTOFF)
    return mu, float(np.exp(-2*AUX*((mu-CUTOFF)/high)**2))


def estimate(tips, category, random):
    # every choice below uses the observed gate and the payload only
    sk = old.Recorded(K, M, RATES[category])
    for tip in tips:
        sk.insert(tip)
    draws, _ = all_draws(sk, old.weights(random), random)
    posterior = draws.mean(axis=0)
    call = base.calls(posterior, random.random((M, 4)))
    return call, posterior[np.arange(M), call]


def one(seed, group, i):
    # separate column samples from the same fixed complete tree
    prefix = [seed, i, group]
    p = RATES[group]
    aux = base.make_case(np.random.default_rng(prefix + [1]), 2, DEPTH, p, AUX)[1]
    root, tips, oracle, _ = base.make_case(np.random.default_rng(prefix + [2]), 2, DEPTH, p, M)
    score = mismatch(aux)
    gate = int(score >= CUTOFF)
    # on calibration data, evaluate the correct-routing potential outcome on every
    # stream, including any misroutes. on holdout data, always use the actual gate.
    category = group if seed == CAL else gate
    call, prob = estimate(tips, category, np.random.default_rng(prefix + [3]))
    order = np.argsort(-prob, kind="stable")
    wrong = (call != root)[order]
    risk = (1. - oracle[np.arange(M), call])[order]
    if seed == CAL:
        return dict(gate_score=score, gate=gate,
                    errors=wrong.cumsum()[np.array(QUOTAS[group])-1])
    return dict(gate_score=score, gate=gate, score=prob[order], bad=wrong, risk=risk)


def batch(args):
    seed, group, i, end, dest = args
    data = [one(seed, group, m) for m in range(i, end)]
    packed = {k: np.stack([v[k] for v in data]) for k in data[0]}
    np.savez(dest/f"{seed}_{group}_{i:05d}.npz", **packed)
    return end


def generate(jobs, dest=CACHE):
    start = time.monotonic()
    dest.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for seed, n in [(CAL, N_CAL), (HOLD, N_HOLD)]:
            for group in (0, 1):
                batches = [(seed, group, i, min(i+16, n), dest) for i in range(0, n, 16)]
                for end in pool.map(batch, batches):
                    if end % 2048 == 0 or end == n:
                        print(seed, NAMES[group], end, round(time.monotonic()-start, 1), flush=True)


def load(seed, group, src=CACHE):
    n = N_CAL if seed == CAL else N_HOLD
    blocks = []
    for i in range(0, n, 16):
        with np.load(src/f"{seed}_{group}_{i:05d}.npz") as f:
            blocks.append(dict(f))
    data = {k: np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
    assert len(data["gate"]) == n
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=6)
    p.add_argument("--cache", type=Path, default=CACHE)
    args = p.parse_args()
    generate(args.jobs, args.cache)
