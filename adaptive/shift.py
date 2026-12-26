"""Out-of-model sensitivity check. The two nominal routing rates stay fixed."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from common import M, OUT, base, read_table, write_table
from mix_data import AUX, CACHE, CUTOFF, DEPTH, NAMES, TARGETS, estimate, mismatch

SEED = 869919
POINTS = (.03, .05, .06, .10)
COUNT = 256


def one(job):
    j, i = job
    p = POINTS[j]
    key = [SEED, j, i]
    aux = base.make_case(np.random.default_rng(key+[1]), 2, DEPTH, p, AUX)[1]
    root, tips, _, _ = base.make_case(np.random.default_rng(key+[2]), 2, DEPTH, p, M)
    score = mismatch(aux)
    gate = int(score >= CUTOFF)
    act, prob = estimate(tips, gate, np.random.default_rng(key+[3]))
    bad = (act != root)[np.argsort(-prob, kind="stable")]
    return gate, score, np.r_[0, bad.cumsum()]


def simulate(jobs, cache):
    cache.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for j, p in enumerate(POINTS):
            result = list(pool.map(one, [(j, i) for i in range(COUNT)], chunksize=4))
            g, x, bad = [np.asarray(z) for z in zip(*result)]
            np.savez(cache/f"shift_{j}.npz", gate=g, score=x, bad=bad)
            print("shift", p, int(g.sum()), flush=True)


def evaluate(cache, out):
    configs = read_table(out/"mixture_bounds.csv")
    data = []
    for j, p in enumerate(POINTS):
        with np.load(cache/f"shift_{j}.npz") as f:
            for config in configs:
                if float(config["share_easy"]) != .5:
                    continue
                quotas = np.array([int(config[x+"_quota"]) for x in NAMES])
                calls = quotas[f["gate"]]
                n = calls.sum()
                e = int(f["bad"][np.arange(COUNT), calls].sum())
                data.append(dict(p=p, target_pct=config["target_pct"], streams=COUNT,
                              routed_deep=f["gate"].sum(), mean_pilot=f["score"].mean(),
                              calls=n, errors=e, coverage_pct=100*n/(M*COUNT),
                              observed_pct=100*e/n if n else ""))
    write_table("shift.csv", data, out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--cache", type=Path, default=CACHE)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--mode", choices=["sample", "score", "all"], default="all")
    args = ap.parse_args()
    if args.mode != "score":
        simulate(args.jobs, args.cache)
    if args.mode != "sample":
        evaluate(args.cache, args.out)
