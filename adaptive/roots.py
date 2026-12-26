"""Compare continuous clock roots and degree-restricted nodes on the same trees."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import math
from pathlib import Path

import numpy as np

from common import (B, CASES, DEEP, M, OUT, PREVIOUS, S, SKEW, base, case_name,
                    collapse, draw_prob, geo, old, read_table, seed_for, sketch,
                    weighted_root, write_table)

ARMS = ("replay", "collapse", "node3", "bic4", "aic4", "bic3", "aic3")
FRESH = 780159
SIZES = {"skew95": 512, "balanced3": 512, "balanced4": 512, "balanced2": 256, "deep": 256}
FLOOR = 1.e-24


def variance(distance, height, split):
    a, b, x, y = split
    return float(np.var(np.minimum(distance[a] + x, distance[b] + y) + height))


def best_vertex(g, distance, height, degree, rng):
    k = len(height)
    ids = [v for v in g if v >= k and len(g[v]) >= degree]
    if not ids:
        return None
    scores = np.var(distance[ids] + height, axis=1)
    ties = np.flatnonzero(scores <= scores.min() + 1.e-12)
    i = int(ties[rng.integers(len(ties))])
    u = ids[i]
    v = next(iter(g[u]))
    return (u, v, 0., g[u][v]), float(scores[i])


def penalized(edge, edge_loss, vertex, k, penalty):
    """Profile a common variance. The penalty is a heuristic for correlated tips."""
    if vertex is None:
        return edge, False
    split, loss = vertex
    improvement = k * (math.log(max(loss, FLOOR)) - math.log(max(edge_loss, FLOOR)))
    return (edge, False) if improvement > penalty else (split, True)


def choices(g, height, rngs):
    k = len(height)
    geometry = geo(g, k)
    d = geometry[0]
    edge = weighted_root(g, geometry, height, np.full(k, 1. / k), rngs[0])
    loss = variance(d, height, edge)
    vertices = {m: best_vertex(g, d, height, m, rngs[m-2]) for m in [3, 4]}
    opts = {"collapse": (edge, False),
            "node3": (vertices[3][0], True) if vertices[3] else (edge, False)}
    for degree in [4, 3]:
        for name, penalty in [("bic", math.log(k)), ("aic", 2.)]:
            opts[name + str(degree)] = penalized(edge, loss, vertices[degree], k, penalty)
    return opts, vertices[4] is not None


def is_node(split, k):
    a, b, x, y = split
    return (a >= k and x <= 1.e-9) or (b >= k and y <= 1.e-9)


def trial(task):
    seed, j, i = task
    root, tips, oracle, ties, _, noise, weights = old.data_for(j, i, seed)
    sk = sketch(old.Recorded, 8, j, tips, noise)
    k = len(sk.post)
    if k < 2:
        raise ValueError("the root comparison needs at least two retained groups")
    mats = old.lambdas(sk, weights)[0]
    key = seed_for(seed, j, i, len(tips))
    rr, *rngs = [np.random.default_rng(key) for _ in range(4)]
    totals = {a: np.zeros((M, 4)) for a in ARMS}
    chose = dict.fromkeys(ARMS, 0)
    at_node = dict.fromkeys(ARMS, 0)
    eligible = dropped = 0
    for mat, w in zip(mats, weights):
        g, orig = old.graph_root(sk, mat, rr)
        totals["replay"] += draw_prob(g, orig, sk.post, sk.height)[0]
        at_node["replay"] += int(is_node(orig, k))
        tree, n, _ = collapse(g, sk.post, w)
        dropped += n
        opts, available = choices(tree, sk.height, rngs)
        eligible += int(available)
        # all policies share the same topology and likelihoods on this draw
        computed = {}
        for arm, (split, choose) in opts.items():
            if split not in computed:
                computed[split] = draw_prob(tree, split, sk.post, sk.height)[0]
            totals[arm] += computed[split]
            chose[arm] += int(choose)
            at_node[arm] += int(is_node(split, k))
    rows = []
    for arm in ARMS:
        z = totals[arm] / B
        assert np.max(np.abs(z.sum(axis=1) - 1)) < 1.e-11
        a = base.calls(z, ties)
        err = a != root
        conf = z.max(axis=1)
        if arm == "replay":
            orig_bad = err
        if arm == "collapse":
            continuous = a
        costs = 1. - oracle[np.arange(M), a]
        top = np.argsort(-conf, kind="stable")[:16]
        rows.append(dict(panel="pilot" if seed == S else "replication",
                         case=case_name(j), stream=i, arm=arm, k=k,
                         eligible4=eligible, contracted=dropped, chose_node=chose[arm],
                         at_node=at_node[arm], wrong=int(err.sum()),
                         recovered=int((orig_bad & ~err).sum()),
                         introduced=int((~orig_bad & err).sum()),
                         changed_from_collapse="" if arm == "replay" else int((a != continuous).sum()),
                         signed_pp=100 * (conf.mean() + err.mean() - 1),
                         oracle_pct=100 * costs.mean(), wrong16=int(err[top].sum()),
                         oracle16_pct=100 * costs[top].mean()))
    return rows


def summarize(rows):
    summary = []
    for panel, case in dict.fromkeys((r["panel"], r["case"]) for r in rows):
        sel = [r for r in rows if r["panel"] == panel and r["case"] == case]
        arms = {a: [x for x in sel if x["arm"] == a] for a in ARMS}
        n = len(arms["replay"])
        idx = np.random.default_rng([4829, CASES[case], n]).integers(n, size=(4000, n))
        for a, tab in arms.items():
            def field(name):
                return np.array([float(x[name]) for x in tab])
            err = field("wrong")
            if a == "replay":
                baseline = err
            di = (err - baseline) * 100 / M
            low, high = np.quantile(di[idx].mean(axis=1), [.025, .975])
            summary.append(dict(panel=panel, case=case, streams=n, arm=a,
                wrong=int(err.sum()), error_pct=err.mean()*100/M, delta_pp=di.mean(),
                low_pp=low, high_pp=high, signed_pp=field("signed_pp").mean(),
                oracle_pct=field("oracle_pct").mean(), eligible4_pct=field("eligible4").mean()*100/B,
                node_choice_pct=field("chose_node").mean()*100/B, node_location_pct=field("at_node").mean()*100/B,
                changed_from_collapse="" if a == "replay" else int(field("changed_from_collapse").sum()),
                errors16=int(field("wrong16").sum()), oracle16_pct=field("oracle16_pct").mean()))
    return summary


def check_reference(summary):
    references = {}
    for panel, file in [("pilot", "structure.csv"), ("replication", "node_replication.csv")]:
        for r in read_table(PREVIOUS / "results" / file):
            if r["arm"] in ("replay", "collapse", "collapse_node"):
                arm = "node3" if r["arm"] == "collapse_node" else r["arm"]
                references[panel, r["case"], arm] = r
    for r in read_table(PREVIOUS / "results" / "projection.csv"):
        if r["arm"] == "collapse_node":
            references["pilot", "skew95", "node3"] = r
    available = {(r["panel"], r["case"], r["arm"]): r for r in summary}
    for key, ref in references.items():
        r = available[key]
        assert int(r["wrong"]) == int(ref["wrong"]), (key, r, ref)
        assert abs(float(r["signed_pp"]) - float(ref["signed_pp"])) < 1.e-9, key
    return len(references)


def run(jobs, out):
    rows = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for seed, sizes in [(S, {name: 128 for name in CASES}), (FRESH, SIZES)]:
            for case, n in sizes.items():
                batch = pool.map(trial, [(seed, CASES[case], i) for i in range(n)], chunksize=3)
                start = len(rows)
                for result in batch:
                    rows.extend(result)
                print(seed, case, [sum(r["wrong"] for r in rows[start:] if r["arm"] == a)
                                   for a in ARMS], flush=True)
    summary = summarize(rows)
    write_table("root_streams.csv.gz", rows, out)
    write_table("root_scores.csv", summary, out)
    print("archived control rows verified", check_reference(summary))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=6)
    p.add_argument("--out", type=Path, default=OUT)
    opts = p.parse_args()
    run(opts.jobs, opts.out)
