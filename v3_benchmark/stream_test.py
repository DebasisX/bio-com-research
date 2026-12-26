"""A reproducible pilot comparing five inference rules on synthetic four-state data.

Run python3 stream_test.py --help for options. Requires numpy. Read README.md for
the assumptions, especially the clock, approximation and fault boundaries.
"""

import argparse
import csv
import math
from pathlib import Path
import time
import numpy as np
from memory import Memory

EYE = np.eye(4)
METHODS = ("oracle", "offline_nj", "stream", "flat_ess", "vote")
SCENARIOS = [
    ("balanced2", 2, 5, .01, 0.0),
    ("balanced3", 3, 3, .01, 0.0),
    ("balanced4", 4, 3, .01, 0.0),
    ("skew95", 3, 3, .01, 0.0),
    ("deep", 2, 6, .21, 0.0),
    ("fault_low", 3, 3, .01, .0001),
    ("fault_high", 3, 3, .01, .001)
]


def normalize(x):
    return x / x.sum(axis=1, keepdims=True)


def message(post, length):
    # uniform stationary distribution, length is minus log of the second eigenvalue
    lam = math.exp(-max(length, 1e-10))
    return lam * post + (1 - lam) / 4


def combine(children):
    out = None
    for post, edge in children:
        evidence = message(post, edge)
        out = evidence if out is None else normalize(out * evidence)
    return out


def make_case(rng, b, depth, p, m, skew=False):
    # the estimator never receives latent states, apart from scoring after inference
    root = rng.integers(0, 4, m, dtype=np.uint8)
    step = -math.log1p(-4*p/3)
    tips = []
    founders = []

    def visit(state, level, path):
        if level == depth:
            tips.append(state)
            return EYE[state]
        fan = b
        if skew and level == 1:
            fan = (10, 1, 1)[path[0]]
        if skew and level == 2:
            fan = 10 - int(path[1] >= 5) if path[0] == 0 else path[0] + 1
        children = []
        for i in range(fan):
            delta = rng.integers(1, 4, m, dtype=np.uint8)
            child = (state + delta * (rng.random(m) < p)) % 4
            if not path:
                founders.append(child)
            children.append((visit(child, level+1, path+(i,)), step))
        return combine(children)

    oracle = visit(root, 0, ())
    assert len(tips) == (100 if skew else b**depth)
    return root, np.array(tips)[rng.permutation(len(tips))], oracle, (founders[0] != root)


def distances(tips):
    n = len(tips)
    d = np.zeros((n, n))
    for i in range(1, n):
        d[i, :i] = (tips[:i] != tips[i]).mean(axis=1)
        d[:i, i] = d[i, :i]
    return d


def length(d, m):
    # cap saturation at a residual signal of 1/m and clip negative lengths
    return -np.log(np.maximum(1-4*d/3, 1/m))


def nj_graph(d):
    # standard neighbor joining, followed by a nonnegative projection of limbs
    d = d.copy()
    n = len(d)
    vertices = list(range(n))
    graph = {i: {} for i in vertices}

    def add(i, j, limb):
        graph[i][j] = graph[j][i] = max(float(limb), 0.)

    while len(vertices) > 2:
        size = len(vertices)
        sums = d.sum(axis=0)
        q = (size - 2) * d - sums[:, None] - sums[None, :]
        np.fill_diagonal(q, np.inf)
        i, j = sorted(np.unravel_index(q.argmin(), q.shape))
        z = len(graph)
        graph[z] = {}
        left = .5*(d[i, j] + (sums[i]-sums[j])/(size-2))
        add(z, vertices[i], left)
        add(z, vertices[j], d[i, j]-left)
        new = (d[i] + d[j] - d[i, j]) / 2
        d[i, :] = new
        d[:, i] = new
        d[i, i] = 0.
        d = np.delete(np.delete(d, j, axis=0), j, axis=1)
        vertices[i] = z
        vertices.pop(j)
    add(vertices[0], vertices[1], d[0, 1])
    return graph


def midpoint(graph, n):
    # orient the fitted tree at the middle of a longest path between tips
    def farthest(start):
        parent = {start: None}
        dist = {start: 0.}
        stack = [start]
        while stack:
            v = stack.pop()
            for u, w in graph[v].items():
                if u in parent:
                    continue
                parent[u] = v
                dist[u] = dist[v] + w
                stack.append(u)
        _, leaf = max((dist[i], i) for i in range(n) if i != start)
        return leaf, parent, dist[leaf]

    u = farthest(0)[0]
    v, parent, diameter = farthest(u)
    remaining = diameter/2
    while True:
        w = parent[v]
        dist = graph[v][w]
        if dist >= remaining - 1e-13 or w == u:
            break
        remaining -= dist
        v = w
    part = min(dist, max(0., remaining))
    del graph[v][w], graph[w][v]
    root = len(graph)
    graph[root] = {v: part, w: dist - part}
    graph[v][root] = part
    graph[w][root] = dist - part
    return root


def fitted(posts, raw, height):
    n, m = len(posts), len(posts[0])
    if n == 1:
        return posts[0]
    graph = nj_graph(length(raw, m))
    root = midpoint(graph, n)

    def upward(node, prev):
        if node < n:
            return posts[node]
        children = []
        for other, edge in graph[node].items():
            if other == prev:
                continue
            # avoid counting the part below a merged clade twice
            if other < n:
                edge = max(0., edge - height[other])
            children.append((upward(other, node), edge))
        return combine(children)
    return upward(root, None)


class Sketch:
    # one representative, size, estimated subtree height and two separate
    # summaries for each group. the likelihood and count methods share routing.
    def __init__(self, k, m, p):
        self.k = k
        self.m = m
        self.level = -math.log1p(-4*p/3)
        self.rho = math.exp(-2*self.level)
        sibling = 2*p-4*p*p/3
        self.close = sibling + 2*math.sqrt(sibling*(1-sibling)/m)
        self.rep = []
        self.size = []
        self.height = []
        self.post = []
        self.hist = []
        self.d = np.zeros((0, 0))

    def insert(self, seq):
        # compute all distances to the new observation once
        n = len(self.rep)
        ds = np.array([np.count_nonzero(x != seq)/self.m for x in self.rep])
        self.rep.append(seq.copy())
        self.size.append(1)
        self.height.append(0.)
        self.post.append(EYE[seq])
        self.hist.append(EYE[seq].astype(np.int32))
        d = np.zeros((n+1, n+1))
        d[:n, :n] = self.d
        d[:n, n] = d[n, :n] = ds
        self.d = d

        if n and ds.min() <= self.close:
            self.merge(int(ds.argmin()), n, True)
        elif n == self.k:
            np.fill_diagonal(d, np.inf)
            i, j = sorted(np.unravel_index(d.argmin(), d.shape))
            np.fill_diagonal(d, 0.)
            self.merge(i, j, False)
        assert len(self.rep) <= self.k

    def merge(self, i, j, sibling):
        if self.size[j] > self.size[i]:
            i, j = j, i
        # keep a representative of the larger group, breaking ties by arrival
        h = self.level if sibling else float(length(self.d[i, j], self.m))/2
        h = max(h, self.height[i], self.height[j])
        self.post[i] = combine([(self.post[i], h-self.height[i]),
                                (self.post[j], h-self.height[j])])
        self.height[i] = h
        self.hist[i] += self.hist[j]
        self.size[i] += self.size[j]
        for store in (self.rep, self.size, self.height, self.post, self.hist):
            store.pop(j)
        self.d = np.delete(np.delete(self.d, j, axis=0), j, axis=1)

    def corrupt(self, rng, q):
        # faults in the two bits per stored representative symbol
        for i, rep in enumerate(self.rep):
            n = rng.binomial(2*self.m, q)
            if n:
                bits = rng.choice(2*self.m, n, replace=False)
                np.bitwise_xor.at(rep, bits//2, (1 << (bits % 2)).astype(np.uint8))
                ds = np.array([np.count_nonzero(x != rep)/self.m for x in self.rep])
                self.d[i] = self.d[:, i] = ds

    def predict(self):
        return fitted(self.post, self.d, self.height)

    def flat(self):
        return normalize(sum(h / (1 + (n-1)*self.rho)
                             for h, n in zip(self.hist, self.size)))


def calls(post, ties):
    # shared random priorities make exact ties independent of base order
    equal = np.isclose(post, post.max(axis=1, keepdims=True), rtol=1e-12, atol=1e-15)
    return (equal*ties).argmax(axis=1).astype(np.uint8)


def estimate(tips, oracle, k, p, q, rng, threshold, stride, ties):
    n, m = tips.shape
    sketch = Sketch(k, m, p)
    locked = np.zeros(m, dtype=bool)
    early = np.zeros(m, dtype=bool)
    committed = np.zeros(m, dtype=np.uint8)
    votes = np.zeros((m, 4), dtype=np.int32)
    peak = 0
    for t, x in enumerate(tips, 1):
        sketch.insert(x)
        if q:
            sketch.corrupt(rng, q)
        votes[np.arange(m), x] += 1
        peak = max(peak, len(sketch.rep))
        if t % stride == 0 or t == n:
            post = sketch.predict()
            new = (~locked) & (post.max(axis=1) >= threshold)
            committed[new] = calls(post, ties)[new]
            locked |= new
            if t != n:
                early |= new
    assert sum(sketch.size) == n
    assert np.allclose(distances(np.array(sketch.rep)), sketch.d)
    assert np.array_equal(sum(sketch.hist), votes)
    offline = fitted([EYE[t] for t in tips], distances(tips), np.zeros(n))
    scores = (oracle, offline, post, sketch.flat(), normalize(votes))
    full = []
    masks = []
    saved = []
    for name, score in zip(METHODS, scores):
        assert np.isfinite(score).all() and np.allclose(score.sum(axis=1), 1)
        pred = calls(score, ties)
        full.append(pred)
        if name == "stream":
            masks.append(locked)
            saved.append(committed)
        else:
            mask = score.max(axis=1) >= threshold
            masks.append(mask)
            saved.append(np.where(mask, pred, 0))
    return (np.stack(full), np.stack(masks), np.stack(saved), peak,
            early, post.max(axis=1) >= threshold)


def storage_stats(mask, saved, error, root):
    bits = error.reshape(-1, 3)
    new_mask = mask ^ bits[:, 0].astype(bool)
    new_value = saved ^ bits[:, 1] ^ (bits[:, 2] << 1)
    changed = (mask != new_mask) | (mask & (new_value != saved))
    return [int(np.count_nonzero(changed)), int(new_mask.sum()),
            int(np.count_nonzero(new_mask & (new_value != root)))]


def replicate(config):
    r, args = config
    memory = Memory()
    rows = []
    for j, (name, b, d, p, q) in enumerate(SCENARIOS):
        # replay the same balanced ternary dataset with and without faults
        scenario = 1 if q else j
        stream = np.random.default_rng([args.seed, r, scenario])
        root, tips, oracle, mutated = make_case(stream, b, d, p, args.sites, name == "skew95")
        ties = stream.random((args.sites, 4))
        noise = np.random.default_rng([args.seed, r, j, 1])
        pred, masks, saved, peak, early, final_mask = estimate(
            tips, oracle, args.k, p, q, noise, args.threshold, args.stride, ties)
        if q:
            faults = memory.errors(3*args.sites, q, args.ticks,
                                   np.random.default_rng([args.seed, r, j, 2]))
        else:
            faults = [np.zeros(3*args.sites, dtype=np.uint8)] * 2
        # conditional error for each action under the exact, full-data posterior
        # gives a lower-variance paired comparison than realized misses alone
        site = np.arange(args.sites)
        opt = oracle.max(axis=1)
        for i, method in enumerate(METHODS):
            mask = masks[i]
            final_bad = pred[i] != root
            saved_bad = mask & (saved[i] != root)
            final_sel = final_mask if method == "stream" else mask
            before = early if method == "stream" else np.zeros_like(mask)
            risk = 1 - oracle[site, pred[i]]
            gap = opt - oracle[site, pred[i]]
            assert np.all(gap >= -1e-12)
            conditional_wrong = np.sum((1-oracle[site,saved[i]]) * mask)
            row = dict(case=name, trial=r, method=method, m=args.sites, p=p, q=q, b=b,
                       depth=d, leaves=len(tips), k=args.k, peak_groups=peak,
                       conditional_error=float(risk.sum()),
                       conditional_regret=float(gap.sum()),
                       conditional_bad_commits=float(conditional_wrong),
                       forced_wrong=int(final_bad.sum()), oracle_wrong=int((pred[0]!=root).sum()),
                       mutated_founder=int(mutated.sum()), wrong_at_mutated=int((mutated & final_bad).sum()),
                       commits=int(mask.sum()), wrong_commits=int(saved_bad.sum()),
                       early=int(before.sum()), early_wrong=int((before & saved_bad).sum()),
                       early_wrong_final_right=int((before & saved_bad & ~final_bad).sum()),
                       final_commits=int(final_sel.sum()), final_wrong=int((final_sel & final_bad).sum()))
            for label, e in zip(("raw", "ldpc"), faults):
                changed, count, wrong = storage_stats(mask, saved[i], e, root)
                row[label+"_state_changes"] = changed
                row[label+"_commits"] = count
                row[label+"_wrong"] = wrong
                row[label+"_bit_errors"] = int(e.sum())
            rows.append(row)
    return rows


def save_rows(path, rows):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def stats(rows):
    def total(key):
        return sum(r[key] for r in rows)

    def pct(num, den="m"):
        return 100 * total(num) / total(den) if total(den) else ""

    delta = np.array([100*(r["forced_wrong"] - r["oracle_wrong"])/r["m"] for r in rows])
    paired = np.array([100*r["conditional_regret"]/r["m"] for r in rows])
    summary = dict(case=rows[0]["case"], method=rows[0]["method"], p=rows[0]["p"],
                   q=rows[0]["q"], k=rows[0]["k"], trials=len(rows), sites=total("m"),
                   forced_error_pct=pct("forced_wrong"),
                   conditional_error_pct=pct("conditional_error"),
                   conditional_regret_pp=float(paired.mean()),
                   conditional_regret_se_pp=float(paired.std(ddof=1)/math.sqrt(len(paired))) if len(paired)>1 else "",
                   expected_error_given_commit_pct=pct("conditional_bad_commits","commits"),
                   regret_pp=float(delta.mean()),
                   regret_se_pp=float(delta.std(ddof=1)/math.sqrt(len(delta))) if len(delta)>1 else "",
                   whole_exact_pct=100*sum(r["forced_wrong"]==0 for r in rows)/len(rows),
                   coverage_pct=pct("commits"),
                   error_given_commit_pct=pct("wrong_commits","commits"),
                   wrong_commits=total("wrong_commits"),
                   early_commits=total("early"), early_wrong=total("early_wrong"),
                   early_wrong_final_right=total("early_wrong_final_right"),
                   final_coverage_pct=pct("final_commits"),
                   final_error_given_commit_pct=pct("final_wrong","final_commits"),
                   final_wrong=total("final_wrong"), founder_changed_sites=total("mutated_founder"),
                   forced_error_if_founder_changed_pct=pct("wrong_at_mutated", "mutated_founder"))
    for tag in ("raw", "ldpc"):
        summary[tag+"_state_changed_pct"] = pct(tag+"_state_changes")
        summary[tag+"_bit_error_pct"] = pct(tag+"_bit_errors")/3
        summary[tag+"_coverage_pct"] = pct(tag+"_commits")
        summary[tag+"_error_given_commit_pct"] = pct(tag+"_wrong",tag+"_commits")
    return summary


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--trials", type=int, default=128)
    cli.add_argument("--seed", type=int, default=71831)
    cli.add_argument("--k", type=int, default=8)
    cli.add_argument("--sites", type=int, default=1000)
    cli.add_argument("--threshold", type=float, default=.99)
    cli.add_argument("--stride", type=int, default=8)
    cli.add_argument("--ticks", type=int, default=256)
    cli.add_argument("--jobs", type=int, default=1)
    cli.add_argument("--out", type=Path, default=Path("results"))
    args = cli.parse_args()
    if min(args.k, args.trials, args.stride, args.jobs, args.ticks) < 1 or args.sites < 2:
        cli.error("positive counts and at least two sites are required")
    if not 0 <= args.threshold <= 1 or args.seed < 0:
        cli.error("threshold must be a probability and the seed nonnegative")
    Memory().test()
    start = time.monotonic()
    configs = [(i, args) for i in range(args.trials)]
    if args.jobs == 1:
        data = [replicate(c) for c in configs]
    else:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(args.jobs) as ex:
            data = list(ex.map(replicate, configs))
    rows = [r for trial in data for r in trial]
    summary = []
    print("case             oracle   offline    stream       ess      vote   (forced errors in percent)")
    for case, *_ in SCENARIOS:
        group = []
        for method in METHODS:
            subset = [r for r in rows if r["case"]==case and r["method"]==method]
            summary.append(stats(subset))
            group.append(summary[-1]["forced_error_pct"])
        print(f"{case:<14s}", "".join(f"{n:10.5f}" for n in group))
    args.out.mkdir(exist_ok=True, parents=True)
    save_rows(args.out/"trials.csv", rows)
    save_rows(args.out/"summary.csv", summary)
    with (args.out/"settings.txt").open("w") as f:
        print(f"numpy {np.__version__}", file=f)
        for k, v in vars(args).items():
            if k != "out":
                print(k, v, file=f)
    print("Elapsed seconds", round(time.monotonic()-start, 1))


if __name__ == "__main__":
    main()
