"""Paired calibration experiment for the archived v3 pilot. See README.md."""
from pathlib import Path
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor
import argparse
import csv
import math
import time
import numpy as np
import stream_test as base
from memory import Memory

M = 1000
SEED = 71831
K = 8
B = 16
STEPS = 8
LEVELS = (.95, .99, .999)
METHODS = ('midpoint', 'root', 'bootstrap', 'both')


def norm(v):
    return v / (v[0] + v[1] + v[2] + v[3])


def transport(post, dist):
    lam = math.exp(-max(dist, 1e-10))
    return post * lam + (1. - lam) / 4.


def both_roots(posts, raw, heights, verify=False):
    """Return midpoint and all-edge mixtures, with one fitted split per edge.

    The clock is fit to the representative tips, before subtracting collapsed
    heights from terminal message lengths. Arrays are state by site internally.
    """
    n = len(posts)
    m = len(posts[0])
    if n == 1:
        return posts[0], posts[0]
    g = base.nj_graph(base.length(raw, m))
    edges = [(a, b, w) for a in g for b, w in g[a].items() if a < b]
    assert len(edges) == 2*n - 3
    # delta-method variance proxy on the length scale used by the pilot
    h = np.clip(raw, .5/m, .75*(1-1/m))
    v = (4/3)**2 * h * (1-h) / (m * (1-4*h/3)**2)
    np.fill_diagonal(v, 0.)
    prec = 2*(n-1)/v.sum(axis=1)
    seen = {}

    def discounted(a, length):
        return max(0., length-heights[a]) if a < n else length

    def side(a, b):
        # each directed edge caches the conditional likelihood at the sending
        # endpoint plus three weighted moments of its distances to observed tips
        if (a,b) in seen:
            return seen[a,b]
        if a < n:
            ans = (posts[a].T, float(prec[a]), 0., 0.)
        else:
            s0 = s1 = s2 = 0.
            z = 1.
            for c, w in g[a].items():
                if c == b:
                    continue
                msg, a0, a1, a2 = side(c, a)
                z = z * transport(msg, discounted(c, w))
                s0 += a0
                s1 += a1 + w*a0
                s2 += a2 + 2*w*a1 + w*w*a0
            ans = norm(z), s0, s1, s2
        seen[a,b] = ans
        return ans

    def at(a, b, x, y):
        l = transport(side(a,b)[0], discounted(a,x))
        r = transport(side(b,a)[0], discounted(b,y))
        return norm(l*r)

    def naive(a, b, x, y):
        # independent full upward pass for each root in the verification test
        def prune(i, j):
            if i < n:
                return posts[i]
            return base.combine([(prune(t,i),discounted(t,w)) for t,w in g[i].items() if t!=j])
        return base.combine([(prune(a,b),discounted(a,x)),(prune(b,a),discounted(b,y))])

    fits, loss = [], []
    for a, b, w in edges:
        _, l0, l1, l2 = side(a,b)
        _, r0, r1, r2 = side(b,a)
        left, right = l1/l0, r1/r0
        x = min(w, max(0., (w + right - left) / 2))
        sse = (max(0., l2-left*l1) + max(0., r2-right*r1)
               + (l0*r0/(l0+r0))*(left+x-right-w+x)**2)
        fits.append((a,b,x,w-x))
        loss.append(sse)
    assert len(seen) == 2*len(edges)
    logits = -.5*np.array(loss)
    weights = np.exp(logits - logits.max())
    weights /= weights.sum()
    mix = np.zeros((4,m))
    for weight, fit in zip(weights, fits):
        if weight > 0 or verify:
            z = at(*fit)
            if verify:
                assert np.allclose(z.T, naive(*fit), atol=1e-11, rtol=1e-10)
            mix += weight*z

    # the midpoint operation mutates the graph, so do it after caching both passes
    r = base.midpoint(g, n)
    (a, x), (b, y) = g[r].items()
    mid = at(a,b,x,y).T
    if verify:
        assert np.allclose(mid, base.fitted(posts,raw,heights), atol=1e-11,rtol=1e-10)
    # clear recursive closures before the following tree to reduce peak memory
    seen.clear()
    side = None
    return mid, mix.T


def compare(sk, rng, bsize):
    raw = sk.d
    mid, avg = both_roots(sk.post, raw, sk.height)
    if not np.allclose(mid, sk.predict(), atol=1e-11, rtol=1e-10):
        raise ArithmeticError("midpoint re-rooting discrepancy")
    # use the original call path so near ties match the archived pilot
    mid = sk.predict()
    if len(raw) <= 1:
        return [mid, avg, mid, avg]
    row, col = np.triu_indices(len(raw), 1)
    draws = rng.binomial(sk.m, raw[row, col], size=(bsize, len(row))) / sk.m
    boot = np.zeros_like(mid)
    full = np.zeros_like(mid)
    h = np.zeros_like(raw)
    for draw in draws:
        h[row,col] = h[col,row] = draw
        x,y = both_roots(sk.post,h,sk.height)
        boot += x
        full += y
    return [mid,avg,boot / bsize,full / bsize]


def basal(sk, depth, p):
    # separation is a proxy. the gate never sees true founder identities.
    lam = 1-4*p/3
    cut = .75*(1 - (lam**(2*depth)+lam**(2*depth-2))/2)
    eligible = sk.d > cut
    for a,b,c in combinations(range(len(sk.rep)),3):
        if eligible[a,b] and eligible[b,c] and eligible[a,c]:
            return True
    return False


class Trace:
    def __init__(self, seed):
        self.gen = np.random.default_rng(seed)
        self.integers = self.gen.integers
        self.random = self.gen.random

    def permutation(self, n):
        self.order = self.gen.permutation(n)
        return self.order


def run_trial(args):
    trial, cases, bsize, tmp = args
    for j in cases:
        name, b, depth, p, q = base.SCENARIOS[j]
        ref = 1 if q else j
        stream = Trace([SEED,trial,ref])
        truth, tips, oracle, _ = base.make_case(stream,b,depth,p,M,name == 'skew95')
        sizes = [95,2,3] if name == 'skew95' else [b**(depth-1)]*b
        founders = np.repeat(np.arange(b),sizes)[stream.order]
        ties = stream.random((M,4))
        noise = np.random.default_rng([SEED,trial,j,1])
        draws = np.random.default_rng([SEED,trial,ref,317])
        sk = base.Sketch(K,M,p)
        checkpoints = []
        pred, conf = [], []
        for t, x in enumerate(tips,1):
            sk.insert(x)
            if q:
                sk.corrupt(noise,q)
            if t%STEPS and t != len(tips):
                continue
            estimates = compare(sk,draws,bsize)
            assert all(np.isfinite(v).all() and np.allclose(v.sum(axis=1),1) for v in estimates)
            pred.append(np.stack([base.calls(v,ties) for v in estimates]))
            conf.append(np.stack([v.max(axis=1) for v in estimates]))
            f1 = sk.size.count(1)
            unseen = (1-t/len(tips))*(f1+1)/(t+1)
            checkpoints.append([t,len(tips),len(sk.size),basal(sk,depth,p),unseen,
                                len(set(founders[:t])),f1])
        np.savez(tmp/f"{name}_{trial}.npz", truth=truth, pred=np.array(pred),
                 conf=np.array(conf), table=np.array(checkpoints),
                 oracle_call=base.calls(oracle,ties),oracle_conf=oracle.max(axis=1))
    return trial


def test():
    rng = np.random.default_rng(87)
    for n in range(2,9):
        for rep in range(4):
            probs = [rng.dirichlet(np.ones(4),73) for i in range(n)]
            heights = rng.random(n)*.05
            raw = np.triu(rng.uniform(.001,.81,(n,n)),1)
            if rep == 2:
                raw *= 0.
            both_roots(probs,raw+raw.T,heights,True)
    print('28 root and directed-message checks passed', flush=True)


def launch():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trials',type=int,default=128)
    ap.add_argument('--draws',type=int,default=B)
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--tmp',type=Path,default=Path('cache'))
    ap.add_argument('--cases',type=int,nargs='+',default=[4,3,0,1,2,5,6])
    a = ap.parse_args()
    a.tmp.mkdir(exist_ok=True,parents=True)
    test()
    start = time.monotonic()
    jobs = [(t,a.cases,a.draws,a.tmp) for t in range(a.trials)]
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for i,r in enumerate(ex.map(run_trial,jobs)):
            if i%16==15 or i+1==a.trials:
                print(f"{i+1} paired trials processed in {time.monotonic()-start:.2f}s", flush=True)


if __name__ == '__main__':
    launch()
