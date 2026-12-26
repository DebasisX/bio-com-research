"""Paired 32-draw uncertainty experiment on the original synthetic exposures."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import math
import time
import numpy as np
import stream_test as base
import run as pilot

B = 32
S = pilot.SEED
K = pilot.K
M = pilot.M
ARMS = ('midpoint','root16base','bin16','both16','bin32_clock','shared_hard','shared_soft','oracle')
# root16base is the earlier clock mixture on the original single distance matrix
STRESS = ('deep', 'skew95')


def best_split(g, costs, rng, test=False):
    """Minimize equal-tip root-to-tip variance on each edge, then choose a root.

    costs[i] is the distance from terminal group i to its own representative
    tip, a clock offset only. Normalize all lengths to minus log correlation.
    """
    k = len(costs)
    cache = {}

    def side(a,b):
        if (a,b) in cache:
            return cache[a,b]
        if a < k:
            v = costs[a]
            val = (1,v,v*v)
        else:
            count = total = sq = 0.
            for t,edge in g[a].items():
                if t==b:
                    continue
                n,x,y = side(t,a)
                count += n
                total += x+n*edge
                sq += y+edge*(2*x+n*edge)
            val = count,total,sq
        cache[a,b] = val
        return val

    def brute(a, b, d):
        if a<k:
            return [d+costs[a]]
        tips = []
        for t,w in g[a].items():
            if t!=b:
                tips.extend(brute(t,a,d+w))
        return tips

    choices = []
    loss = []
    for a in g:
        for b,edge in g[a].items():
            if b<=a:
                continue
            nl,ls,lq = side(a,b)
            nr,rs,rq = side(b,a)
            lmean,rmean = ls/nl,rs/nr
            x = max(0.,min(edge,.5*(edge+rmean-lmean)))
            y = edge-x
            e = (max(0.,lq-lmean*ls)+max(0.,rq-rmean*rs)
                 +nl*nr/(nl+nr)*(lmean+x-rmean-y)**2)
            if test:
                heights = brute(a,b,x)+brute(b,a,y)
                assert np.isclose(np.var(heights)*k, e, atol=1e-9)
                for v in np.linspace(0.,edge,11):
                    assert e<=np.var(brute(a,b,v)+brute(b,a,edge-v))*k + 1e-9
            loss.append(e)
            choices.append((a,b,x,y))
    side = None
    assert len(cache)==2*len(choices)==2*(2*k-3)
    low = min(loss)
    ties = [i for i,y in enumerate(loss) if abs(y-low)<=1.e-12*max(1.,low)]
    return choices[ties[int(rng.integers(len(ties)))]]


def predict_root(posts,raw,height,soft,rng,check=False):
    # soft distances refer to group nodes. raw representative distances refer
    # to observed tips. never debit an already-collapsed height a second time.
    k = len(posts)
    if k==1:
        return posts[0]
    g = base.nj_graph(base.length(raw,len(posts[0])))
    offset = height if soft else [0.]*k
    a,b,x,y = best_split(g,offset,rng,check)

    def travel(i,d):
        return d if soft or i>=k else max(0.,d-height[i])

    def incoming(i,j,d):
        if i<k:
            value = posts[i].T
        else:
            v = 1.
            for t,e in g[i].items():
                if t!=j:
                    v = v*incoming(t,i,e)
            value = pilot.norm(v)
        return pilot.transport(value,travel(i,d))

    score = pilot.norm(incoming(a,b,x)*incoming(b,a,y)).T
    incoming = None
    if check:
        def brute(i,j):
            if i<k:
                return posts[i]
            return base.combine([(brute(t,i),travel(t,e)) for t,e in g[i].items() if t!=j])
        other = base.combine([(brute(a,b),travel(a,x)),(brute(b,a),travel(b,y))])
        assert np.allclose(score,other,atol=1.e-11,rtol=1.e-10)
    return score


def draws_for(sk, weights, soft, rng, by_pair=False):
    k = len(sk.rep)
    if k==1:
        return np.broadcast_to(sk.post[0], (len(weights),sk.m,4)).copy()
    i,j = np.triu_indices(k,1)
    if by_pair:
        fraction = rng.binomial(sk.m,sk.d[i,j],size=(len(weights),len(i))) / sk.m
    elif soft:
        vec = np.asarray(sk.post)
        match = np.einsum('lma,lma->lm',vec[i],vec[j])
        fraction = np.clip(1 - weights @ match.T,0,1)
    else:
        rep = np.asarray(sk.rep)
        fraction = weights @ (rep[i]!=rep[j]).T
    raw = np.zeros((k,k))
    out = []
    for dist in fraction:
        raw[i,j] = raw[j,i] = dist
        out.append(predict_root(sk.post,raw,sk.height,soft,rng))
    return np.stack(out)


def verify():
    rng = np.random.default_rng(71042)
    for k in range(2,9):
        for i in range(4):
            raw = np.triu(rng.uniform(0,.8,(k,k)),1)
            raw += raw.T.copy()
            if not i:
                raw[:] = .02
                np.fill_diagonal(raw,0)
            a = rng.dirichlet(np.ones(4),size=(k,61))
            for soft in (True,False):
                predict_root(a,raw,rng.uniform(0,.11,k),soft,rng,True)
    print('56 clock and probability cross-checks passed',flush=True)


def one_trial(job):
    index,folder = job
    for j,(name,b,d,p,q) in enumerate(base.SCENARIOS):
        ref = 1 if q else j
        source = pilot.Trace([S,index,ref])
        truth,tips,oracle,_ = base.make_case(source,b,d,p,M,name=='skew95')
        ties = source.random((M,4))
        counts = [95,2,3] if name=='skew95' else [b**(d-1)]*b
        founders = np.repeat(np.arange(b),counts)[source.order]
        noise = np.random.default_rng([S,index,j,1])
        old_draws = np.random.default_rng([S,index,ref,317])
        wt = np.random.default_rng([S,index,ref,888]).exponential(size=(B,M))
        wt /= wt.sum(axis=1,keepdims=True)
        profile = base.Sketch(K,M,p)
        stages = []
        confidence = []
        guesses = []
        new_mean = None
        for n,tip in enumerate(tips,1):
            profile.insert(tip)
            if q:
                profile.corrupt(noise,q)
            if n%pilot.STEPS and n!=len(tips):
                continue
            end = n==len(tips)
            # replay the earlier random stream, even for unused checkpoints
            if end:
                old = pilot.compare(profile,old_draws,pilot.B)
            else:
                i,v = np.triu_indices(len(profile.rep),1)
                if len(i):
                    old_draws.binomial(M,profile.d[i,v],size=(pilot.B,len(i)))
            if not end and name not in STRESS:
                continue
            seed = [S,index,ref,n,123]
            draws = draws_for(profile,wt,True,np.random.default_rng(seed))
            new_mean = draws.mean(axis=0)
            candidate = base.calls(new_mean,ties)
            vals = draws[:,np.arange(M),candidate]
            first, second = np.partition(vals,1,axis=0)[:2]
            assert np.all(first<=new_mean.max(axis=1)+1e-12)
            confidence.append(np.stack([new_mean.max(axis=1),first,second]))
            guesses.append(candidate)
            unique = np.unique(founders[:n])
            stages.append([n,profile.size.count(1),len(profile.size),len(unique),
                          sum(counts[i] for i in range(b) if i not in unique)/len(tips)])
        boot32 = draws_for(profile,wt,False,np.random.default_rng(seed+[202]),True).mean(axis=0)
        hard = draws_for(profile,wt,False,np.random.default_rng(seed)).mean(axis=0)
        pred = np.stack([*old,boot32,hard,new_mean,oracle])
        assert np.all(np.isfinite(pred)) and np.min(pred)>=0 and np.allclose(pred.sum(axis=-1),1.)
        assert np.allclose(confidence[-1][0],pred[-2].max(axis=1))
        np.savez(folder/f'{name}_{index}.npz',probs=pred,truth=truth,
                 choice=np.stack([base.calls(v,ties) for v in pred]),
                 stages=np.asarray(stages),calls=np.stack(guesses),scores=np.stack(confidence))
    return index


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=5)
    ap.add_argument('--trials',type=int,default=128)
    ap.add_argument('--cache',type=Path,default=Path('draws'))
    args = ap.parse_args()
    args.cache.mkdir(exist_ok=True,parents=True)
    verify()
    t = time.monotonic()
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        for r in ex.map(one_trial,[(i,args.cache) for i in range(args.trials)]):
            if (r+1)%16==0 or r+1==args.trials:
                print(f'{r+1} trials across seven settings completed in {time.monotonic()-t:.2f}s',flush=True)


if __name__=='__main__':
    main()
