"""Paired soft JC69 MLE replay and tree reconstruction."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse, time, math
import numpy as np
import stream_test as base
import experiment as prior
from kernel import estimate

M,K,B,S=prior.M,prior.K,prior.B,prior.S
LEAF=1.e-10


class Recorded(base.Sketch):
    """Preserve the old sketch and record its merge tree for the simulator only."""
    def __init__(self,k,m,p,audit=False):
        super().__init__(k,m,p)
        self.trees=[]
        self.ntips=0
        self.audit=audit
        self.audits=[0,0]

    def insert(self,x):
        self.trees.append(self.ntips)
        self.ntips+=1
        super().insert(x)

    def merge(self,i,j,sibling):
        if self.size[j]>self.size[i]:
            i,j=j,i
        h=self.level if sibling else float(base.length(self.d[i,j],self.m))/2
        h=max(h,self.height[i],self.height[j])
        children=tuple((self.trees[t],max(LEAF,h-self.height[t])) for t in (i,j))
        if self.audit:
            # independent dense four-by-four transition and elementwise product
            prior=np.ones((self.m,4))
            for t,(_,edge) in zip((i,j),children):
                a=math.exp(-edge)
                P=a*np.eye(4)+(1-a)/4
                prior*=self.post[t]@P.T
            prior/=prior.sum(axis=1,keepdims=True)
            self.audits[int(sibling)]+=1
        super().merge(i,j,sibling)
        self.trees[i]=children
        self.trees.pop(j)
        if self.audit:
            np.testing.assert_allclose(self.post[i-int(j<i)],prior,rtol=1.e-11,atol=1.e-13)


def weights(rng):
    w=rng.exponential(size=(B,M))
    return w/w.sum(axis=1,keepdims=True)


def lambdas(sk,w):
    k=len(sk.post)
    i,j=np.triu_indices(k,1)
    vec=np.asarray(sk.post)
    c=4*np.einsum('lma,lma->lm',vec[i],vec[j])-1
    lam,it,flags=estimate(c,w)
    stats=(lam.size,(flags==1).sum(),(flags==2).sum(),(flags==3).sum(),
           (it>8).sum(),it.max(initial=0))
    mat=np.zeros((len(w),k,k))
    mat[:,i,j]=mat[:,j,i]=-np.log(lam)
    return mat,np.asarray(stats,dtype=np.int64)


def graph_root(sk,dist,rng):
    g=base.nj_graph(dist)
    split=prior.best_split(g,sk.height,rng)
    return g,split


def fitted_model(sk,rng):
    # one unweighted fitted tree, grafting the recorded collapsed subtrees back
    # in place so that the parametric bootstrap can re-compress all n leaves
    k=len(sk.trees)
    if k==1:
        return sk.trees[0],sk.height[0]
    mat,_=lambdas(sk,np.full((1,sk.m),1/sk.m))
    g,(a,b,x,y)=graph_root(sk,mat[0],rng)
    def side(v,par):
        if v<k:
            return sk.trees[v],sk.height[v],1
        parts=[]
        total=count=0
        for u,e in g[v].items():
            if u==par: continue
            tree,h,tips=side(u,v)
            parts.append((tree,max(e,LEAF)))
            total+=h+tips*e
            count+=tips
        return tuple(parts),total,count
    l,h1,n1=side(a,b)
    r,h2,n2=side(b,a)
    return ((l,max(x,LEAF)),(r,max(y,LEAF))),(h1+h2+n1*x+n2*y)/k


def predict(sk,w,rng,clock=0.):
    """Predict using only the revised distance; return a separate clock arm."""
    k=len(sk.post)
    if k==1:
        p=sk.post[0]
        deficit=max(0.,clock-sk.height[0])
        lam=math.exp(-deficit)
        return p,lam*p+(1-lam)/4,sk.height[0],deficit,np.zeros(6,dtype=np.int64)
    mat,stats=lambdas(sk,w)
    total=np.zeros((4,sk.m))
    adj=np.zeros_like(total)
    sum_h=sum_def=0.
    for dist in mat:
        g,(a,b,x,y)=graph_root(sk,dist,rng)
        def msg(v,pr,e):
            if v<k:
                val=sk.post[v].T
                height=sk.height[v]
                count=1
            else:
                val=1.
                height=0.
                count=0
                for u,z in g[v].items():
                    if u!=pr:
                        sub,h,ct=msg(u,v,z)
                        val=val*sub
                        height+=h
                        count+=ct
                val=prior.pilot.norm(val)
            return prior.pilot.transport(val,e),height+e*count,count
        l,h1,n1=msg(a,b,x)
        r,h2,n2=msg(b,a,y)
        msg=None
        assert n1+n2==k
        fitted=(h1+h2)/k
        delta=max(0.,clock-fitted)
        q=prior.pilot.norm(l*r)
        total+=q
        lam=math.exp(-delta)
        adj+=lam*q+(1-lam)/4
        sum_h+=fitted
        sum_def+=delta
    size=len(w)
    return total.T/size,adj.T/size,sum_h/size,sum_def/size,stats


def data_for(j,r,seed=S):
    name,b,d,p,q=base.SCENARIOS[j]
    ref=1 if q else j
    stream=prior.pilot.Trace([seed,r,ref])
    truth,tips,oracle,_=base.make_case(stream,b,d,p,M,name=='skew95')
    ties=stream.random((M,4))
    size=[95,2,3] if name=='skew95' else [b**(d-1)]*b
    founders=np.repeat(np.arange(b),size)[stream.order]
    noise=np.random.default_rng([seed,r,j,1])
    wt=weights(np.random.default_rng([seed,r,ref,888]))
    return truth,tips,oracle,ties,founders,noise,wt


def clock_for(j):
    name,b,d,p,q=base.SCENARIOS[j]
    # the pilot stores lengths in minus-log correlation units
    return -d*math.log1p(-4*p/3) if name=='skew95' else 0.


def record(args):
    r,folder,seed,only_end=args
    for j,(name,b,d,p,q) in enumerate(base.SCENARIOS):
        truth,tips,oracle,ties,founders,noise,wt=data_for(j,r,seed)
        ref=1 if q else j
        clock=clock_for(j)
        sk=Recorded(K,M,p,audit=True)
        rows=[]
        scores=[]
        decisions=[]
        for n,tip in enumerate(tips,1):
            sk.insert(tip)
            if q: sk.corrupt(noise,q)
            end=n==len(tips)
            if not end and (only_end or not clock or n%8):continue
            key=[seed,r,ref,n,123]
            raw,adj,height,deficit,stats=predict(sk,wt,np.random.default_rng(key),clock)
            np.testing.assert_allclose(raw.sum(axis=1),1.,atol=1e-12)
            np.testing.assert_allclose(adj.sum(axis=1),1.,atol=1e-12)
            if end:
                old=prior.draws_for(sk,wt,True,np.random.default_rng(key)).mean(axis=0)
                all_prob=np.stack([old,raw,adj,oracle])
                final_calls=np.stack([base.calls(v,ties) for v in all_prob])
            rows.append([n,len(set(founders[:n])),height,deficit,clock,*stats])
            scores.append(np.stack([raw.max(axis=1),adj.max(axis=1)]))
            decisions.append(np.stack([base.calls(raw,ties),base.calls(adj,ties)]))
        assert sum(sk.audits)==len(tips)-len(sk.rep)
        np.savez(folder/f'{name}_{r}.npz',truth=truth,prob=all_prob,
                 calls=final_calls,steps=np.array(rows),confidence=np.array(scores),
                 decision=np.array(decisions),merges=sk.audits)
    return r


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=5)
    ap.add_argument('--trials',type=int,default=128)
    ap.add_argument('--seed',type=int,default=S)
    ap.add_argument('--cache',type=Path,default=Path('paired'))
    ap.add_argument('--only-end',action='store_true')
    args=ap.parse_args()
    args.cache.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        todo=[(i,args.cache,args.seed,args.only_end) for i in range(args.trials)]
        for i in ex.map(record,todo):
            if (i+1)%16==0 or i+1==args.trials:
                print(f'{i+1} trials in {time.monotonic()-start:.1f}s',flush=True)


if __name__=='__main__':
    main()
