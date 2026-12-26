"""Independent checks on shared-column likelihoods and threshold counts."""
import numpy as np
import math
from scipy.stats import binom
from paired import Recorded,base,prior,K,M,clock_for,data_for,predict,lambdas
from simulate import GRID,tally
from score import cp


def main():
    rng=np.random.default_rng(2018)
    scores=np.r_[rng.random(500),GRID,0.,1.]
    bad=rng.random(len(scores))<.6
    assert np.array_equal(tally(scores,None),[(scores>=v).sum() for v in GRID])
    assert np.array_equal(tally(scores,bad),[(bad&(scores>=v)).sum() for v in GRID])
    for n in (20,100,512,1024,511780):
        wrong=np.array([0,1,n//4,n-1])
        for delta in (.05,.05/14):
            np.testing.assert_allclose(binom.cdf(wrong,n,cp(wrong,n,delta)),delta,atol=1.e-10)
    # sum the original stationary four-state pair likelihood with both hidden
    # symbols explicit, for random normalized and unnormalized soft inputs
    x=rng.exponential(size=(M,4))
    y=rng.exponential(size=(M,4))
    c=(x*y).sum(axis=1)/x.sum(axis=1)/y.sum(axis=1)
    for lam in (0.,.001,.15,.5,.999,1.):
        joint=(lam*np.eye(4)+(1.-lam)/4)/4
        raw=np.einsum('ia,ab,ib->i',x,joint,y)
        expected=x.sum(1)*y.sum(1)*(1+lam*(4*c-1))/16
        np.testing.assert_allclose(raw,expected,rtol=2.e-14)
    count=0
    for j,(case,b,d,p,q) in enumerate(base.SCENARIOS):
        _,tips,_,_,_,noise,w=data_for(j,0)
        sk=Recorded(K,M,p,audit=True)
        for tip in tips:
            sk.insert(tip)
            if q: sk.corrupt(noise,q)
        # inject the same distances into the original tree and BP code
        # and the new evaluator. identity at the level of final probabilities
        dist,_=lambdas(sk,w)
        r=np.random.default_rng(343)
        total=[]
        for mat in dist:
            g=base.nj_graph(mat)
            a,b,x,y=prior.best_split(g,sk.height,r)
            def prune(i,j):
                if i<len(sk.post):return sk.post[i]
                return base.combine([(prune(t,i),length) for t,length in g[i].items() if t!=j])
            total.append(base.combine([(prune(a,b),x),(prune(b,a),y)]))
        pnew,_,_,_,_=predict(sk,w,np.random.default_rng(343),clock_for(j))
        np.testing.assert_allclose(pnew,np.mean(total,axis=0),rtol=1.e-11,atol=1.e-13)
        count+=len(dist)
    print('passed 500 grid checks per count type, 40 binomial checks, 6000 pair likelihood checks,',
          count,'tree draws checked in seven ensemble means')


if __name__=='__main__':
    main()
