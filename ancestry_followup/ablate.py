"""Replay the original seven scenarios. Distinguish routing, offsets, resolution and rooting."""
import time,argparse
from concurrent.futures import ProcessPoolExecutor
from structure import *

def calculate(job):
    j,i=job
    root,tips,oracle,ties,labels,noise,w=old.data_for(j,i)
    name,b,d,p,q=base.SCENARIOS[j]
    actual,check=founder_states(j,i,root)
    assert np.array_equal(tips,check)
    rt=actual!=root[None,:]
    x=sketch(old.Recorded,8,j,tips,noise)
    y=sketch(Refit,8,j,tips,np.random.default_rng([S,i,j,1]))
    assert [leaf_indices(t) for t in x.trees]==[leaf_indices(t) for t in y.trees]
    assert np.array_equal(x.rep,y.rep)
    k=len(x.post)
    assert k>=2
    groups=[set(labels[leaf_indices(t)]) for t in x.trees]
    lab=None
    if j==SKEW:
        assert all(len(v)==1 for v in groups)
        lab=np.array([next(iter(v)) for v in groups])
        assert np.array_equal(np.bincount(lab),[6,1,1])
    U=np.ones(k)/k
    key=seed_for(S,j,i,len(tips))
    ix,jx=np.triu_indices(k,1)
    m0=old.lambdas(x,w)[0]
    m1=old.lambdas(y,w)[0]
    ref=np.asarray(x.post)
    vec=np.einsum('lma,lma->lm',ref[ix],ref[jx])
    m2=np.zeros_like(m0)
    m2[:,ix,jx]=m2[:,jx,ix]=base.length(np.clip(1.-w@vec.T,0.,1.),M)
    options=['replay','offsets_only','gls','collapse','collapse_gls','node_only','online_mle',
             'online_collapse_gls','expected']
    if j==SKEW:options+=['true_groups']
    totals={a:np.zeros((M,4)) for a in options}
    rr={a:np.random.default_rng(key) for a in options}
    plots=[]
    for t in range(B):
        for index,(sk,D) in enumerate(((x,m0),(y,m1),(x,m2))):
            g=base.nj_graph(D[t])
            geo0=geo(g,k)
            configs=[]
            if index!=2:
                co,num,avail=collapse(g,sk.post,w[t])
                geo1=geo(co,k) if num else geo0
                wc=gls(geo1[0][:k])
            if index==0:
                wt=gls(geo0[0][:k])
                configs=[('replay',g,geo0,x.height,U),('offsets_only',g,geo0,y.height,U),
                         ('gls',g,geo0,x.height,wt),('collapse',co,geo1,x.height,U),
                         ('collapse_gls',co,geo1,x.height,wc),('node_only',g,geo0,x.height,U)]
                if j==SKEW:configs.append(('true_groups',g,geo0,x.height,1./(3*np.bincount(lab)[lab])))
            elif index==1:
                configs=[('online_mle',g,geo0,y.height,U),('online_collapse_gls',co,geo1,y.height,wc)]
            else:
                configs=[('expected',g,geo0,x.height,U)]
            for a,graph,gm,offset,wt in configs:
                if a in ('expected','replay','online_mle','offsets_only'):
                    split=prior.best_split(graph,offset,rr[a])
                else:
                    split=weighted_root(graph,gm,offset,wt,rr[a],nodes=a=='node_only')
                prob,h=draw_prob(graph,split,sk.post,offset)
                totals[a]+=prob
                info=positions(graph,gm,split,k,lab)
                extra=dict(h=h,collapsed=(num if 'collapse' in a else 0),nj_edges=max(k-3,0),
                       mean_offset=np.mean(offset),mean_dist=np.mean(D[t][ix,jx]))
                if j==SKEW:
                    extra.update(majority_w=wt[lab==0].sum(),dom_height=np.mean(np.array(offset)[lab==0]),
                         first_w=wt[lab==1].sum(),second_w=wt[lab==2].sum())
                if b>=3:
                    # record draw/site events with one isolated founder vs every other founder
                    u,v,l,r=split
                    side=gm[0][u]+l<gm[0][v]+r
                    outs=[]
                    if min(l,r)>ROOT_EPS:
                        for flag in (side,~side):
                            t1=set().union(*(z for z,ok in zip(groups,flag) if ok))
                            t2=set().union(*(z for z,ok in zip(groups,flag) if not ok))
                            if len(t1)==1 and t1.isdisjoint(t2):outs+=list(t1)
                    use=rt[outs].any(axis=0)&(rt.sum(axis=0)==1) if outs else np.zeros(M,bool)
                    ps=prob[use]
                    extra.update(out_n=use.sum(),out_conf=ps.max(axis=1).sum(),
                                 out_correct=(base.calls(ps,ties[use])==root[use]).sum(),
                                 out_true=prob[np.arange(M)[use],root[use]].sum())
                plots.append(dict(arm=a,draw=t,**info,**extra))
    names=[a for a in plots[0] if a not in ('arm','draw')]
    cols=np.array([[v[z] for z in names] for v in plots])
    assert np.all(np.isfinite(cols))
    out=np.stack([totals[a]/B for a in options])
    calls=np.stack([base.calls(z,ties) for z in out])
    np.testing.assert_allclose(out.sum(axis=-1),1.,atol=1.e-12)
    np.savez(PILOT/f'structure_{j}_{i}.npz',names=options,pred=calls,correct=calls==root,
             conf=out.max(axis=-1),truth=root,root_diffs=rt.sum(axis=0),dominant=rt[0],
             oracle_cost=1-oracle[np.arange(M),calls],oracle_max=oracle.max(axis=1),
             draw_arms=[v['arm'] for v in plots],fields=names,stats=cols,groups=k)
    return name,i

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=7)
    ap.add_argument('--trials',type=int,default=TRIALS)
    a=ap.parse_args()
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        todo=[(j,i) for j in [3,1,2,0,5,6,4] for i in range(a.trials)]
        for name,i in ex.map(calculate,todo):
            if i+1==a.trials:print(name,i+1,round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':main()
