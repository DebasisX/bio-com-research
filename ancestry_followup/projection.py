"""Counterfactual on skew95 only. The path controls use hidden labels and are diagnostic."""
from concurrent.futures import ProcessPoolExecutor
import argparse
from structure import *

def nearest_point(g,geometry,split,minor):
    # when the root is strictly off the path, the projection is a tree vertex
    a,b,x,y=split
    i,j=minor
    d=geometry[0]
    dr=np.minimum(d[a]+x,d[b]+y)
    offset=(dr[i]+dr[j]-d[i,j])/2
    if offset<=ROOT_EPS:return split
    target=dr[[i,j]]-offset
    v=min(g,key=lambda u:np.abs(d[u,[i,j]]-target).sum())
    np.testing.assert_allclose(d[v,[i,j]],target,atol=1.e-10)
    u=next(iter(g[v]))
    return v,u,0.,g[v][u]

def run(i):
    j=SKEW
    root,tips,oracle,ties,labels,noise,w=old.data_for(j,i)
    sk=sketch(old.Recorded,8,j,tips,noise)
    lab=np.array([labels[leaf_indices(t)[0]] for t in sk.trees])
    k=len(lab)
    minor=np.flatnonzero(lab!=0)
    f,_=founder_states(j,i,root)
    with np.load(PILOT/f'structure_{j}_{i}.npz') as ref:
        names=list(ref['names'])
        prev=ref['pred'][names.index('expected')]
        replay=ref['pred'][names.index('replay')]
    switched=prev!=replay
    mat,_=old.lambdas(sk,w)
    rr=np.random.default_rng(seed_for(S,j,i,len(tips)))
    nr=np.random.default_rng(seed_for(S,j,i,len(tips)))
    sums=np.zeros((4,M,4))
    info=[]
    for t,d in enumerate(mat):
        g,s=old.graph_root(sk,d,rr)
        geo0=geo(g,k)
        pos=positions(g,geo0,s,k,lab)
        proj=nearest_point(g,geo0,s,minor)
        orig,h=draw_prob(g,s,sk.post,sk.height)
        fixed,_=draw_prob(g,proj,sk.post,sk.height)
        co,_,_=collapse(g,sk.post,w[t])
        cs=weighted_root(co,geo(co,k),sk.height,np.ones(k)/k,nr,nodes=True)
        no,_=draw_prob(co,cs,sk.post,sk.height)
        sums[0]+=orig
        sums[1]+=fixed if pos['crown'] else orig
        sums[2]+=fixed
        sums[3]+=no
        if switched.any():
            indices=np.flatnonzero(switched)
            kind='crown' if pos['crown'] else 'stem' if pos['stem'] else 'minor_path'
            info.append(dict(stream=i,draw=t,position=kind,sites=len(indices),
                      offset=pos['minor_gap'],p_root=orig[indices,root[indices]].sum(),
                      p_dom=orig[indices,f[0,indices]].sum(),p_root_proj=fixed[indices,root[indices]].sum()))
    assert np.array_equal(base.calls(sums[0]/B,ties),replay)
    stats=[]
    for tag,z in zip(['replay','project_crown_draws','project_all_draws','collapse_node'],sums/B):
        choice=base.calls(z,ties)
        bad=choice!=root
        stats.append(dict(stream=i,arm=tag,wrong=bad.sum(),rescued=(switched&~bad).sum(),
                 extra=(bad&(replay==root)).sum(),expected_errors=(1.-oracle[np.arange(M),choice]).sum(),
                 confidence=z.max(axis=1).mean()))
    return stats,info

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=6)
    args=p.parse_args()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:r=list(pool.map(run,range(TRIALS)))
    rows=[row for parts in r for row in parts[0]]
    events=[row for parts in r for row in parts[1]]
    save('projection_trials',rows)
    save('switch_draws',events)
    results=[]
    for tag in dict.fromkeys(z['arm'] for z in rows):
        a=[z for z in rows if z['arm']==tag]
        results.append(dict(arm=tag,wrong=sum(y['wrong'] for y in a),rescued_73=sum(y['rescued'] for y in a),
                     extra_losses=sum(y['extra'] for y in a),expected_errors=sum(y['expected_errors'] for y in a),
                     signed_pp=100*np.mean([y['confidence']+y['wrong']/M-1 for y in a])))
    save('projection',results)
    fractions=[]
    for tag in ('crown','stem','minor_path'):
        a=[z for z in events if z['position']==tag]
        n=sum(row['sites'] for row in a)
        fractions.append(dict(position=tag,draws=len(a),site_draws=n,
                          **{p:sum(y[p] for y in a)/n for p in ('p_root','p_dom','p_root_proj')}))
    save('switch_by_position',fractions)

if __name__=='__main__':main()
