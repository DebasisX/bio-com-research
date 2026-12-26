"""Independent small numerical checks, confirmation from CSVs and optional full comparison."""
import argparse
import csv
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp
from structure import *
from confirm import BUDGETS,LEVEL,SIZES
from sample import make_one

def direct(graph,posts,a,b,d):
    # dense matrix product with no message normalization
    def val(i,parent):
        if i<len(posts):return posts[i]
        ans=1.
        for j,h in graph[i].items():
            if j!=parent:ans=ans*(val(j,i)@P(h))
        return ans
    def P(t):
        l=math.exp(-max(t,1.e-10))
        return np.eye(4)*l+(1-l)/4
    return np.log((val(a,b)*(val(b,a)@P(d))).sum(axis=1)/4)

def check_tree():
    rng=np.random.default_rng(999)
    tested=losses=0
    for j in (DEEP,SKEW,CASES['balanced3']):
        root,tips,oracle,ties,_,noise,w=old.data_for(j,0)
        sk=sketch(old.Recorded,8,j,tips,noise)
        k=len(sk.post)
        mat,_=old.lambdas(sk,w[:4])
        for t,dist in enumerate(mat):
            g=base.nj_graph(dist)
            edges,z=side_products(g,sk.post)
            for (a,b),vec in zip(edges,z):
                l=direct(g,sk.post,a,b,.06)-direct(g,sk.post,a,b,.35)
                ll=np.log1p(np.exp(-.06)*vec)-np.log1p(np.exp(-.35)*vec)
                np.testing.assert_allclose(l,ll,rtol=0.,atol=1.e-11)
                tested+=1
            for h in [g,collapse(g,sk.post,w[t])[0]]:
                geom=geo(h,k)
                d=geom[0]
                for i in h:
                    stack=[(i,-1,0.)]
                    while stack:
                        a,b,x=stack.pop()
                        if a<k:assert abs(d[i,a]-x)<1.e-11
                        stack.extend((c,a,x+e) for c,e in h[a].items() if c!=b)
                for weights in [np.ones(k)/k,gls(d[:k])]:
                    def loss(a,b,x,y):
                        v=np.minimum(d[a]+x,d[b]+y)+sk.height
                        return weights@((v-weights@v)**2)
                    sol=weighted_root(h,geom,sk.height,weights,rng)
                    low=np.inf
                    for a,b,e in geom[1]:
                        def obj(x):return loss(a,b,x,e-x)
                        low=min(low,obj(0.),obj(e),minimize_scalar(obj,bounds=(0.,e),method='bounded',
                                               options={'xatol':1.e-14}).fun)
                    assert abs(loss(*sol)-low)<2.e-10
                    losses+=1
            before=prior.best_split(g,sk.height,rng)
            z=draw_prob(g,before,sk.post,sk.height)[0]
            np.testing.assert_allclose(z.sum(axis=1),1.,rtol=0.,atol=1.e-12)
    print(tested,'direct edge likelihood contrasts and',losses,'clock optima passed')

def read(name):
    with open(OUT/(name+'.csv')) as f:return list(csv.DictReader(f))

def check_streams():
    # independent check using frequencies of observed error counts, no cache required
    data=read('confirm_errors')
    paths=read('confirm_paths')
    results=read('confirm_selected')
    assert len(results)==4
    checked=0
    for row in results:
        name=row['case']
        j=CASES[name]
        a=float(row['target_pct'])/100.
        paths0=[r for r in paths if (r['case'],r['target_pct'])==(name,row['target_pct'])]
        cal=[[int(x[f'errors_step_{i+1}']) for i in range(12)] for x in data if x['case']==name and x['split']=='cal']
        test=[[int(x[f'errors_step_{i+1}']) for i in range(12)] for x in data if x['case']==name and x['split']=='test']
        assert (len(cal),len(test))==SIZES[j]
        last=-1
        for i,r in enumerate(paths0):
            q=BUDGETS[j][i]
            assert int(r['quota'])==q
            err=np.asarray(cal)[:,i]
            count=np.bincount(err,minlength=q+1)
            factors=1+np.outer(np.asarray(BETS),(a-np.arange(q+1)/q)/(1-a))
            ev=logsumexp(np.log(factors)@count)-math.log(len(BETS))
            assert abs(ev-float(r['log_e']))<2.e-9
            assert err.sum()==int(r['cal_errors'])
            ok=ev>=math.log(1./LEVEL)
            assert ok==bool(int(r['passed']))
            checked+=1
            if ok:last=i
            else:assert i==len(paths0)-1
        if len(paths0)<len(BUDGETS[j]):assert paths0[-1]['passed']=='0'
        q=BUDGETS[j][last] if last>=0 else 0
        assert int(row['quota'])==q and int(row['hold_calls'])==len(test)*q
        errors=sum(x[last] for x in test) if last>=0 else 0
        assert errors==int(row['hold_errors'])
    assert len(paths)==checked
    print(checked,'ordered decisions and the four selected quotas verified from',len(data),'stream rows')
    p=.21
    channel=np.full((4,4),p/3)
    np.fill_diagonal(channel,1-p)
    prob=np.einsum('ij,ik->ijk',channel,channel)
    posterior=prob/prob.sum(axis=0,keepdims=True)
    assert abs((1-posterior.max())-(p*p/3)/((1-p)**2+p*p/3))<1.e-14
    print('minimum possible error given both first symbols',1-posterior.max())

def check_pilot():
    for j in [DEEP,SKEW]:
        ref=next(x for x in read('structure_trials') if x['case']==case_name(j) and x['arm']=='replay' and x['stream']=='0')
        row=make_one(S,j,0,8)
        assert row['bad'].sum()==int(ref['wrong'])
        np.testing.assert_allclose(100*row['risk'].mean(),float(ref['oracle_risk_pct']),atol=1.e-10)
    print('two original streams reproduced')

def archived(directory):
    count=0
    worst=0.
    for j in range(len(CASES)):
        name=case_name(j)
        for i in range(TRIALS):
            with np.load(directory/f'{name}_{i}.npz') as old_data,np.load(PILOT/f'structure_{j}_{i}.npz') as new:
                ix=[list(new['names']).index(tag) for tag in ('expected','replay')]
                np.testing.assert_array_equal(old_data['truth'],new['truth'])
                np.testing.assert_array_equal(old_data['calls'][:2],new['pred'][ix])
                diff=np.max(np.abs(old_data['prob'][:2].max(axis=2)-new['conf'][ix]))
                worst=max(worst,diff)
                count+=2*M
    assert worst<2.e-12
    print('verified',count,'archived choices, max confidence difference',worst)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--archived',type=Path)
    args=ap.parse_args()
    check_streams()
    check_tree()
    check_pilot()
    if args.archived is not None:archived(args.archived)
