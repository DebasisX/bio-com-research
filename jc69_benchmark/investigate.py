"""Localize changes in the 95% case, using latent labels only after scoring."""
import argparse
from pathlib import Path
from collections import Counter
from math import comb
import numpy as np
from paired import K,M,S,base,prior,data_for,Recorded
from score import point_data

def members(tree):
    if isinstance(tree,int):
        return [tree]
    return [i for child,_ in tree for i in members(child)]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trials',type=int,default=128)
    ap.add_argument('--cache',type=Path,default=Path('paired'))
    ap.add_argument('--out',type=Path,default=Path('results'))
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    j=[s[0] for s in base.SCENARIOS].index('skew95')
    d=point_data(args.cache,'skew95',args.trials)
    y=d['truth']
    old,new,clock,oracle=d['calls'].transpose((1,0,2))
    dominant=[]
    keep=[]
    for r in range(args.trials):
        truth,x,_,_,groups,_,_=data_for(j,r)
        assert np.array_equal(truth,y[r])
        rng=prior.pilot.Trace([S,r,j])
        rng.integers(0,4,M,dtype=np.uint8)
        change=rng.integers(1,4,M,dtype=np.uint8)
        founder=(truth+change*(rng.random(M)<.01))%4
        dominant.append(founder)
        sk=Recorded(K,M,.01)
        for tip in x:sk.insert(tip)
        sets=[]
        for t in sk.trees:
            sets.append(np.bincount(groups[members(t)],minlength=3))
        assert np.all(np.sum(sets,axis=0)==[95,2,3])
        mask=old[r]!=new[r]
        keep.append(dict(trial=r,k=len(sets),switches=mask.sum(),
                    switched_to_dominant=(mask&(new[r]==founder)).sum(),
                    expected_wrong=(old[r]!=truth).sum(),mle_wrong=(new[r]!=truth).sum(),
                    oracle_wrong=(oracle[r]!=truth).sum(),
                    dominant_only=sum(q[0]==q.sum() for q in sets),
                    minority_merged=any(q[1]>0 and q[2]>0 for q in sets),
                    mixed_with_dominant=any(q[0]>0 and q[0]<q.sum() for q in sets),
                    centroid_counts=' '.join('/'.join(map(str,v)) for v in sets)))
    base.save_rows(args.out/'skew_groups.csv',keep)
    dominant=np.stack(dominant)
    m=dominant!=y
    results=[]
    for label,mask in [('all',np.ones_like(m)),('dominant_changed',m),('dominant_unchanged',~m)]:
        ok=mask&(old!=new)
        results.append(dict(group=label,sites=mask.sum(),switched=ok.sum(),
                    streams_with_switch=ok.any(axis=1).sum(),new_dominant=(ok&(new==dominant)).sum(),
                    lost=(ok&(old==y)&(new!=y)).sum(),gained=(ok&(old!=y)&(new==y)).sum(),
                    expected_wrong=(mask&(old!=y)).sum(),mle_wrong=(mask&(new!=y)).sum(),
                    clock_wrong=(mask&(clock!=y)).sum(),oracle_wrong=(mask&(oracle!=y)).sum()))
    base.save_rows(args.out/'skew_changes.csv',results)
    print('single-founder probability after eight draws',comb(95,8)/comb(100,8))
    print('individual changes',results[0])
    print('number of centroids / minority merged / dominant mixed / changed')
    print(Counter((row['k'],row['minority_merged'],row['mixed_with_dominant'],row['switches']>0) for row in keep))

if __name__=='__main__':
    main()
