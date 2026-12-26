"""Descriptive oracle frontier on held-out streams. This does not reselect any policy."""
import csv
from confirm import *
from ranking_diagnostics import rr

def main():
    d=fetch(HOLD,DEEP,['mean','risk','best','bad'])
    methods={'mean':d['mean'],'rank_per_stream':rr(d['mean']),'oracle':1.-d['best']}
    rows=[]
    n=len(d['mean'])
    for name,score in methods.items():
        idx=np.argsort(-score.ravel(),kind='stable')
        costs=d['best'] if name=='oracle' else d['risk']
        risk=costs.ravel()[idx].cumsum()
        obs=d['bad'].ravel()[idx].cumsum()
        cuts=np.rint(np.arange(.1,50.01,.1)*n).astype(int)
        for c in sorted(set(cuts.tolist()+[10128,68080])):
            rows.append(dict(policy=name,calls=c,coverage_pct=100*c/(M*n),
                       oracle_risk_pct=risk[c-1]*100/c,
                       empirical_pct=obs[c-1]*100/c if name!='oracle' else ''))
    save('frontier',rows)
    info=[]
    d=fetch(HOLD,DEEP)
    ix=np.argsort(-d['mean'],axis=1,kind='stable')[:,:16]
    err=np.take_along_axis(d['bad'],ix,axis=1).sum(axis=1)
    for x,k in enumerate(np.bincount(err)):
        info.append(dict(errors_out_of_16=x,streams=k))
    save('quota_distribution',info)

if __name__=='__main__':main()
