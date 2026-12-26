"""Fixed-sequence learn-then-test using one bounded observation per stream."""
from rank import *

def log_value(err,n,alpha,bound):
    # null is E[err - alpha*n] >= 0. each component has expectation at most 1
    assert (err>=0).all() and (err<=n).all() and (n<=bound).all()
    z=(err-alpha*n)/bound
    l=np.log1p(-np.asarray(BETS)[:,None]*z[None,:]/(1-alpha)).sum(axis=1)
    return np.logaddexp.reduce(l)-np.log(len(BETS))

def grid(score):
    ordered=np.sort(score.ravel())[::-1]
    return [float(ordered[int(round(len(ordered)*q))-1]) if q<1 else 0. for q in GRID]

def order_arrays(d):
    s=d['mean']
    idx=np.argsort(-s,axis=1,kind='stable')
    out=dict(score=np.take_along_axis(s,idx,axis=1))
    for key in ('bad','risk'):
        val=np.take_along_axis(d[key],idx,axis=1)
        out[key]=np.pad(val.cumsum(axis=1),[(0,0),(1,0)])
    return out

def policies(fam,threshold):
    if fam=='quota':return [(t/M,0.,t) for t in QUOTA]
    return [(q,v,3 if fam=='cap3' else M) for q,v in zip(GRID,threshold) if fam!='broad' or q>=.5]

def counts(d,t,bound):
    calls=(d['score']>=t).sum(axis=1) if t>0 else np.full(len(d['score']),M)
    calls=np.minimum(calls,bound)
    return calls,d['bad'][np.arange(len(calls)),calls],d['risk'][np.arange(len(calls)),calls]

def metrics(prefix,d,t,bound):
    n,e,r=counts(d,t,bound)
    n0=int(n.sum())
    return {prefix+'streams':len(n),prefix+'calls':n0,prefix+'active':np.count_nonzero(n),
         prefix+'errors':int(e.sum()),prefix+'coverage_pct':100*n.mean()/M,
         prefix+'empirical_pct':100*e.sum()/n0 if n0 else '',prefix+'oracle_pct':100*r.sum()/n0 if n0 else ''}

def ltt():
    paths=[]
    results=[]
    detail=[]
    joint=len(ALPHA)*len(FAMILIES)*2
    for j in [DEEP,SKEW]:
        label=case_name(j)
        g=grid(pilot_data(j,8)['mean'])
        cal=order_arrays(load_split(CAL,j,['mean','bad','risk']))
        test=order_arrays(load_split(TEST,j,['mean','bad','risk']))
        for fam in FAMILIES:
            policy=policies(fam,g)
            for idx,(q,t,bound) in enumerate(policy):
                n,e,r=counts(cal,t,bound)
                detail.append(dict(case=label,family=fam,step=idx+1,quantile_pct=100*q,threshold=t,
                           bound=bound,**metrics('cal_',cal,t,bound),**metrics('test_',test,t,bound)))
            for alpha in ALPHA:
                for scope,delta in [('single',.05),('all',.05/joint)]:
                    meta=dict(case=label,family=fam,target_pct=100*alpha,scope=scope,delta=delta)
                    last=None
                    for i,(q,t,bound) in enumerate(policy):
                        n,e,r=counts(cal,t,bound)
                        log_e=log_value(e,n,alpha,bound)
                        passed=bool(n.sum()>0 and log_e>=-np.log(delta))
                        paths.append(dict(**meta,step=i+1,quantile_pct=100*q,threshold=t,bound=bound,
                                         log_e=log_e,required_log_e=-np.log(delta),passed=int(passed),
                                         **metrics('cal_',cal,t,bound)))
                        if not passed:break
                        last=(i+1,q,t,bound,log_e)
                    if last is None:
                        results.append(dict(**meta,step=0,quantile_pct='',threshold='',bound='',log_e='',
                                       **metrics('test_',test,2.,M)))
                    else:
                        i,q,t,bound,log_e=last
                        results.append(dict(**meta,step=i,quantile_pct=100*q,threshold=t,bound=bound,
                                       log_e=log_e,**metrics('test_',test,t,bound)))
        del cal,test
    save('ltt_paths',paths)
    save('ltt_selected',results)
    save('policy_diagnostics',detail)

if __name__=='__main__':ltt()
