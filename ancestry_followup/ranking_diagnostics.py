"""Fixed-count rank diagnostics. The pilot and fresh sets never share streams."""
from rank import *
from confirm import fetch,HOLD

def rr(scores):
    # each stream gets one call before any gets a second. break rank ties by score.
    order=np.argsort(-scores,axis=1,kind='stable')
    loc=np.zeros_like(order)
    np.put_along_axis(loc,order,np.broadcast_to(np.arange(scores.shape[1]),order.shape),axis=1)
    return -loc+.5*scores

def candidates(d):
    choices=scores(d)
    return {**choices,'rank_per_stream':rr(d['mean']),
         'oracle_fixed':1.-d['risk'],'oracle':1.-d['best']}

def compare(d,tag):
    rows=[]
    ns,sites=d['mean'].shape
    for method,v in candidates(d).items():
        risk=d['best'] if method=='oracle' else d['risk']
        a,b=aurc(v,risk,d['bad'])
        for n in NC:
            k=round(n*ns/TRIALS)
            use=select(v,k)
            quota=use.sum(axis=1)
            rows.append(dict(dataset=tag,score=method,n=k,streams=ns,coverage_pct=100*k/(ns*sites),
                        oracle_risk_pct=100*risk[use].mean(),
                        empirical_pct='' if method=='oracle' else 100*d['bad'][use].mean(),
                        oracle_aurc_pct=a,empirical_aurc_pct='' if method=='oracle' else b,
                        streams_called=int(np.count_nonzero(quota)),max_per_stream=quota.max()))
    return rows

def sample_cut(score,cost,W):
    # exact top-n sums under repeated whole-stream sampling. duplicates may
    # straddle the cutoff, so take the correct number of copies of the final item.
    ids=np.argsort(-score.ravel(),kind='stable')
    nmax=max(NC)
    use=3*nmax
    while np.min(W[:,ids[:use]//M].sum(axis=1))<nmax:
        use*=2
    ids=ids[:use]
    risks=cost.ravel()[ids]
    out=np.zeros((len(W),len(NC)))
    for start in range(0,len(W),48):
        w=W[start:start+48,ids//M]
        cum=np.cumsum(w,axis=1,dtype=np.int32)
        val=np.cumsum(w*risks,axis=1)
        row=np.arange(len(w))
        for p,n in enumerate(NC):
            pos=np.argmax(cum>=n,axis=1)
            out[start:start+len(w),p]=100*(val[row,pos]-(cum[row,pos]-n)*risks[pos])/n
    return out

def paired(d):
    W=np.random.default_rng(270175).multinomial(TRIALS,np.full(TRIALS,1/TRIALS),size=2000).astype(np.int16)
    W=np.vstack((np.ones((1,TRIALS),dtype=np.int16),W))
    rows=[]
    for name,values in list(scores(d).items())+[('rank_per_stream',rr(d['mean'])),('mean_K16',None),('mean_K32',None)]:
        if values is None:
            z=pilot_data(DEEP,int(name[-2:]))
            values,cost=z['mean'],z['risk']
        else:cost=d['risk']
        sample=sample_cut(values,cost,W)
        if name=='mean':orig=sample
        for i,n in enumerate(NC):
            diff=sample[:,i]-orig[:,i]
            lo,hi=np.quantile(diff[1:],[.025,.975])
            rows.append(dict(method=name,top=n,risk_pct=sample[0,i],delta_vs_mean_pp=diff[0],low_pp=lo,high_pp=hi))
    save('paired_rank_changes',rows)

def main():
    d=pilot_data(DEEP,8)
    res=compare(d,'pilot')
    paired(d)
    fresh=fetch(HOLD,DEEP,['mean','sd','logmean','h','risk','best','bad'])
    res.extend(compare(fresh,'fresh'))
    save('rank_replication',res)

if __name__=='__main__':main()
