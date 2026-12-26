"""Point estimates, paired intervals and selective test results."""
import argparse
from pathlib import Path
import csv
import numpy as np
from scipy.special import betaincinv
from paired import M,base
from simulate import ALPHAS,GRID,DELTA
from evaluate import pc,diagnostics,bounds

def cp(wrong,calls,delta=DELTA):
    w=np.asarray(wrong,dtype=int)
    n=np.asarray(calls,dtype=int)
    return np.where(n==0,np.nan,np.where(n==w,1.,betaincinv(w+1,n-w,1-delta)))


def point_data(folder,case,n):
    z=[]
    for r in range(n):
        with np.load(folder/f'{case}_{r}.npz') as f:
            z.append(dict(f))
    return {k:np.stack([v[k] for v in z]) for k in z[0]}


def point_report(args,weights):
    ref_path=Path(__file__).parent/'reference'/'point_scores.csv'
    reference={(x['case'],x['method']):x for x in csv.DictReader(ref_path.open())}
    output,paired,bins,trial_score,checks,heights=[],[],[],[],[],[]
    for case,*_ in base.SCENARIOS:
        data=point_data(args.cache,case,args.trials)
        methods={}
        for i,method in enumerate(('expected','mle','mle_clock','oracle')):
            if method=='mle_clock' and case!='skew95':
                continue
            out,boot=diagnostics(case,method,data['prob'][:,i],data['calls'][:,i],
                                 data['truth'],data['prob'][:,-1],weights,trial_score,bins)
            out['wrong']=int((data['calls'][:,i]!=data['truth']).sum())
            if method in ('expected','oracle') and args.trials==128:
                old=reference[case,'shared_soft' if method=='expected' else method]
                for key in ('error_pct','ece_pp','signed_pp','aurc_pct','brier','log_loss'):
                    assert abs(float(old[key])-out[key])<1.e-8,(case,method,key)
            methods[method]=out,boot
            output.append(out)
        for method in ('mle','mle_clock'):
            if method not in methods:continue
            a,ba=methods[method]
            b,bb=methods['expected']
            for k in ba:
                lo,hi=bounds(ba[k]-bb[k])
                paired.append(dict(case=case,method=method,metric=k,new_minus_expected=a[k]-b[k],
                                   lo=lo,hi=hi))
        stats=data['steps'][:,:,5:].reshape(-1,6)
        acc=stats.sum(axis=0)
        checks.append(dict(case=case,close_merges=data['merges'][:,1].sum(),cap_merges=data['merges'][:,0].sum(),
                          fits=int(acc[0]),saturated=int(acc[1]),zero_length=int(acc[2]),flat=int(acc[3]),
                          over_eight=int(acc[4]),max_steps=int(stats[:,5].max())))
        if case=='skew95':
            for k in range(data['steps'].shape[1]):
                rows=data['steps'][:,k]
                for tag,mask in [('all',rows[:,1]>0),('one',rows[:,1]==1),('several',rows[:,1]>1)]:
                    if not mask.any(): continue
                    r=rows[mask]
                    heights.append(dict(arrival=int(r[0,0]),observed_founders=tag,streams=len(r),
                                        fitted_h=r[:,2].mean(),mean_deficit=r[:,3].mean(),
                                        target_h=r[:,4].mean(),positive_deficit=int((r[:,3]>1.e-12).sum())))
    for title,rows in (('point_scores',output),('point_trials',trial_score),('paired_changes',paired),
                       ('solver_checks',checks),('bins',bins),('clock',heights)):
        base.save_rows(args.out/(title+'.csv'),rows)


def get_tau(summary,alpha,d):
    n,wrong=summary
    upper=cp(wrong,n,d)
    ok=np.flatnonzero((n>0)&(upper<=alpha))
    if not len(ok):
        return None,0,0,''
    i=ok[0]
    return float(GRID[i]),int(n[i]),int(wrong[i]),100*upper[i]


def selective_report(args,w):
    choices,final,timeline,independent,trial_score,grid=[],[],[],[],[],[]
    future=np.stack([np.load(args.sim/f'test_{i}.npy') for i in range(args.tests)])
    for j,(case,*_) in enumerate(base.SCENARIOS):
        data=point_data(args.cache,case,args.trials)
        for t in range(data['steps'].shape[1]):
            n=int(data['steps'][0,t,0])
            end=t==data['steps'].shape[1]-1
            counts=[]
            for r in range(args.trees):
                with np.load(args.sim/f'{case}_{r}_{n}.npz') as sim:
                    counts.append(sim['counts'].sum(axis=0))
            z=np.stack(counts).sum(axis=0)
            for a in range(z.shape[0]):
                clock=bool(a)
                arm='clock' if clock else 'raw'
                score=data['confidence'][:,t,a]
                bad=data['decision'][:,t,a]!=data['truth']
                hist=z[a].astype(int)
                assert np.all(np.diff(hist,axis=1)<=0) and np.all(hist[0]>=hist[1])
                if end:
                    for threshold,num,mis,u in zip(GRID,hist[0],hist[1],cp(hist[1],hist[0])):
                        grid.append(dict(case=case,arm=arm,threshold=threshold,sim_calls=num,
                                         sim_wrong=mis,upper_pct=100*u if num else ''))
                for alpha in ALPHAS:
                    for protocol in ('pooled','adjusted_scan','fixed'):
                        if protocol=='fixed':
                            tau=1-alpha
                            num,mis,upper='','',''
                        else:
                            d=DELTA if protocol=='pooled' else DELTA/len(GRID)
                            tau,num,mis,upper=get_tau(hist,alpha,d)
                        accept=score>=tau if tau is not None else np.zeros_like(score,dtype=bool)
                        taken=accept.sum(axis=1)
                        err=(accept&bad).sum(axis=1)
                        nt,ne=int(taken.sum()),int(err.sum())
                        den=w@taken
                        simrisk=np.divide(100*(w@err),den,out=np.full(len(den),np.nan),where=den>0)
                        lo,hi=bounds(simrisk)
                        row=dict(case=case,n=n,arm=arm,target_pct=alpha*100,protocol=protocol,
                                 threshold=tau if tau is not None else '',sim_calls=num,sim_wrong=mis,
                                 sim_upper_pct=upper,accepted=nt,errors=ne,coverage_pct=pc(nt,bad.size),
                                 risk_pct=pc(ne,nt),risk_lo=lo,risk_hi=hi,
                                 active_trials=int((taken>0).sum()))
                        if case=='skew95':
                            timeline.append(row)
                        if not end: continue
                        final.append(row)
                        for r in range(args.trials):
                            trial_score.append(dict(case=case,arm=arm,target_pct=alpha*100,protocol=protocol,
                                                    trial=r,calls=taken[r],wrong=err[r]))
                        if protocol!='pooled' or (case=='skew95' and not clock):continue
                        test=future[(future[:,:,0]==j)&(future[:,:,1]==a)]
                        assert len(test)==args.tests
                        allowed=test[:,2]>=tau if tau is not None else np.zeros(len(test),dtype=bool)
                        nv=int(allowed.sum())
                        ev=int(test[allowed,3].sum())
                        u1=float(cp(ev,nv)) if nv else None
                        u2=float(cp(ev,nv,DELTA/14)) if nv else None
                        independent.append(dict(case=case,arm=arm,target_pct=alpha*100,threshold=tau if tau is not None else '',
                                streams=args.tests,accepted=nv,wrong=ev,coverage_pct=pc(nv,args.tests),
                                error_pct=pc(ev,nv),cp95_pct=u1*100 if nv else '',
                                simultaneous95_pct=u2*100 if nv else '',
                                pointwise_pass=int(u1<=alpha) if nv else '',
                                simultaneous_pass=int(u2<=alpha) if nv else ''))
    for title,rows in (('selective',final),('skew_timeline',timeline),('fresh_test',independent),
                       ('decision_trials',trial_score),('threshold_grid',grid)):
        base.save_rows(args.out/(title+'.csv'),rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trials',type=int,default=128)
    ap.add_argument('--trees',type=int,default=16)
    ap.add_argument('--tests',type=int,default=1024)
    ap.add_argument('--cache',type=Path,default=Path('paired'))
    ap.add_argument('--sim',type=Path,default=Path('simulation'))
    ap.add_argument('--out',type=Path,default=Path('results'))
    ap.add_argument('--part',choices=['all','point','selective'],default='all')
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    w=np.random.default_rng(27831).multinomial(args.trials,np.full(args.trials,1/args.trials),size=5000).astype(float)
    if args.part!='selective':point_report(args,w)
    if args.part!='point':selective_report(args,w)


if __name__=='__main__':
    main()
