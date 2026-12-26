"""Summarize paired trials. All rates in the output are percentages."""
import argparse
import csv
from pathlib import Path
import numpy as np
from run import LEVELS, METHODS, base


def rate(a,b):
    return 100*float(a)/float(b) if b else ''


def score(case, method, confidence, misses, bins, curves):
    c = np.clip(confidence.ravel(),0.,1.)
    y = misses.ravel().astype(float)
    n = len(c)
    index = np.minimum(14, (c*15).astype(int))
    count = np.bincount(index,minlength=15)
    total = np.bincount(index,weights=c,minlength=15)
    wrong = np.bincount(index,weights=y,minlength=15)
    for i,(size,score_sum,bad) in enumerate(zip(count,total,wrong)):
        bins.append(dict(case=case,method=method,bin=i,lower=i/15,upper=(i+1)/15,sites=size,
                         confidence_pct=rate(score_sum,size),accuracy_pct=rate(size-bad,size)))
    ece = 100*np.abs(total-count+wrong).sum()/n
    # average the loss within each block of identical confidence before taking
    # prefix risks. this is the exact mean area over all tie permutations.
    _,group,reps = np.unique(-c,return_inverse=True,return_counts=True)
    risk = np.bincount(group,weights=y)/reps
    line = 100*np.cumsum(np.repeat(risk,reps))/np.arange(1,n+1)
    for k in sorted({1,*[max(1,round(n*i/100)) for i in range(1,101)]}):
        curves.append(dict(case=case,method=method,rank=k,coverage_pct=100*k/n,risk_pct=line[k-1]))
    return dict(case=case,method=method,sites=n,error_pct=100*y.mean(),mean_conf_pct=100*c.mean(),
                ece_pct=ece,aurc_pct=line.mean(),risk_at_50_pct=line[n//2-1],peak_conf_pct=100*c.max())


def statuses(accept, pred, truth, policy, threshold, case, method, trial_rows):
    # arrays have shape trial x checkpoint x site. a site's first threshold
    # crossing fixes its call in the lock policies. all other policies can revise.
    if policy.startswith('lock'):
        mask = np.maximum.accumulate(accept,axis=1)
        pos = accept.argmax(axis=1)[:,None,:]
        active = np.broadcast_to(np.take_along_axis(pred,pos,axis=1),pred.shape)
    else:
        mask,active = accept,pred
    wrong = mask & (active!=truth[:,None,:])
    previous,now = mask[:,:-1],mask[:,1:]
    switched = previous & now & (active[:,:-1]!=active[:,1:])
    withdrawn = previous & ~now
    calls = int(mask[:,-1].sum())
    misses = int(wrong[:,-1].sum())
    n = truth.size
    if threshold==.99:
        for r in range(len(mask)):
            trial_rows.append(dict(case=case,method=method,policy=policy,threshold=threshold,trial=r,
                                   calls=int(mask[r,-1].sum()),wrong=int(wrong[r,-1].sum()),
                                   ever_wrong=int(wrong[r].any(axis=0).sum()),
                                   revised=int(switched[r].sum()),withdrawn=int(withdrawn[r].sum())))
    # this is a descriptive threshold test, not a statistical certification
    result = 'no_calls' if not calls else ('met' if misses<=calls*(1-threshold)+1e-10 else 'missed')
    return dict(case=case,method=method,policy=policy,threshold=threshold,sites=n,calls=calls,
                wrong=misses,coverage_pct=rate(calls,n),error_pct=rate(misses,calls),
                result=result,exposed_trials=int(mask[:,-1].any(axis=1).sum()),
                ever_wrong=int(wrong.any(axis=1).sum()),wrong_site_checkpoints=int(wrong.sum()),
                site_checkpoints=int(mask.sum()),revisions=int(switched.sum()),
                withdrawals=int(withdrawn.sum()),restored=int((wrong.any(axis=1)&mask[:,-1]&~wrong[:,-1]).sum()))


def summarize(cache, out, trials):
    original = {(r['case'],int(r['trial'])): r for r in csv.DictReader(open(Path(__file__).with_name('original_stream.csv')))}
    calib, risks, curves, bins, gates, history, trials99 = [],[],[],[],[],[],[]
    for case,*_ in base.SCENARIOS:
        samples = []
        for r in range(trials):
            with np.load(cache/f'{case}_{r}.npz') as f:
                samples.append(dict(f))
        z = {k:np.stack([x[k] for x in samples]) for k in samples[0]}
        del samples
        truth,tab = z['truth'],z['table']
        gate = tab[:,:,3,None].astype(bool)
        pi = tab[:,:,4,None]
        for i in range(tab.shape[1]):
            seen = tab[:,i,5]
            yes = gate[:,i,0]
            gates.append(dict(case=case,arrival=int(tab[0,i,0]),trials=len(tab),pass_gate=int(yes.sum()),
                              seen_one=int((seen==1).sum()),seen_three_or_more=int((seen>=3).sum()),
                              passed_below_three=int((yes&(seen<3)).sum()),
                              blocked_three_or_more=int((~yes&(seen>=3)).sum()),
                              mean_discount=float(pi[:,i].mean())))
        for mi,method in enumerate((*METHODS,'oracle')):
            if method=='oracle':
                c = z['oracle_conf'][:,None,:]
                y = z['oracle_call'][:,None,:]
            else:
                c = z['conf'][:,:,mi,:]
                y = z['pred'][:,:,mi,:]
            bad = y != truth[:,None,:]
            calib.append(score(case,method,c[:,-1],bad[:,-1],bins,curves))
            if method!='oracle':
                # a defined all-site baseline for comparing rankings of early
                # locks: assign the final score to any site that never locked.
                accepted = c>=.99
                pos = np.where(accepted.any(axis=1),accepted.argmax(axis=1),c.shape[1]-1)[:,None,:]
                locked_c = np.take_along_axis(c,pos,axis=1)[:,0]
                locked_bad = np.take_along_axis(bad,pos,axis=1)[:,0]
                calib.append(score(case,method+'_first99',locked_c,locked_bad,bins,curves))
                soft = c*(1-pi) + pi/4
                if method=='midpoint':
                    for r in range(min(128,trials)):
                        old = original[case,r]
                        for k,val in [('commits',(locked_c[r]>=.99).sum()),
                                      ('wrong_commits',((locked_c[r]>=.99)&locked_bad[r]).sum()),
                                      ('forced_wrong',bad[r,-1].sum()),('final_commits',(c[r,-1]>=.99).sum()),
                                      ('final_wrong',((c[r,-1]>=.99)&bad[r,-1]).sum())]:
                            assert int(old[k])==val,(case,r,k,old[k],val)
            for threshold in LEVELS:
                checks = [('revise',c>=threshold)]
                if method!='oracle':
                    checks += [('lock',c>=threshold),
                               ('revise_gate',(c>=threshold)&gate),
                               ('revise_discount',soft>=threshold),
                               ('revise_both',(soft>=threshold)&gate),
                               ('lock_both',(soft>=threshold)&gate)]
                for policy,accept in checks:
                    risks.append(statuses(accept,y,truth,policy,threshold,case,method,trials99))
                    if method!='oracle' and threshold==.99 and not policy.startswith('lock'):
                        for i in range(accept.shape[1]):
                            active = accept[:,i]
                            cnt = int(active.sum())
                            misses = int((bad[:,i]&active).sum())
                            history.append(dict(case=case,method=method,policy=policy,threshold=threshold,
                                                arrival=int(tab[0,i,0]),calls=cnt,wrong=misses,
                                                coverage_pct=rate(cnt,truth.size),error_pct=rate(misses,cnt)))
        print('verified baseline and measured',case,flush=True)
    for name,rows in [('calibration',calib),('selective',risks),('curves',curves),('bins',bins),
                      ('gate',gates),('history99',history),('trials99',trials99)]:
        base.save_rows(out/(name+'.csv'),rows)


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trials',type=int,default=128)
    ap.add_argument('--tmp',type=Path,default=Path('cache'))
    ap.add_argument('--out',type=Path,default=Path('results'))
    args = ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    summarize(args.tmp,args.out,args.trials)
