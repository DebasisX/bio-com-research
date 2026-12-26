"""Produce site-pooled summaries and paired whole-trial intervals."""
import argparse
import csv
from pathlib import Path
import numpy as np
from experiment import ARMS, M, STRESS, base, pilot

LEVELS = (.95,.99,.999)
PREVIOUS = {'midpoint':'midpoint','root16base':'root','bin16':'bootstrap',
            'both16':'both','oracle':'oracle'}


def pc(n,d):
    return 100*float(n)/float(d) if d else ''


def bounds(v):
    valid = v[np.isfinite(v)]
    if not len(valid):
        return '', ''
    return tuple(np.percentile(valid,[2.5,97.5]))


def aurc(conf,bad):
    _,idx,n = np.unique(-conf.ravel(),return_inverse=True,return_counts=True)
    risk = np.bincount(idx,weights=bad.ravel())/n
    prefix = 100*np.cumsum(np.repeat(risk,n))/np.arange(1,bad.size+1)
    return prefix.mean()


def diagnostics(case, name, z, pred, labels, oracle, weights, pertrial, bins):
    n,m = labels.shape
    conf = np.clip(z.max(axis=2),0.,1.)
    bad = pred!=labels
    actual = base.EYE[labels]
    sq = ((z-actual)**2).sum(axis=2)
    # no supplementary clipping other than guarding against a numerical zero
    lz = np.log(np.maximum(z,1e-300))
    loss = -(actual*lz).sum(axis=2)
    kl = (oracle*(np.log(np.maximum(oracle,1e-300))-lz)).sum(axis=2)
    group = np.clip((15*conf).astype(int),0,14)
    size = np.stack([np.bincount(g,minlength=15) for g in group])
    acc = np.stack([np.bincount(g,weights=~b,minlength=15) for g,b in zip(group,bad)])
    mass = np.stack([np.bincount(g,weights=c,minlength=15) for g,c in zip(group,conf)])
    gap = mass-acc
    for i in range(15):
        count = int(size[:,i].sum())
        bins.append(dict(case=case,method=name,lower=i/15,upper=(i+1)/15,sites=count,
                         accuracy_pct=pc(acc[:,i].sum(),count),confidence_pct=pc(mass[:,i].sum(),count)))
    first = bad.mean(axis=1)*100
    signed = (conf.mean(axis=1)-1)*100 + first
    metrics = dict(error_pct=first,signed_pp=signed,brier=sq.mean(axis=1),
                   log_loss=loss.mean(axis=1),oracle_kl=kl.mean(axis=1))
    for r in range(n):
        pertrial.append(dict(case=case,method=name,trial=r,**{k:v[r] for k,v in metrics.items()}))
    # sum first, then take absolute gaps for pooled and trial-resampled ece
    ece = np.abs(gap.sum(axis=0)).sum()*100/(n*m)
    out = dict(case=case,method=name,sites=n*m,error_pct=first.mean(),ece_pp=ece,
               signed_pp=signed.mean(),confidence_pct=conf.mean()*100,brier=sq.mean(),
               log_loss=loss.mean(),oracle_kl=kl.mean(),aurc_pct=aurc(conf,bad))
    boot = {k:(weights@v)/n for k,v in metrics.items()}
    boot['ece_pp'] = np.abs(weights @ gap).sum(axis=1)*100/(n*m)
    return out,boot


def selective(case,method,score,bad,support,threshold,w,rows,trial_rows):
    accept = score>=threshold
    count = accept.sum(axis=1)
    wrong = (accept & bad).sum(axis=1)
    below = (accept & (support < threshold-1.e-12)).sum(axis=1)
    trials,m = bad.shape
    calls = int(count.sum())
    misses = int(wrong.sum())
    numer,den = w@wrong,w@count
    lo,hi = bounds(np.divide(numer*100,den,out=np.full(len(den),np.nan),where=den>0))
    outcome = 'no_calls' if not calls else ('met' if misses <= (1-threshold)*calls+1.e-8 else 'missed')
    rows.append(dict(case=case,score=method,threshold=threshold,calls=calls,wrong=misses,
                     coverage_pct=pc(calls,trials*m),risk_pct=pc(misses,calls),
                     empirical_result=outcome,nonempty_trials=int((count>0).sum()),
                     risk_low_pct=lo,risk_high_pct=hi,no_call_resamples=int((den==0).sum()),
                     conditional_risk_pct=pc((1-support[accept]).sum(),calls),
                     oracle_below_threshold=int(below.sum()),
                     above_oracle_all_pct=100*(score>support+1.e-12).mean(),
                     peak_score_pct=100*score.max()))
    for j in range(trials):
        trial_rows.append(dict(case=case,trial=j,score=method,threshold=threshold,
                               calls=count[j],wrong=wrong[j],oracle_below_threshold=below[j]))


def study(cache, dest, trials):
    reference = {(r['case'],r['method']):r for r in csv.DictReader(
        open(Path(__file__).parent/'reference/previous.csv'))}
    rng = np.random.default_rng(49255)
    samples = rng.multinomial(trials,np.full(trials,1/trials),size=5000).astype(float)
    metrics,paired,bins,trial_score,risks,risk_trials,history,mass,stability = ([] for _ in range(9))
    violations = []
    for case,*_ in base.SCENARIOS:
        entries = []
        for r in range(trials):
            with np.load(cache/f'{case}_{r}.npz') as f:
                entries.append(dict(f))
        data = {k:np.stack([e[k] for e in entries]) for k in entries[0]}
        del entries
        truth = data['truth']
        oracle = data['probs'][:,-1]
        methods = {}
        for mi,method in enumerate(ARMS):
            prob = data['probs'][:,mi]
            action = data['choice'][:,mi]
            summary,boot = diagnostics(case,method,prob,action,truth,oracle,samples,trial_score,bins)
            if trials==128 and method in PREVIOUS:
                ref = reference[case,PREVIOUS[method]]
                for k,other in [('error_pct','error_pct'),('ece_pp','ece_pct'),('confidence_pct','mean_conf_pct'),('aurc_pct','aurc_pct')]:
                    assert abs(summary[k]-float(ref[other])) < 1.e-8,(case,method,k,summary[k],ref[other])
            assert summary['ece_pp']+1e-10>=abs(summary['signed_pp'])
            methods[method] = summary,boot
            metrics.append(summary)
        for baseline in ('midpoint','bin16','both16','bin32_clock','shared_hard'):
            a,ba = methods['shared_soft']
            b,bb = methods[baseline]
            for k in ba:
                l,h = bounds(ba[k]-bb[k])
                paired.append(dict(case=case,method='shared_soft',reference=baseline,
                                   metric=k,difference=a[k]-b[k],low=l,high=h))
        if case in STRESS:
            c = data['scores']
            table = data['stages']
            u = ((1+table[:,:,1])/(2+table[:,:,0]))[:,:,None]
            mean,minimum,next_min = c[:,:,0], c[:,:,1], c[:,:,2]
            scores = {'mean':mean,'min32':minimum,'min32_mass':(1-u)*minimum,
                      'uniform_mix':(1-u)*minimum + .25*u,
                      'trim_one_mass':(1-u)*next_min}
            guess = data['calls']
            bad = guess != truth[:,None,:]
            support = np.take_along_axis(oracle,guess[:,-1,:,None],axis=-1)[:,:,0]
            for i in range(c.shape[1]):
                n = int(table[0,i,0])
                mass.append(dict(case=case,n=n,one_founder_trials=int((table[:,i,3]==1).sum()),
                                 trial_count=trials,mean_singletons=table[:,i,1].mean(),
                                 actual_unseen_founder_mass=table[:,i,4].mean(),
                                 mean_proxy=u[:,i].mean(),min_proxy=u[:,i].min(),
                                 max_penalized_score_pct=100*(1-u[:,i].min())))
            for key,score in scores.items():
                excess = score[:,-1] - support
                for tol in (1.e-12,.001,.01,.05):
                    violations.append(dict(case=case,score=key,tolerance=tol,
                        exceedances=int((excess>tol).sum()),trials=int((excess>tol).any(axis=1).sum()),
                        total_sites=truth.size,total_trials=trials,max_excess_pp=100*excess.max()))
                for level in LEVELS:
                    selective(case,key,score[:,-1],bad[:,-1],support,level,samples,risks,risk_trials)
                    active = score>=level
                    wrong = active & bad
                    for t in range(c.shape[1]):
                        got = int(active[:,t].sum())
                        miss = int(wrong[:,t].sum())
                        history.append(dict(case=case,score=key,threshold=level,arrival=int(table[0,t,0]),
                                            calls=got,wrong=miss,coverage_pct=pc(got,truth.size),risk_pct=pc(miss,got)))
                    ever = wrong.any(axis=1)
                    stability.append(dict(case=case,score=key,threshold=level,ever_wrong=int(ever.sum()),
                                          finally_wrong=int(wrong[:,-1].sum()),
                                          finally_correct_from_ever_wrong=int((ever&active[:,-1]&~bad[:,-1]).sum()),
                                          finally_withdrawn_from_ever_wrong=int((ever&~active[:,-1]).sum())))
            for mi in (0,2,3,5,7):
                other = data['choice'][:,mi]
                supp = np.take_along_axis(oracle,other[...,None],axis=-1)[:,:,0]
                for level in LEVELS:
                    selective(case,ARMS[mi],data['probs'][:,mi].max(axis=-1),other!=truth,
                              supp,level,samples,risks,risk_trials)
        print(case,'ok',methods['shared_soft'][0],flush=True)
    dest.mkdir(parents=True,exist_ok=True)
    for title,rows in [('point_scores',metrics),('paired_changes',paired),('bins',bins),
                       ('point_trials',trial_score),('selective',risks),('decision_trials',risk_trials),
                       ('checkpoints',history),('missing_mass',mass),('revision',stability),('envelope_check',violations)]:
        base.save_rows(dest/(title+'.csv'),rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,default=Path('draws'))
    p.add_argument('--out',type=Path,default=Path('results'))
    p.add_argument('--trials',type=int,default=128)
    args=p.parse_args()
    study(args.cache,args.out,args.trials)
