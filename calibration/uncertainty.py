"""Trial-level resampling for selective risk, coverage and changes in ECE."""
from pathlib import Path
import argparse
import numpy as np
from run import METHODS, LEVELS, base


def bounds(draws):
    observed = draws[np.isfinite(draws)]
    if not len(observed):
        return '', ''
    return tuple(np.percentile(observed,[2.5,97.5]))


def calibration(c, bad, reps):
    lab = np.clip((c*15).astype(int),0,14)
    gaps = np.stack([np.bincount(i,weights=1.-a-b,minlength=15) for i,a,b in zip(lab,c,bad)])
    return np.abs(reps @ gaps).sum(axis=1)*100/c.size


def run(folder,dest,ntr):
    rng = np.random.default_rng(7183201)
    draws = 5000
    reps = rng.multinomial(ntr,np.ones(ntr)/ntr,size=draws).astype(float)
    stats,changes = [],[]
    for case,*_ in base.SCENARIOS:
        samples = []
        for r in range(ntr):
            with np.load(folder/f'{case}_{r}.npz') as z:
                samples.append((z['conf'][-1],z['pred'][-1]!=z['truth'],bool(z['table'][-1,3])))
        conf = np.stack([s[0] for s in samples])
        missed = np.stack([s[1] for s in samples])
        gate = np.array([s[2] for s in samples])[:,None]
        for i,key in enumerate(METHODS):
            c = conf[:,i]
            bad = missed[:,i]
            ece = calibration(c,bad,reps)
            if i==0:
                reference = ece
            lo,hi = bounds(ece - reference)
            changes.append(dict(case=case,method=key,delta_ece_pp_low=lo,delta_ece_pp_high=hi))
            for level in LEVELS:
                for use in (False,True):
                    chosen = (c>=level) & (gate if use else True)
                    wrong = (chosen&bad).sum(axis=1)
                    accept = chosen.sum(axis=1)
                    denom = reps @ accept
                    errors = reps @ wrong
                    sim = np.divide(100*errors,denom,out=np.full(draws,np.nan),where=denom>0)
                    rlo,rhi = bounds(sim)
                    clo,chi = bounds(100*denom/c.size)
                    stats.append(dict(case=case,method=key,threshold=level,gate=int(use),
                                      coverage_low_pct=clo,coverage_high_pct=chi,
                                      risk_low_pct=rlo,risk_high_pct=rhi,
                                      no_call_resamples=int((denom==0).sum()),resamples=draws,
                                      trials_with_calls=int((accept>0).sum()),
                                      trials_with_errors=int((wrong>0).sum())))
    base.save_rows(dest/'risk_intervals.csv',stats)
    base.save_rows(dest/'ece_intervals.csv',changes)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--tmp',type=Path,default=Path('cache'))
    p.add_argument('--out',type=Path,default=Path('results'))
    p.add_argument('--trials',type=int,default=128)
    a=p.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    run(a.tmp,a.out,a.trials)
