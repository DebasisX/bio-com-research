"""Evaluate thresholds chosen using a separate parametric fit for each stream."""
import argparse
from pathlib import Path
import numpy as np
from score import get_tau,point_data,base,pc,bounds
from simulate import DELTA,ALPHAS,GRID

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trials',type=int,default=128)
    ap.add_argument('--cache',type=Path,default=Path('paired'))
    ap.add_argument('--local',type=Path,default=Path('local'))
    ap.add_argument('--out',type=Path,default=Path('results'))
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    weights=np.random.default_rng(27831).multinomial(args.trials,np.full(args.trials,1/args.trials),size=5000).astype(float)
    scores=[]
    trials=[]
    for case,*_ in base.SCENARIOS:
        data=point_data(args.cache,case,args.trials)
        end=data['steps'].shape[1]-1
        for k in sorted({0,end}):
            n=int(data['steps'][0,k,0])
            fits=[]
            for i in range(args.trials):
                with np.load(args.local/f'{case}_{i}_{n}.npz') as saved:
                    fits.append(saved['counts'])
                    reps=int(saved['reps'])
            fits=np.stack(fits)
            assert np.all(np.diff(fits,axis=-1)<=0) and np.all(fits[:,:,0]>=fits[:,:,1])
            for a in range(fits.shape[1]):
                arm='clock' if a else 'raw'
                score=data['confidence'][:,k,a]
                bad=data['decision'][:,k,a]!=data['truth']
                if k==end:
                    chosen=data['decision'][:,k,a]
                    true_risk=1.-np.take_along_axis(data['prob'][:,-1],chosen[:,:,None],axis=2)[:,:,0]
                for target in ALPHAS:
                    for protocol,tail in [('per_stream',DELTA),('adjusted_scan',DELTA/len(GRID))]:
                        common=dict(case=case,n=n,arm=arm,target_pct=target*100,protocol=protocol,replicates=reps)
                        choices=[]
                        expected=[]
                        calls=[]
                        mistakes=[]
                        for i,fit in enumerate(fits[:,a]):
                            tau,num,mis,upper=get_tau(fit,target,tail)
                            if tau is not None:choices.append(tau)
                            mask=score[i]>=tau if tau is not None else np.zeros_like(score[i],dtype=bool)
                            calls.append(int(mask.sum()))
                            mistakes.append(int((mask&bad[i]).sum()))
                            if k==end: expected.append(float(true_risk[i,mask].sum()))
                            trials.append(dict(**common,trial=i,threshold=tau if tau is not None else '',
                                      sim_accepted=num,sim_errors=mis,sim_upper_pct=upper,
                                      accepted=calls[-1],errors=mistakes[-1],
                                      oracle_expected_errors=expected[-1] if k==end else ''))
                        nt,ne=sum(calls),sum(mistakes)
                        den=weights@calls
                        lo,hi=bounds(np.divide(100*(weights@mistakes),den,out=np.full(len(den),np.nan),where=den>0))
                        scores.append(dict(**common,streams=args.trials,qualifying=len(choices),
                                    active=int(np.count_nonzero(calls)),minimum=min(choices) if choices else '',
                                    median=np.median(choices) if choices else '',maximum=max(choices) if choices else '',
                                    accepted=nt,errors=ne,coverage_pct=pc(nt,bad.size),
                                    risk_pct=pc(ne,nt),risk_lo=lo,risk_hi=hi,
                                    oracle_risk_pct=pc(sum(expected),nt) if k==end else ''))
    base.save_rows(args.out/'per_stream.csv',scores)
    base.save_rows(args.out/'per_stream_trials.csv',trials)

if __name__=='__main__':
    main()
