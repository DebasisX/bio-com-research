"""Evaluate the selected actions on the true tree, without tuning on it."""
import argparse
from pathlib import Path
import csv
import numpy as np
from score import point_data,base

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cache',type=Path,default=Path('paired'))
    ap.add_argument('--out',type=Path,default=Path('results'))
    ap.add_argument('--trials',type=int,default=128)
    args=ap.parse_args()
    with (args.out/'per_stream_trials.csv').open() as file:
        fits=list(csv.DictReader(file))
    results=[]
    for case,*_ in base.SCENARIOS:
        data=point_data(args.cache,case,args.trials)
        n=int(data['steps'][0,-1,0])
        arm='clock' if case=='skew95' else 'raw'
        a=int(arm=='clock')
        truth=data['truth']
        conf=data['confidence'][:,-1,a]
        choice=data['decision'][:,-1,a]
        oracle=data['prob'][:,-1]
        chosen=np.take_along_axis(oracle,choice[:,:,None],axis=2)[:,:,0]
        optimum=oracle.max(axis=2)
        sorted_risk=np.sort((1-optimum).ravel())
        for alpha in [5.,1.]:
            use=[r for r in fits if r['case']==case and int(r['n'])==n and r['arm']==arm
                 and r['protocol']=='per_stream' and float(r['target_pct'])==alpha]
            assert np.array_equal([int(r['trial']) for r in use],np.arange(args.trials))
            cut=np.array([float(r['threshold'] or 'inf') for r in use])
            select=conf>=cut[:,None]
            count=int(select.sum())
            risk=max(1,count)
            error=int(((choice!=truth)&select).sum())
            assert count==sum(int(r['accepted']) for r in use)
            assert error==sum(int(r['errors']) for r in use)
            expected=(1-chosen)[select].sum()
            np.testing.assert_allclose(expected,sum(float(r['oracle_expected_errors']) for r in use))
            max_ok=int(np.sum(np.cumsum(sorted_risk)<=alpha/100*np.arange(1,len(sorted_risk)+1)))
            results.append(dict(case=case,arm=arm,target_pct=alpha,calls=count,wrong=error,
                                oracle_top_calls=int((chosen[select]==optimum[select]).sum()),
                                expected_errors=expected if count else '', 
                                predicted_risk_pct=100*(1-conf)[select].mean() if count else '',
                                evaluated_risk_pct=100*expected/risk if count else '',
                                best_symbols_same_sites_pct=100*(1-optimum)[select].mean() if count else '',
                                best_sites_same_count_pct=100*sorted_risk[:count].mean() if count else '',
                                oracle_max_calls_at_mean_target=max_ok))
    base.save_rows(args.out/'oracle_check.csv',results)

if __name__=='__main__':
    main()
