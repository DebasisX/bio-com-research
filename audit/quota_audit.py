"""Explain the old mixed-panel errors. Reproduce the same samples, no retuning."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from shared import HERE, OUT, M, read_table, write_table
from hybrids import generate
from mix_data import HOLD, DEPTH, N_HOLD, NAMES, RATES, estimate

PRIOR = HERE.parent/'adaptive'/'results'
POLICIES = ('routed','cap980','refill','global')


def trace(record):
    kind = NAMES.index(record['regime'])
    route = NAMES.index(record['route'])
    i = int(record['stream'])
    prefix = [HOLD,i,kind]
    founders = []
    root, tips, oracle = generate('2'*DEPTH,RATES[kind],np.random.default_rng(prefix+[2]),founders)
    call, scores = estimate(tips,route,np.random.default_rng(prefix+[3]))
    order = np.argsort(-scores,kind='stable')
    diff = (founders[0]!=founders[1])[order]
    wrong = (root!=call)[order]
    cost = (1-oracle[np.arange(M),call])[order]
    out = dict(stream=i,regime=record['regime'],total_disagree=int(diff.sum()))
    for policy, n in [('routed',(1000,18)[route]),('cap980',(980,18)[route]),
                      ('refill',(980,38)[route]),('global',int(record['global_5_calls']))]:
        e = int(wrong[:n].sum())
        if policy in ('routed','global'):
            assert n == int(record[policy+'_5_calls'])
            assert e == int(record[policy+'_5_wrong'])
            assert abs(cost[:n].sum()-float(record[policy+'_5_cost']))<1.e-8
        out[policy+'_calls'] = n
        out[policy+'_wrong'] = e
        out[policy+'_disagree'] = int(diff[:n].sum())
        out[policy+'_disagree_wrong'] = int((diff[:n]&wrong[:n]).sum())
    return out


def summarize(rows):
    stats = []
    for policy in POLICIES:
        for label in ('easy','deep','all'):
            subset = [r for r in rows if label=='all' or r['regime']==label]
            def total(field):
                return sum(int(r[policy+'_'+field]) for r in subset)
            n,e = total('calls'),total('wrong')
            d,w = total('disagree'),total('disagree_wrong')
            stats.append(dict(policy=policy,regime=label,streams=len(subset),calls=n,wrong=e,
                     coverage_pct=100*n/(len(subset)*M),observed_pct=100*e/n,
                     total_disagree=sum(int(row['total_disagree']) for row in subset),
                     accepted_disagree=d,wrong_disagree=w,wrong_agree=e-w))
    return stats


def main(jobs):
    records = read_table(PRIOR/'held_streams.csv.gz')
    assert len(records) == 2*N_HOLD
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        rows = list(pool.map(trace,records,chunksize=8))
    write_table('quota_streams.csv.gz',rows,OUT)
    write_table('quota_comparison.csv',summarize(rows),OUT)
    print("matched archived global and routed decisions on",len(rows),"streams")


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=7)
    main(parser.parse_args().jobs)
