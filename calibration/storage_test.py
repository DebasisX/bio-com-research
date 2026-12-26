"""Exercise reversible storage using the existing benchmark's memory module."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from run import SEED, M, LEVELS, METHODS, Memory, base


def payload(call, mask):
    # both provisional and confirmed symbols are stored, with a separate flag
    return np.stack([mask,call & 1,call >> 1],axis=1).astype(np.uint8).ravel()


def trace(mem, bits, rng, q, ticks):
    word = mem.encode(bits)
    assert not mem.syndrome(word).any()
    raw = word.copy()
    for _ in range(ticks):
        count = rng.binomial(word.size,q)
        if count:
            where = rng.choice(word.size,count,replace=False)
            word.flat[where] ^= 1
            raw.flat[where] ^= 1
        mem.refresh(word)
    return (raw[:,mem.data].ravel()[:len(bits)] ^ bits,
            word[:,mem.data].ravel()[:len(bits)] ^ bits)


def trial(config):
    r, folder = config
    mem = Memory()
    rows = []
    for j in (5,6):
        name, _, _, _, q = base.SCENARIOS[j]
        z = np.load(folder/f'{name}_{r}.npz')
        pred,conf,table,truth = z['pred'],z['conf'],z['table'],z['truth']
        new_rng = np.random.default_rng([SEED,r,j,4])
        keep_rng = np.random.default_rng([SEED,r,j,2])
        for t,data in enumerate(table):
            last = t == len(table)-1
            ticks = 256 if last else int(table[t+1,0]-data[0])
            threshold = .99
            gate = bool(data[3])
            score = conf[t,-1]*(1-data[4]) + data[4]/4
            mask = gate & (score>=threshold)
            call = pred[t,-1]
            # full re-encoding from the current trusted inference state at each checkpoint
            raw,code = trace(mem,payload(call,mask),keep_rng if last else new_rng,q,ticks)
            if last and r==0:
                expected = mem.errors(3*M,q,ticks,np.random.default_rng([SEED,r,j,2]))
                assert np.array_equal(expected[0],raw) and np.array_equal(expected[1],code)
            # comparison across thresholds shares the same physical errors. the
            # archived linear code's error dynamics do not depend on the payload.
            for threshold in LEVELS:
                mask = gate & (score>=threshold)
                for kind,err in [('raw',raw),('ldpc',code)]:
                    changed,count,wrong = base.storage_stats(mask,call,err,truth)
                    rows.append(dict(case=name,trial=r,arrival=int(data[0]),last=int(last),ticks=ticks,
                                     threshold=threshold,storage=kind,sites=M,pre_calls=int(mask.sum()),
                                     pre_wrong=int((mask & (call!=truth)).sum()),bit_errors=int(err.sum()),
                                     changed=changed,post_calls=count,post_wrong=wrong))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tmp',type=Path,default=Path('cache'))
    parser.add_argument('--out',type=Path,default=Path('results'))
    parser.add_argument('--jobs',type=int,default=4)
    parser.add_argument('--trials',type=int,default=128)
    args = parser.parse_args()
    Memory().test()
    args.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        rows = [r for group in ex.map(trial,[(i,args.tmp) for i in range(args.trials)]) for r in group]
    base.save_rows(args.out/'memory_trials.csv',rows)
    groups = {}
    for r in rows:
        key = tuple(r[k] for k in ('case','arrival','threshold','storage'))
        if key not in groups:
            groups[key] = {k:r[k] for k in ('case','arrival','threshold','storage','last','ticks')}
        g = groups[key]
        for k in ('sites','pre_calls','pre_wrong','bit_errors','changed','post_calls','post_wrong'):
            g[k] = g.get(k,0) + r[k]
    for g in groups.values():
        for p in ('pre','post'):
            g[p+'_coverage_pct'] = 100*g[p+'_calls']/g['sites']
            g[p+'_risk_pct'] = 100*g[p+'_wrong']/g[p+'_calls'] if g[p+'_calls'] else ''
        g['changed_pct'] = 100*g['changed']/g['sites']
        if g['last'] and g['threshold']==.99:
            print(g)
    base.save_rows(args.out/'memory_summary.csv',list(groups.values()))


if __name__ == '__main__':
    main()
