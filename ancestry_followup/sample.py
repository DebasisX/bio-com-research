"""Reconstruct the exact ensemble draws and generate independent calibration and test streams."""
from concurrent.futures import ProcessPoolExecutor
import argparse, time
from design import *

def make_one(seed,j,i,k):
    root,tips,oracle,ties,founders,noise,w=old.data_for(j,i,seed)
    x=sketch(old.Recorded,k,j,tips,noise)
    rng=np.random.default_rng(seed_for(seed,j,i,len(tips)))
    draws,h=all_draws(x,w,rng)
    z=draws.mean(axis=0)
    act=base.calls(z,ties)
    idx=np.arange(M)
    support=draws[:,idx,act]
    risk=1.-oracle[idx,act]
    score=z[idx,act]
    bad=(act!=root)
    rec=dict(mean=score,sd=support.std(axis=0,ddof=1),logmean=np.log(support.clip(1e-300)).mean(axis=0),
             risk=risk,best=1.-oracle.max(axis=1),bad=bad,h=h)
    if seed==S:
        _,fit=old.fitted_model(x,np.random.default_rng([680391,i,j,len(tips),0]))
        rec.update(hfit=fit,act=act,truth=root,support=support,k=len(x.rep))
    return rec

def pilot(job):
    i,k=job
    for j in ([DEEP,SKEW] if k==8 else [DEEP]):
        rec=make_one(S,j,i,k)
        np.savez(PILOT/f'p_{j}_{k}_{i}.npz',**rec)
    return i

def independent(job):
    seed,j,start,stop=job
    values=[make_one(seed,j,i,8) for i in range(start,stop)]
    packed={key:np.stack([v[key] for v in values]) for key in values[0]}
    np.savez(PILOT/f's_{seed}_{j}_{start:05d}.npz',**packed)
    return stop-start

def run():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=7)
    ap.add_argument('--part',choices=['pilot','independent','all'],default='all')
    ap.add_argument('--trials',type=int,default=TRIALS)
    ap.add_argument('--cal',type=int,default=N_CAL)
    ap.add_argument('--test',type=int,default=N_TEST)
    args=ap.parse_args()
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        if args.part!='independent':
            for k in [8,16,32]:
                list(pool.map(pilot,[(i,k) for i in range(args.trials)]))
                print('pilot K',k,'done',round(time.monotonic()-start,1),flush=True)
        if args.part!='pilot':
            for seed,n in [(CAL,args.cal),(TEST,args.test)]:
                batches=[(seed,j,i,min(i+16,n)) for i in range(0,n,16) for j in [DEEP,SKEW]]
                done=0
                for count in pool.map(independent,batches):
                    done+=count
                    if done%1024==0 or done==2*n:
                        print('split',seed,'total streams',done,round(time.monotonic()-start,1),flush=True)

if __name__=='__main__':run()
