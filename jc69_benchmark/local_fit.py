"""Parametric calibration conditional on each replay stream's own fitted tree."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import time
import numpy as np
from paired import M,K,Recorded,base,clock_for,data_for,fitted_model
from simulate import estimate_stream,forward,tally

LOCAL=680391


def local(job):
    i,reps,dest=job
    for j,(case,b,d,p,q) in enumerate(base.SCENARIOS):
        _,tips,_,_,_,noise,_=data_for(j,i)
        groups=Recorded(K,M,p)
        for n,tip in enumerate(tips,1):
            groups.insert(tip)
            if q:
                groups.corrupt(noise,q)
            if n!=len(tips) and not (case=='skew95' and n==8):
                continue
            seed=[LOCAL,i,j,n]
            tree,h=fitted_model(groups,np.random.default_rng(seed+[0]))
            stem=max(0.,clock_for(j)-h)
            counts=[]
            for r in range(reps):
                lab,x=forward(tree,stem,np.random.default_rng(seed+[1,r]))
                assert x.shape==(n,M)
                conf,call=estimate_stream(x,j,seed+[2,r])
                counts.append([[tally(v,None),tally(v,act!=lab)] for v,act in zip(conf,call)])
            np.savez(dest/f'{case}_{i}_{n}.npz',counts=np.sum(counts,axis=0),h=h,stem=stem,reps=reps)
    return i


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=6)
    ap.add_argument('--trials',type=int,default=128)
    ap.add_argument('--replicates',type=int,default=32)
    ap.add_argument('--dest',type=Path,default=Path('local'))
    args=ap.parse_args()
    args.dest.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        tasks=[(i,args.replicates,args.dest) for i in range(args.trials)]
        for i in ex.map(local,tasks):
            if (i+1)%8==0 or i+1==len(tasks):
                print('calibrated replays per setting',i+1,'elapsed',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    main()
