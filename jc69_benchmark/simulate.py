"""Separate tree-fitting, parametric simulation and independent validation."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse,math,time
import numpy as np
from paired import (M,K,S,base,Recorded,fitted_model,predict,weights,clock_for,data_for)

PILOT=215327
SIM=912917
VALID=804633
TESTSITE=349155
GRID=np.arange(500,1000)/1000.
ALPHAS=(.05,.01)
DELTA=.05


def forward(tree,stem,rng):
    root=rng.integers(0,4,M,dtype=np.uint8)
    def branch(parent,dist):
        prob=-.75*math.expm1(-dist)
        if prob<=0.:return parent
        change=rng.integers(1,4,M,dtype=np.uint8)
        return (parent + change*(rng.random(M)<prob))%4
    leaves=[]
    def collect(node,seq):
        if isinstance(node,int):
            leaves.append(seq)
            return
        for child,length in node:
            collect(child,branch(seq,length))
    collect(tree,branch(root,stem))
    return root,np.asarray(leaves)[rng.permutation(len(leaves))]


def estimate_stream(tips,j,seed):
    name,b,d,p,q=base.SCENARIOS[j]
    groups=base.Sketch(K,M,p)
    noise=np.random.default_rng(seed+[1])
    for tip in tips:
        groups.insert(tip)
        if q: groups.corrupt(noise,q)
    w=weights(np.random.default_rng(seed+[2]))
    raw,adj,h,deficit,_=predict(groups,w,np.random.default_rng(seed+[3]),clock_for(j))
    pred=np.stack([raw,adj] if clock_for(j) else [raw])
    ties=np.random.default_rng(seed+[4]).random((M,4))
    dec=np.stack([base.calls(row,ties) for row in pred])
    return pred.max(axis=2),dec


def tally(conf,miss):
    # count every fixed grid point without selecting on the test labels
    bucket=np.searchsorted(GRID,conf,side='right')
    return np.bincount(bucket,weights=miss,minlength=len(GRID)+1)[::-1].cumsum()[::-1][1:].astype(np.int64)


def calibration(job):
    i,replicates,folder=job
    for j,(name,b,d,p,q) in enumerate(base.SCENARIOS):
        # no true root or true group labels are used when fitting a pilot tree
        tips,noise=data_for(j,i,PILOT)[1:6:4]
        groups=Recorded(K,M,p)
        for t,x in enumerate(tips,1):
            groups.insert(x)
            if q:groups.corrupt(noise,q)
            if t!=len(tips) and (not clock_for(j) or t%8):
                continue
            seed=[SIM,i,j,t]
            tree,h=fitted_model(groups,np.random.default_rng(seed+[0]))
            stem=max(0.,clock_for(j)-h)
            counts=[]
            for r in range(replicates):
                lab,data=forward(tree,stem,np.random.default_rng(seed+[1,r]))
                assert data.shape==(t,M)
                conf,call=estimate_stream(data,j,seed+[2,r])
                counts.append([[tally(v,None),tally(v,act!=lab)] for v,act in zip(conf,call)])
            np.savez(folder/f'{name}_{i}_{t}.npz',counts=np.asarray(counts),h=h,stem=stem)
    return i


def validation(job):
    i,folder=job
    rows=[]
    for j,(name,b,d,p,q) in enumerate(base.SCENARIOS):
        # fresh independently generated final streams. no fitted tree here.
        root,tips,*_=data_for(j,i,VALID)
        score,call=estimate_stream(tips,j,[VALID,i,j,902])
        loc=np.random.default_rng([TESTSITE,i,j]).integers(M)
        for a,(c,act) in enumerate(zip(score,call)):
            rows.append((j,a,c[loc],int(act[loc]!=root[loc])))
    np.save(folder/f'test_{i}.npy',np.array(rows))
    return i


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=6)
    ap.add_argument('--out',type=Path,default=Path('simulation'))
    ap.add_argument('--trees',type=int,default=16)
    ap.add_argument('--replicates',type=int,default=32)
    ap.add_argument('--validation',type=int,default=1024)
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        a=[(i,args.replicates,args.out) for i in range(args.trees)]
        for i in ex.map(calibration,a):
            print('pilot trees per configuration',i+1,'elapsed',round(time.monotonic()-start,1),flush=True)
        b=[(i,args.out) for i in range(args.validation)]
        for i in ex.map(validation,b):
            if (i+1)%64==0 or i+1==len(b):
                print('independent validation streams per configuration',i+1,'elapsed',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    main()
