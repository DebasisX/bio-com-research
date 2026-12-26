"""Frozen design. Independent pilot, calibration and final evaluation streams."""
from pathlib import Path
import os,sys
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'baseline'))
import paired as old
from paired import M,B,S,base,prior
from kernel import estimate

CASES={v[0]:i for i,v in enumerate(base.SCENARIOS)}
DEEP=CASES['deep']
SKEW=CASES['skew95']
CAL=920462
TEST=920463
N_CAL=4096
N_TEST=1024
GAMMA=1.
Z=1.645
TRIALS=128
NC=(633,4255)
GRID=(.0025,.005,.01,.02,.05,.1,.2,.3,.5,.7,.9,1.)
ALPHA=(.05,.01)
# four policies per scenario and target. the first two use 12 fixed thresholds.
FAMILIES=('threshold','cap3','quota','broad')
QUOTA=(1,2,3,5,10,20,50,100,200,500,750,1000)
BETS=(.025,.05,.10,.20,.40,.70,.90,.99)
CUT=2.705543454095404
ROOT_EPS=1.e-9
TRUE_H=-6*np.log(1-4*.21/3)
PILOT=ROOT/'cache'
OUT=ROOT/'results'
for folder in [PILOT,OUT]:
    folder.mkdir(exist_ok=True,parents=True)

def case_name(j):
    return base.SCENARIOS[j][0]

def save(name,rows):
    assert rows
    base.save_rows(OUT/(name+'.csv'),rows)

def seed_for(seed,j,i,n):
    ref=1 if base.SCENARIOS[j][4] else j
    return [seed,i,ref,n,123]

def sketch(cls,k,j,tips,noise):
    name,b,d,p,q=base.SCENARIOS[j]
    x=cls(k,M,p)
    for seq in tips:
        x.insert(seq)
        if q:x.corrupt(noise,q)
    return x

def draw_prob(g,split,posts,heights):
    # messages use the same normalization and transport order as paired.predict
    k=len(posts)
    a,b,x,y=split
    def visit(u,p,e):
        if u<k:
            value=posts[u].T
            h=heights[u]
            count=1
        else:
            h=0.
            count=0
            value=1.
            for v,t in g[u].items():
                if v==p:continue
                child,ch,n=visit(v,u,t)
                value=value*child
                h+=ch
                count+=n
            value=prior.pilot.norm(value)
        return prior.pilot.transport(value,e),h+e*count,count
    l,lh,n=visit(a,b,x)
    r,rh,m=visit(b,a,y)
    visit=None
    assert m+n==k
    return prior.pilot.norm(l*r).T,(lh+rh)/k

def all_draws(x,w,rng):
    if len(x.post)==1:
        return np.broadcast_to(x.post[0],(len(w),M,4)),np.full(len(w),x.height[0])
    mat,_=old.lambdas(x,w)
    z=[]
    h=[]
    for d in mat:
        g,s=old.graph_root(x,d,rng)
        a,b=draw_prob(g,s,x.post,x.height)
        z.append(a)
        h.append(b)
    return np.stack(z),np.array(h)
