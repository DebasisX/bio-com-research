"""Tree and clock ablations. Distances are in minus-log JC correlation units."""
import math
from design import *

class Refit(old.Recorded):
    """Keep routing and representatives fixed. Estimate heights from both soft endpoints."""
    def merge(self,i,j,sibling):
        if self.size[j]>self.size[i]:
            i,j=j,i
        z=4*np.einsum('ij,ij->i',self.post[i],self.post[j])-1
        lam,_,flags=estimate(z[None,:],np.full((1,self.m),1/self.m))
        if int(flags[0,0])==3:raise ValueError('unidentified endpoint distance')
        # constrain distance to be at least the absolute offset difference
        t=-math.log(lam[0,0])
        h=max(self.height[i],self.height[j],.5*(t+self.height[i]+self.height[j]))
        a=h-self.height[i]
        b=h-self.height[j]
        self.trees[i]=((self.trees[i],max(a,old.LEAF)),(self.trees[j],max(b,old.LEAF)))
        self.post[i]=base.combine([(self.post[i],a),(self.post[j],b)])
        self.height[i]=h
        self.hist[i]+=self.hist[j]
        self.size[i]+=self.size[j]
        for store in (self.rep,self.size,self.height,self.post,self.hist,self.trees):
            store.pop(j)
        self.d=np.delete(np.delete(self.d,j,axis=0),j,axis=1)

def side_products(g,posts):
    # directional likelihoods before crossing the focal edge
    k=len(posts)
    seen={}
    def rec(i,j):
        if i<k:return posts[i].T
        if (i,j) not in seen:
            val=1.
            for u,e in g[i].items():
                if u!=j:val=val*prior.pilot.transport(rec(u,i),e)
            seen[i,j]=prior.pilot.norm(val)
        return seen[i,j]
    endpoints=[(i,j) for i in g if i>=k for j in g[i] if j>i]
    if not endpoints:return [],None
    z=np.stack([4*np.einsum('ia,ia->a',rec(i,j),rec(j,i))-1 for i,j in endpoints])
    rec=None
    return endpoints,np.clip(z,-1.,3.)

def collapse(g,posts,w,cut=CUT):
    edges,z=side_products(g,posts)
    if not edges:return g,0,0
    # simultaneous conditional edge tests on original NJ graph
    lam=estimate(z,w[None,:])[0][0]
    with np.errstate(divide='ignore'):
        alt=(np.log1p(lam[:,None]*z)@w)
        null=(np.log1p(z)@w)
    score=np.maximum(0.,2*len(w)*(alt-null))
    assert not np.any(np.isnan(score))
    drop=[edge for edge,u in zip(edges,score) if u<cut]
    if not drop:return g,0,len(edges)
    parent={i:i for i in g}
    def find(i):
        while i!=parent[i]:i=parent[i]
        return i
    for i,j in drop:
        x,y=sorted((find(i),find(j)))
        parent[y]=x
    contracted={find(v):{} for v in g}
    for i in g:
        for j,t in g[i].items():
            u,v=find(i),find(j)
            if u!=v:contracted[u][v]=t
    assert len(contracted)==len(g)-len(drop)
    return contracted,len(drop),len(edges)

def geo(g,k):
    # every root position is represented by a split on some edge
    labels=list(g)
    n=len(labels)
    edges=[(i,j,e) for i in g for j,e in g[i].items() if i<j]
    assert len(edges)==n-1
    d=np.zeros((max(g)+1,k))
    bits={}
    def visit(i,parent,dist,origin):
        if i<k:d[origin,i]=dist
        mask=(1<<i) if i<k else 0
        for j,t in g[i].items():
            if j==parent:continue
            mask|=visit(j,i,dist+t,origin)
        if parent>=0:bits[i,parent]=mask
        return mask
    for v in g:visit(v,-1,0.,v)
    visit=None
    left=np.array([[bool(bits[i,j]&(1<<t)) for t in range(k)] for i,j,e in edges])
    assert left.any(axis=1).all() and (~left).any(axis=1).all()
    return d,edges,left

def gls(d):
    # min w' R w subject to w >= 0, 1'w = 1. solve and check KKT.
    k=len(d)
    R=np.exp(-d)+np.eye(k)*1.e-8
    active=np.ones(k,dtype=bool)
    for _ in range(8*k):
        u=np.zeros(k)
        u[active]=np.linalg.solve(R[np.ix_(active,active)],np.ones(active.sum()))
        u/=u.sum()
        if u.min() < -1.e-10:
            active[u.argmin()]=False
            continue
        u=np.maximum(u,0.)
        u/=u.sum()
        grad=R@u
        if np.min(grad)<(u@grad)-1.e-8:
            active[grad.argmin()]=True
            continue
        assert np.abs(grad[active]-u@grad).max()<2.e-8
        # keep degenerate zero-weight arms defined in the clock criterion
        return (u+1.e-10)/(1.+k*1.e-10)
    raise ArithmeticError('weight solve failed')

def weighted_root(g,geometry,h,w,rng,nodes=False):
    d,edges,left=geometry
    k=len(h)
    if nodes and len(g)>k:
        idx=[v for v in g if v>=k]
        vh=d[idx]+h
        loss=((vh-(vh@w)[:,None])**2)@w
        choices=np.flatnonzero(loss<=loss.min()+1.e-12)
        i=idx[choices[rng.integers(len(choices))]]
        j=next(iter(g[i]))
        return i,j,0.,g[i][j]
    edge=np.array([z[2] for z in edges])
    vl=d[[i for i,j,t in edges]]+h
    vr=d[[j for i,j,t in edges]]+h
    l=(vl*left)@w/(left@w)
    r=(vr*~left)@w/((~left)@w)
    x=np.clip(.5*(edge+r-l),0.,edge)
    vh=np.where(left,vl+x[:,None],vr+(edge-x)[:,None])
    loss=((vh-(vh@w)[:,None])**2)@w
    choices=np.flatnonzero(loss<=loss.min()+1.e-12)
    m=choices[rng.integers(len(choices))]
    a,b,z=edges[m]
    return a,b,x[m],z-x[m]

def positions(g,geometry,split,k,groups):
    # component membership after deleting the fitted root and contracting zero paths
    d=geometry[0]
    a,b,x,y=split
    rad=np.minimum(d[a]+x,d[b]+y)
    gap=.5*(rad[:,None]+rad[None,:]-d[:k])
    node=(a>=k and x<=ROOT_EPS) or (b>=k and y<=ROOT_EPS)
    vals=dict(node=int(node),radius=min(x,y),pendant=int(a<k or b<k))
    if groups is not None:
        dom=np.flatnonzero(groups==0)
        m1,m2=np.flatnonzero(groups!=0)
        close=gap[m1,m2]
        onspan=np.min(gap[np.ix_(dom,dom)])<=ROOT_EPS
        minor_pair=next(iter(g[m1]))==next(iter(g[m2]))
        crown=onspan and close>ROOT_EPS
        vals.update(crown=int(crown),stem=int(not onspan and close>ROOT_EPS),
                    minor_path=int(close<=ROOT_EPS),minor_gap=max(0.,close),
                    cherry=int(minor_pair),dom_offset=rad[dom].mean())
    return vals

def leaf_indices(t):
    if isinstance(t,int):return [t]
    return [v for u,_ in t for v in leaf_indices(u)]

def founder_states(j,i,truth):
    # the simulator visits edges in depth-first order, with one random vector per edge
    name,b,d,p,q=base.SCENARIOS[j]
    rng=np.random.default_rng([S,i,1 if q else j])
    root=rng.integers(0,4,M,dtype=np.uint8)
    np.testing.assert_array_equal(truth,root)
    gaps=[106,3,4] if j==SKEW else [(b**d-1)//(b-1)]*b
    founders=[]
    leaves=[]
    def visit(parent,level,path):
        if level==d:
            leaves.append(parent)
            return
        fan=b
        if j==SKEW and level==1:fan=(10,1,1)[path[0]]
        if j==SKEW and level==2:fan=10-int(path[1]>=5) if path[0]==0 else path[0]+1
        for v in range(fan):
            delta=rng.integers(1,4,M,dtype=np.uint8)
            child=(parent+delta*(rng.random(M)<p))%4
            if not path:founders.append(child)
            visit(child,level+1,path+(v,))
    visit(root,0,())
    visit=None
    return np.stack(founders),np.array(leaves)[rng.permutation(len(leaves))]
