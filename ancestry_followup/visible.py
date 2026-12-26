"""Skew-sensitive clock intervention using only observed sizes and the inferred tree."""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import argparse
from projection import nearest_point
from structure import *

FRESH=780149
N_NEW=512
DISTANCE_SEED=780151

def anchor(g,size):
    # find a unique lightest pair of terminal siblings covering <= 10% of samples.
    k=len(size)
    if k<4:return None
    pairs=[]
    for i,j in combinations(range(k),2):
        if next(iter(g[i]))!=next(iter(g[j])):continue
        if 10*(size[i]+size[j])<=sum(size):
            pairs.append((size[i]+size[j],i,j))
    pairs.sort()
    if not pairs or (len(pairs)>1 and pairs[0][0]==pairs[1][0]):return None
    return np.asarray(pairs[0][1:])

def separated(g,size,h):
    # identify two isolated centroids before looking at mass or adjacency.
    k=len(size)
    if k<4:return None
    d=geo(g,k)[0][:k]+np.add.outer(h,h)
    np.fill_diagonal(d,0.)
    avg=d.sum(axis=1)/(k-1)
    a,b,c=np.argsort(-avg,kind='stable')[:3]
    if avg[b]-avg[c]<1.e-12:return None
    if next(iter(g[a]))!=next(iter(g[b])):return None
    if 10*(size[a]+size[b])>sum(size):return None
    return np.array([a,b])

def adjust(g,size,s,h,distance):
    ij=separated(g,size,h) if distance else anchor(g,size)
    if ij is None:return s,False,False
    k=len(size)
    mask=np.zeros(k,dtype=int)
    mask[ij]=1
    geometry=geo(g,k)
    if not positions(g,geometry,s,k,mask)['crown']:return s,True,False
    return nearest_point(g,geometry,s,ij),True,True

def trial(args):
    j,i,seed,distance=args
    root,tips,oracle,ties,_,noise,w=old.data_for(j,i,seed)
    sk=sketch(old.Recorded,8,j,tips,noise)
    k=len(sk.post)
    mat,_=old.lambdas(sk,w)
    rr=np.random.default_rng(seed_for(seed,j,i,len(tips)))
    rc=np.random.default_rng(seed_for(seed,j,i,len(tips)))
    totals=np.zeros((3,M,4))
    identified=changed=0
    for t,d in enumerate(mat):
        g,s=old.graph_root(sk,d,rr)
        adj,hit,moved=adjust(g,sk.size,s,sk.height,distance)
        identified+=hit
        changed+=moved
        orig,_=draw_prob(g,s,sk.post,sk.height)
        totals[0]+=orig
        totals[1]+=draw_prob(g,adj,sk.post,sk.height)[0] if moved else orig
        co,_,_=collapse(g,sk.post,w[t])
        cs=weighted_root(co,geo(co,k),sk.height,np.ones(k)/k,rc)
        totals[2]+=draw_prob(co,cs,sk.post,sk.height)[0]
    records=[]
    for arm,z in zip(('replay','far_pair' if distance else 'light_pair','collapse'),totals/B):
        pick=base.calls(z,ties)
        bad=pick!=root
        if arm=='replay':original=bad.copy()
        records.append(dict(case=case_name(j),seed=seed,stream=i,arm=arm,found=identified,
            moved=changed,wrong=int(bad.sum()),corrected=int((original&~bad).sum()),
            introduced=int((~original&bad).sum()),expected=(1-oracle[np.arange(M),pick]).sum(),
            signed_pp=100*(z.max(axis=1).mean()+bad.mean()-1.)))
    return records

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=7)
    ap.add_argument('--distance',action='store_true')
    args=ap.parse_args()
    distance=args.distance
    filename='separated' if distance else 'visible'
    split=DISTANCE_SEED if distance else FRESH
    details=[]
    rows=[]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for j,seed,n in [(SKEW,S,TRIALS),(SKEW,split,N_NEW),(CASES['balanced3'],split,N_NEW)]:
            data=list(pool.map(trial,[(j,i,seed,distance) for i in range(n)]))
            for a,arm in enumerate(('replay','far_pair' if distance else 'light_pair','collapse')):
                tab=[x[a] for x in data]
                details.extend(tab)
                counts={k:sum(r[k] for r in tab) for k in ['found','moved','wrong','corrected','introduced','expected']}
                orig=np.array([x[0]['wrong'] for x in data])
                delta=np.array([x[a]['wrong'] for x in data])-orig
                rng=np.random.default_rng(13419)
                lo,hi=100*np.quantile(delta[rng.integers(0,n,(4000,n))].mean(axis=1)/M,[.025,.975])
                rows.append(dict(case=case_name(j),seed=seed,arm=arm,n=n,draws=B*n,**counts,
                       changed_streams=sum(x['moved']>0 for x in tab),improved=(delta<0).sum(),worse=(delta>0).sum(),
                       signed_pp=np.mean([r['signed_pp'] for r in tab]),risk_pct=counts['wrong']*100/(M*n),
                       delta_pp=100*delta.mean()/M,lo_pp=lo,hi_pp=hi))
            print(rows[-2],flush=True)
    save(filename,rows)
    save(filename+'_streams',details)

if __name__=='__main__':main()
