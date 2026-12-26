"""New streams for the replay, collapse, internal-node and combined arms."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from structure import *

REPLICATION=780159
ARMS=('replay','collapse','node_only','collapse_node','expected')
SAMPLES=[(SKEW,512),(CASES['balanced3'],512),(CASES['balanced4'],512),(CASES['balanced2'],256),(DEEP,256)]

def one(job):
    j,i=job
    root,tips,oracle,ties,_,noise,w=old.data_for(j,i,REPLICATION)
    sk=sketch(old.Recorded,8,j,tips,noise)
    k=len(sk.post)
    key=seed_for(REPLICATION,j,i,len(tips))
    rng=[np.random.default_rng(key) for arm in ARMS]
    probs=np.zeros((len(ARMS),M,4))
    probs[4]=prior.draws_for(sk,w,True,rng[4]).mean(axis=0)
    uniform=np.ones(k)/k
    for t,d in enumerate(old.lambdas(sk,w)[0]):
        g,s=old.graph_root(sk,d,rng[0])
        co=collapse(g,sk.post,w[t])[0]
        gm=geo(co,k)
        q=weighted_root(co,gm,sk.height,uniform,rng[1])
        r=weighted_root(g,geo(g,k),sk.height,uniform,rng[2],nodes=True)
        u=weighted_root(co,gm,sk.height,uniform,rng[3],nodes=True)
        for a,(tree,sp) in enumerate([(g,s),(co,q),(g,r),(co,u)]):
            probs[a]+=draw_prob(tree,sp,sk.post,sk.height)[0]
    probs[:4]/=B
    output=[]
    for tag,z in zip(ARMS,probs):
        act=base.calls(z,ties)
        err=act!=root
        if tag=='replay':orig=err
        output.append(dict(case=case_name(j),stream=i,arm=tag,wrong=int(err.sum()),
                        introduced=int(np.sum(err&~orig)),corrected=int(np.sum(~err&orig)),
                        oracle_risk_pct=100*(1-oracle[np.arange(M),act]).mean(),
                        signed_pp=100*(z.max(axis=1).mean()+err.mean()-1)))
    return output

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=7)
    args=ap.parse_args()
    rows=[]
    detail=[]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for j,n in SAMPLES:
            result=list(pool.map(one,[(j,i) for i in range(n)]))
            idx=np.random.default_rng([REPLICATION,j,392]).integers(0,n,size=(4000,n))
            for a,arm in enumerate(ARMS):
                r=[x[a] for x in result]
                detail.extend(r)
                err=np.array([x['wrong'] for x in r])
                if arm=='replay':baseline=err
                diff=100*(err-baseline)/M
                low,high=np.quantile(diff[idx].mean(axis=1),[.025,.975])
                rows.append(dict(case=case_name(j),n=n,arm=arm,wrong=int(err.sum()),observed_pct=100*err.mean()/M,
                            oracle_risk_pct=np.mean([u['oracle_risk_pct'] for u in r]),
                            signed_pp=np.mean([u['signed_pp'] for u in r]),
                            delta_pp=diff.mean(),lo_pp=low,hi_pp=high,
                            corrected=sum(x['corrected'] for x in r),introduced=sum(x['introduced'] for x in r)))
            print(case_name(j),[r['wrong'] for r in rows[-len(ARMS):]],flush=True)
    save('node_replication',rows)
    save('node_replication_streams',detail)

if __name__=='__main__':main()
