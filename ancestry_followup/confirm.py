"""Fresh confirmatory stream-level risk tests. No tuning on either of these two splits."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import time
from ltt import *
from sample import independent

CERT=3910027
HOLD=3910028
SIZES={DEEP:(8192,2048),SKEW:(2048,1024)}
BUDGETS={DEEP:(5,8,10,12,13,14,15,16,17,18,20,25),
         SKEW:(100,200,300,400,500,600,700,800,900,950,990,1000)}
LEVEL=.05/4

def generate(jobs):
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for j in [DEEP,SKEW]:
            for seed,n in zip((CERT,HOLD),SIZES[j]):
                done=0
                batches=[(seed,j,i,min(n,i+16)) for i in range(0,n,16)]
                for num in pool.map(independent,batches):
                    done+=num
                    if done%2048==0 or done==n:
                        print('confirm',seed,j,done,round(time.monotonic()-start,1),flush=True)

def fetch(seed,j,keys=('mean','bad','risk')):
    rows=[]
    for i,fn in enumerate(sorted(PILOT.glob(f's_{seed}_{j}_*.npz'))):
        assert int(fn.stem.split('_')[-1])==i*16
        with np.load(fn) as f:rows.append({key:f[key] for key in keys})
    d={key:np.concatenate([x[key] for x in rows]) for key in keys}
    assert len(d['mean'])==SIZES[j][int(seed==HOLD)]
    return d

def confirm():
    paths=[]
    decisions=[]
    streams=[]
    for j in [DEEP,SKEW]:
        cal=order_arrays(fetch(CERT,j))
        selected={}
        for alpha in ALPHA:
            nr=0
            for c in BUDGETS[j]:
                n,e,r=counts(cal,0.,c)
                evidence=log_value(e,n,alpha,c)
                passes=evidence>=-np.log(LEVEL)
                paths.append(dict(case=case_name(j),target_pct=100*alpha,quota=c,delta=LEVEL,
                      required_log_e=-np.log(LEVEL),log_e=evidence,passed=int(passes),
                      **metrics('cal_',cal,0.,c)))
                if not passes:break
                nr=c
            selected[alpha]=nr
        hold=order_arrays(fetch(HOLD,j))
        for alpha,nr in selected.items():
            values=metrics('hold_',hold,0.,nr)
            decisions.append(dict(case=case_name(j),target_pct=100*alpha,quota=nr,**values))
        for name,panel in [('cal',cal),('test',hold)]:
            for s in range(len(panel['score'])):
                # the first 12 columns are counts at the ordered budgets for this case
                vals=panel['bad'][s,list(BUDGETS[j])]
                streams.append(dict(case=case_name(j),split=name,stream=s,
                     **{f'errors_step_{q+1}':int(v) for q,v in enumerate(vals)}))
        del cal,hold
    save('confirm_paths',paths)
    save('confirm_selected',decisions)
    save('confirm_errors',streams)
    p=.21
    floor=p*p/3/((1-p)**2+p*p/3)
    print('binary floor',floor,'selected',decisions)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=7)
    ap.add_argument('--score-only',action='store_true')
    args=ap.parse_args()
    if not args.score_only:generate(args.jobs)
    confirm()
