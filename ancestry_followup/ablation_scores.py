import csv
import numpy as np
from design import *
from rank import pilot_data

def load_case(j):
    rows=[]
    for i in range(TRIALS):
        with np.load(PILOT/f'structure_{j}_{i}.npz') as f:rows.append(dict(f))
    return {k:np.stack([x[k] for x in rows]) for k in rows[0]}

def avg(x,cut):
    return np.mean(x[cut]) if cut.any() else ''

def calibration(conf,ok):
    bins=np.minimum((15*conf).astype(int),14)
    return np.abs(np.bincount(bins.ravel(),weights=(conf-ok).ravel())).sum()*100/conf.size

def report():
    reference={(r['case'],r['method']):r for r in csv.DictReader(open(ROOT/'reference'/'point_scores.csv'))}
    reg=np.array([int(u['switches']) for u in csv.DictReader(open(ROOT/'reference'/'skew_groups.csv'))])
    rows=[]
    positions=[]
    skew=[]
    changes=[]
    strata=[]
    outgroup=[]
    stream_scores=[]
    for j in [SKEW,1,2,0,5,6,DEEP]:
        name=case_name(j)
        raw=load_case(j)
        ref=raw['names'][0].tolist()
        assert (raw['names']==raw['names'][0]).all()
        labels=raw['draw_arms'][0]
        assert (raw['draw_arms']==labels).all()
        ix=ref.index('replay')
        ne=ref.index('expected')
        prev=raw['pred'][:,ne]
        replay=raw['pred'][:,ix]
        if j in (SKEW,DEEP):
            pilot=pilot_data(j,8)
            assert np.array_equal(pilot['act'],replay)
            np.testing.assert_allclose(pilot['mean'],raw['conf'][:,ix],atol=1.e-12,rtol=1.e-12)
        if j==SKEW:
            assert np.array_equal((prev!=replay).sum(axis=1),reg)
            assert (reg>0).sum()==8 and reg.sum()==73
        for m,tag in enumerate(ref):
            meta=dict(case=name,arm=tag)
            pred=raw['pred'][:,m]
            conf=raw['conf'][:,m]
            ok=raw['correct'][:,m]
            group=raw['root_diffs']
            cost=raw['oracle_cost'][:,m]
            miss=(~ok).sum(axis=1)
            diff=conf-ok
            err=100*miss.sum()/ok.size
            ece=calibration(conf,ok)
            signed=100*diff.mean()
            if tag in ('replay','expected'):
                r=reference[name,'mle' if tag=='replay' else 'expected']
                for key,n in [('error_pct',err),('signed_pp',signed),('ece_pp',ece)]:
                    assert abs(float(r[key])-n)<1e-8,(name,tag,key,r[key],n)
            stats=raw['stats'][:,labels==tag]
            assert stats.shape[1]==32
            a={key:stats[:,:,i] for i,key in enumerate(raw['fields'][0])}
            rows.append(dict(**meta,wrong=miss.sum(),error_pct=err,oracle_risk_pct=100*cost.mean(),
                   signed_pp=signed,ece_pp=ece,mean_k=raw['groups'].mean(),node_pct=100*a['node'].mean(),
                   collapsed_per_draw=a['collapsed'].mean(),internal_per_draw=a['nj_edges'].mean(),
                   group_offset=a['mean_offset'].mean(),mean_pair_distance=a['mean_dist'].mean(),height=a['h'].mean()))
            for i in range(TRIALS):
                stream_scores.append(dict(**meta,stream=i,wrong=miss[i],
                     signed_pp=100*diff[i].mean(),oracle_risk_pct=100*cost[i].mean(),
                     mean_h=a['h'][i].mean(),node_draws=int(a['node'][i].sum())))
            for label,sel in [('zero',group==0),('one',group==1),('multiple',group>1)]:
                strata.append(dict(**meta,founders_changed=label,n=sel.sum(),wrong=(~ok[sel]).sum(),
                         mean_conf_pct=100*avg(conf,sel) if sel.any() else '',
                         accuracy_pct=100*avg(ok,sel) if sel.any() else '',
                         contribution_pp=100*diff[sel].sum()/diff.size))
            if 'out_n' in a:
                t=int(a['out_n'].sum())
                outgroup.append(dict(**meta,outgroup_events=t,frequency_pct=100*t/(B*ok.size),
                    mean_conf=100*a['out_conf'].sum()/t if t else '',
                    true_prob_pct=100*a['out_true'].sum()/t if t else '',
                    accuracy_pct=100*a['out_correct'].sum()/t if t else '',
                    draw_gap_pp=100*(a['out_conf'].sum()-a['out_correct'].sum())/(B*ok.size)))
            if j!=SKEW:continue
            switched=(prev!=replay)
            changes.append(dict(arm=tag,wrong=int(miss.sum()),rescued_73=int((switched&ok).sum()),
                     new_vs_replay=int(((~ok)&raw['correct'][:,ix]).sum()),
                     remaining_in_8=miss[reg>0].sum(),other_120=miss[reg==0].sum(),
                     wrong_at_dominant_change=int((~ok&raw['dominant']).sum())))
            for idx in range(TRIALS):
                subset={k:float(a[k][idx].mean()) for k in ['mean_offset','mean_dist','h','dom_height','majority_w','minor_gap']}
                positions.append(dict(arm=tag,stream=idx,original_switches=reg[idx],wrong=miss[idx],
                        **{k:int(a[k][idx].sum()) for k in ['crown','stem','minor_path','node','cherry']},**subset))
            for sub,mask in [('original_8',reg>0),('other_120',reg==0),('all',reg>=0)]:
                skew.append(dict(arm=tag,subset=sub,streams=int(mask.sum()),draws=B*mask.sum(),
                        wrong=miss[mask].sum(),any_crown=int(a['crown'][mask].any(axis=1).sum()),
                        majority_crown=int((a['crown'][mask].sum(axis=1)>B/2).sum()),
                        majority_away=int((a['minor_path'][mask].sum(axis=1)<B/2).sum()),
                        **{k:float(a[k][mask].mean()) for k in ['crown','stem','minor_path','node','cherry','mean_offset','mean_dist','h','dom_height','majority_w','minor_gap']}))
    for n,r in [('structure',rows),('skew_draw_counts',positions),('skew_position',skew),('skew_switches',changes),
                ('founder_strata',strata),('outgroups',outgroup),('structure_trials',stream_scores)]:
        save(n,r)

if __name__=='__main__':report()
