"""Evaluate which sites to accept at fixed symbol choices."""
import csv
from design import *

def pilot_data(j,k):
    rec=[]
    for i in range(TRIALS):
        with np.load(PILOT/f'p_{j}_{k}_{i}.npz') as f:rec.append(dict(f))
    return {key:np.stack([v[key] for v in rec]) for key in rec[0]}

def load_split(seed,j,keys):
    fns=sorted(PILOT.glob(f's_{seed}_{j}_*.npz'))
    rows=[]
    for i,fn in enumerate(fns):
        assert int(fn.stem.split('_')[-1])==i*16
        with np.load(fn) as f: rows.append({key:f[key] for key in keys})
    data={k:np.concatenate([r[k] for r in rows]) for k in keys}
    assert len(data['mean'])==(N_TEST if seed==TEST else N_CAL)
    return data

def scores(data):
    m=data['mean']
    s=data['sd']
    delta=Z*data['h'].std(axis=1,ddof=1)[:,None]
    return dict(mean=m,minus_sd=m-GAMMA*s,geometric=np.exp(data['logmean']),
                height=.25+(m-.25)*np.exp(-delta),
                minus_half_sd=m-.5*s,minus_2sd=m-2*s)

def old_accepted(d):
    with open(ROOT/'reference'/'per_stream_trials.csv') as f:
        rows=[x for x in csv.DictReader(f) if x['case']=='deep' and x['protocol']=='per_stream'
              and x['target_pct']=='5.0']
    assert [int(x['trial']) for x in rows]==list(range(TRIALS))
    threshold=np.array([float(x['threshold'] or 'inf') for x in rows])
    sel=d['mean']>=threshold[:,None]
    assert np.array_equal(sel.sum(axis=1),[int(x['accepted']) for x in rows])
    assert np.array_equal((sel&d['bad']).sum(axis=1),[int(x['errors']) for x in rows])
    np.testing.assert_allclose((sel*d['risk']).sum(axis=1),[float(x['oracle_expected_errors']) for x in rows],atol=1.e-10)
    assert sel.sum()==633
    return threshold,sel

def select(scores,n):
    ids=np.argsort(-scores.ravel(),kind='stable')[:n]
    s=np.zeros(scores.size,bool)
    s[ids]=True
    return s.reshape(scores.shape)

def aurc(score,risk,error):
    # equal scores use their group-average error at every rank in the tie
    ids=np.argsort(-score.ravel(),kind='stable')
    s=score.ravel()[ids]
    starts=np.r_[0,np.flatnonzero(s[:-1]!=s[1:])+1]
    size=np.diff(np.r_[starts,len(s)])
    def area(values):
        val=np.repeat(np.add.reduceat(values.ravel()[ids].astype(float),starts)/size,size)
        return 100*(np.cumsum(val)/np.arange(1,len(val)+1)).mean()
    return area(risk),area(error)

def evaluate(d,k,previous,tag,score,n,baseline,oracle=False):
    s=select(score,n)
    use=d['risk'] if not oracle else d['best']
    count=int(s.sum())
    return dict(k=k,method=tag,n=count,streams=int(s.any(axis=1).sum()),overlap_prior=int((s&previous).sum()),
                overlap_mean=int((s&baseline).sum()),risk_pct=100*use[s].mean(),
                expected_errors=use[s].sum(),empirical_pct='' if oracle else 100*d['bad'][s].mean(),
                mean_pred_risk_pct='' if oracle else 100*(1-d['mean'][s]).mean(),
                oracle_symbol_cost_pp=100*(use[s]-d['best'][s]).mean(),
                within_draw_sd_pp='' if oracle else 100*d['sd'][s].mean())

def replay():
    d0=pilot_data(DEEP,8)
    tau,sel=old_accepted(d0)
    rows=[]
    areas=[]
    entries=[]
    for k in (8,16,32):
        d=d0 if k==8 else pilot_data(DEEP,k)
        np.testing.assert_array_equal(d0['truth'],d['truth'])
        np.testing.assert_allclose(d0['best'],d['best'])
        np.testing.assert_allclose(d['support'].mean(axis=1),d['mean'])
        scoreset=scores(d)
        scoreset['oracle_rank_fixed_symbols']=1-d['risk']
        scoreset['oracle']=1-d['best']
        for name,values in scoreset.items():
            oracle=name=='oracle'
            a,b=aurc(values,d['best'] if oracle else d['risk'],d['bad'])
            areas.append(dict(k=k,method=name,groups=d['k'].mean(),oracle_aurc_pct=a,
                              empirical_aurc_pct='' if oracle else b,
                              forced_risk_pct=100*(d['best'] if oracle else d['risk']).mean(),
                              forced_error_pct='' if oracle else 100*d['bad'].mean()))
            for n in NC:
                baseline=select(d['mean'],n)
                rows.append(evaluate(d,k,sel,name,values,n,baseline,oracle))
        if k==8:
            rows.append(evaluate(d,k,sel,'adaptive_selection',sel.astype(float),633,select(d['mean'],633)))
    save('ranking',rows)
    save('aurc',areas)
    for i in range(TRIALS):
        rowsel=sel[i]
        z=d0['mean'][i]
        p=d0['risk'][i]
        entries.append(dict(stream=i,qualifies=int(np.isfinite(tau[i])),cutoff=tau[i] if np.isfinite(tau[i]) else '',
                    called=int(rowsel.sum()),wrong=int(d0['bad'][i,rowsel].sum()),
                    fitted_height=d0['hfit'][i],draw_height=d0['h'][i].mean(),
                    sd_h=d0['h'][i].std(ddof=1),height_error=d0['hfit'][i]-TRUE_H,
                    overconfidence_pp=100*(p+z-1).mean(),
                    best_5_bias_pp=100*(p+z-1)[select(z,5)].mean(),
                    called_bias_pp=100*(p+z-1)[rowsel].mean() if rowsel.any() else '',
                    top633=int(select(d0['mean'],633)[i].sum())))
    save('height_by_stream',entries)
    groups=[]
    for label,group in [('active',[r for r in entries if r['called']]),('inactive',[r for r in entries if not r['called']]),
                        ('qualified',[r for r in entries if r['qualifies']]),('failed',[r for r in entries if not r['qualifies']])]:
        groups.append(dict(group=label,streams=len(group),true_height=TRUE_H,
                     below_true=sum(r['height_error']<0 for r in group),calls=sum(r['called'] for r in group),
                     top633=sum(r['top633'] for r in group),
                     **{key:np.mean([r[key] for r in group]) for key in
                        ('fitted_height','draw_height','sd_h','height_error','overconfidence_pp','best_5_bias_pp')}))
    save('height_summary',groups)
    # quantify the effect of thresholding on different site sets
    diagnostics=[]
    oldsel=sel
    glob=select(d0['mean'],633)
    for key,ss in [('both',oldsel&glob),('adaptive_only',oldsel&~glob),('global_only',glob&~oldsel)]:
        diagnostics.append(dict(group=key,n=ss.sum(),wrong=d0['bad'][ss].sum(),
             risk_pct=d0['risk'][ss].mean()*100,predicted_risk_pct=100*(1-d0['mean'][ss]).mean()))
    save('overlap',diagnostics)

if __name__=='__main__':replay()
