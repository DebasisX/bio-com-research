"""Check the fixed point, replay archived controls and reconstruct every audit table."""
from decimal import Decimal, localcontext
from fractions import Fraction
import math
import numpy as np

from shared import B, M, OUT, base, old, read_table
import hybrids as hy
import quota_audit as qa
from limits import ceiling
from mix_data import gate_bounds
from mixture import routed_limit
from verify_adaptive import equal


def check_limit():
    r = Fraction(0)
    for g in range(1, 7):
        r = ((7 + 93*r)/(79 + 21*r))**2
        assert 1/(1 + 3*r) == ceiling(Fraction(21, 100), 2, g)
    with localcontext() as ctx:
        ctx.prec = 70
        fixed = ((72 - Decimal(4596).sqrt())/42)**2
        x = Decimal(0)
        for _ in range(100):
            x = ((7 + 93*x)/(79 + 21*x))**2
        assert abs(x-fixed) < Decimal('1e-65')
        floor = 300*fixed/(1 + 3*fixed)
        six = Decimal(300*r.numerator)/(r.denominator + 3*r.numerator)
        assert round(floor-six, 10) == Decimal('0.0003889793')
        print(f'depth six {six:.12f}%, limiting floor {floor:.12f}%, gap {floor-six:.12f} pp')


def check_generator():
    for b in (2,3):
        states = []
        a = hy.generate(str(b)*4, .01, np.random.default_rng(700), states)
        b_ref = base.make_case(np.random.default_rng(700), b, 4, .01, M)
        for x, y in zip(a, b_ref[:3]):
            np.testing.assert_array_equal(x, y)
        np.testing.assert_array_equal(states[0]!=a[0], b_ref[3])
    # a single storage step perturbs routing and leaves the likelihoods intact
    sk = old.Recorded(8, M, .01)
    for tip in a[1]:
        sk.insert(tip)
    weights = np.ones((1,M))/M
    before = [np.array(x) for x in (sk.rep,sk.d,sk.post,sk.height,sk.hist)]
    fit = old.lambdas(sk,weights)[0]
    sk.corrupt(np.random.default_rng(12),.02)
    assert np.any(sk.rep != before[0]) and np.any(sk.d != before[1])
    for x,y in zip((sk.post,sk.height,sk.hist),before[2:]):
        np.testing.assert_array_equal(x,y)
    np.testing.assert_array_equal(fit,old.lambdas(sk,weights)[0])


def check_roots():
    star = {0:{3:2.},1:{3:1.},2:{3:1.},3:{0:2.,1:1.,2:1.}}
    gm = hy.geo(star,3)
    assert math.isclose(hy.distance_ratio(star,gm,(0,3,1.5,.5),np.zeros(3)),1/3)
    assert math.isclose(hy.blend_weight(1.,8**(1/8),8),.5)
    assert hy.blend_weight(0.,0.,8) > .5 > hy.blend_weight(0.,1.,8)
    rows = read_table(OUT/'hybrid_streams.csv.gz')
    idx = {(r['fan'],float(r['p']),int(r['stream'])):r for r in rows}
    assert len(idx) == len(rows) == 4608
    for fan,p,n in hy.PANELS:
        for i in range(n):
            r = idx[(fan,p,i)]
            if fan.isdigit():
                assert int(r['tips']) == math.prod(map(int,fan))
            assert 0 <= float(r['node_weight']) <= 1
            assert int(r['narrow']) <= int(r['local']) <= int(r['wide'])
            for name in ('anywhere','narrow','local','wide'):
                assert 0 <= int(r[name]) <= B
                src = 'node' if int(r[name])>B//2 else 'edge'
                for field in ('_wrong','_bias','_oracle'):
                    assert r[name+field] == r[src+field]
        equal([hy.trial((fan,p,0))],[idx[(fan,p,0)]])
    methods,choices = hy.summarize(rows)
    equal(methods,read_table(OUT/'hybrid_scores.csv'))
    equal(choices,read_table(OUT/'root_choices.csv'))
    count = 0
    for ref in read_table(qa.PRIOR/'support_streams.csv.gz'):
        if ref['case'] not in ('skew95','deep'):
            continue
        p = .01 if ref['case']=='skew95' else .21
        r = idx[(ref['case'],p,int(ref['stream']))]
        assert ref['eligible_draws'] == r['anywhere']
        for arm,source in [('replay','replay'),('edge','collapse'),('node','node3'),
                           ('anywhere','majority_node'),('bic','bic3')]:
            assert r[arm+'_wrong'] == ref[source+'_wrong']
            for a,b in [('_bias','_signed_pp'),('_oracle','_oracle_pct')]:
                assert abs(float(r[arm+a])-float(ref[source+b])) < 1.e-9
        count += 1
    assert count == 512
    print('4096 new streams, 512 archived controls, 26 panel replays checked')


def check_quotas():
    rows = read_table(OUT/'quota_streams.csv.gz')
    hold = read_table(qa.PRIOR/'held_streams.csv.gz')
    assert len(rows) == len(hold) == 4096
    for r,ref in zip(rows,hold):
        assert (r['regime'],r['stream']) == (ref['regime'],ref['stream'])
        if int(r['stream']) == 0:
            equal([qa.trace(ref)],[r])
        for arm in ('global','routed'):
            for field in ('_wrong','_calls'):
                assert r[arm+field] == ref[arm+'_5'+field]
        for arm in qa.POLICIES:
            d,w,e,n = [int(r[arm+'_'+x]) for x in ('disagree','disagree_wrong','wrong','calls')]
            assert 0 <= w <= d <= int(r['total_disagree'])
            assert 0 <= e-w <= n-d <= M-int(r['total_disagree'])
        assert int(r['cap980_wrong']) <= min(int(r[k+'_wrong']) for k in ('routed','refill'))
    equal(qa.summarize(rows),read_table(OUT/'quota_comparison.csv'))
    tests = read_table(qa.PRIOR/'quota_tests.csv')
    bounds = [gate_bounds(p)[1] for p in qa.RATES]
    for q in ((980,18),(1000,18)):
        for regime,n in zip(qa.NAMES,q):
            assert any(t['passed']=='1' and t['regime']==regime and int(t['quota'])==n
                       and float(t['target_pct'])==5 for t in tests)
        assert max(routed_limit(.05,q,w,bounds) for w in (0.,1.)) < .05
    print('4096 holdout records and the two 5% quota bounds checked')


if __name__ == '__main__':
    check_limit()
    check_generator()
    check_roots()
    check_quotas()
