"""Eight-site lesson and a full-size check against release v1.0.0.

Run python3 /path/to/TraceAncestry.py /path/to/bio-com-research
after running (cd ancestry_followup/baseline && sh build.sh) in the release.
Imports the release functions without modifying them. No network access.
"""
from pathlib import Path
import sys
import csv
import gzip
import numpy as np

repo = Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
if not (repo/'ancestry_followup/baseline/jc69.so').is_file():
    sys.exit("Run (cd ancestry_followup/baseline && sh build.sh) from the repository root first.")
sys.path.insert(0, str(repo/'adaptive'))
import mix_data as mix
from design import base, old, draw_prob, all_draws
from kernel import estimate
from memory import Memory

def letters(row):
    return ''.join('ATGC'[int(x)] for x in row)

def tiny():
    m, p = 8, .01
    rng = np.random.default_rng(115)
    root, tips, truth_model, mask = base.make_case(rng, 2, 2, p, m)
    print('truth', letters(root), 'tips', [letters(x) for x in tips])
    print('oracle at site 1', truth_model[1], 'first founder differs', mask)
    sk = old.Recorded(8, m, p, audit=True)
    for tip in tips:
        sk.insert(tip)
        print('after', letters(tip), 'sizes', sk.size, 'height', sk.height)
    print('merge cutoff', sk.close, 'representative distances', sk.d)
    print('soft group at site 1', sk.post[2][1])
    print('histogram at site 1', sk.hist[2][1])
    i, j = np.triu_indices(len(sk.post), 1)
    a = np.asarray(sk.post)
    z = 4*np.einsum('lma,lma->lm',a[i],a[j])-1
    print('pair order',list(zip(i.tolist(),j.tolist())), 'contrasts', z)
    # one uniform diagnostic fit, separate from the 32 weighted draws
    w = np.full((1,m), 1/m)
    print('lambda, iterations, flags',estimate(z,w))
    d = old.lambdas(sk,w)[0][0]
    g, split = old.graph_root(sk,d,np.random.default_rng(99))
    q, h = draw_prob(g,split,sk.post,sk.height)
    print('distance',d,'graph',g,'split',split,'height',h)
    print('single fit',q)
    print('first partial message',base.message(sk.post[0],g[0][3])[1])
    # same weighting as paired.weights, with the site count changed to 8
    rng = np.random.default_rng(314)
    w = rng.exponential(size=(32,m))
    w /= w.sum(axis=1,keepdims=True)
    print('first weights',w[0])
    cube, heights = all_draws(sk,w,rng)
    scores = cube.mean(axis=0)
    # random tie breakers for clock minima must use the same generator state
    replay = np.random.default_rng(314)
    replay.exponential(size=(32,m))
    paired = old.predict(sk,w,replay)[0]
    np.testing.assert_allclose(scores,paired,atol=1.e-12)
    calls = base.calls(scores,rng.random((m,4)))
    confidence = scores[np.arange(m),calls]
    keep = confidence>=.95
    print('first draw',cube[0,1], 'heights min/max',heights.min(),heights.max())
    print('mean of 32',scores)
    print('calls',letters(calls),'confidences',confidence)
    print('rank',np.argsort(-confidence,kind='stable'))
    print('95 percent',''.join(x if k else '?' for x,k in zip(letters(calls),keep)))
    print('wrong, accepted',int(((calls!=root)&keep).sum()),int(keep.sum()))
    print('oracle expected wrong', (1-truth_model[np.arange(m),calls])[keep].sum())
    np.testing.assert_equal(letters(root),'GACGGTCG')
    assert sk.size==[1,1,2]
    # demonstrate the released encoder with a known, single storage fault
    mem = Memory()
    payload = np.stack([keep, calls&1, calls>>1],axis=1).astype(np.uint8).ravel()
    code = mem.encode(payload)
    noisy=code.copy()
    noisy[0,mem.data[0]] ^= 1
    print('payload',payload,'first data bit index',mem.data[0],
          'syndrome indices',np.flatnonzero(mem.syndrome(noisy)[0]))
    mem.refresh(noisy)
    print('restored',bool(np.array_equal(noisy,code)))
    assert np.array_equal(noisy,code)

def matched():
    with gzip.open(repo/'adaptive/results/held_streams.csv.gz','rt') as f:
        refs = {x['regime']:x for x in csv.DictReader(f) if x['stream']=='0'}
    for i,label in enumerate(mix.NAMES):
        s = mix.one(mix.HOLD,i,0)
        q = (1000,18)[s['gate']]
        ref = refs[label]
        bad = int(s['bad'][:q].sum())
        risk = s['risk'][:q].sum()
        assert abs(s['gate_score']-float(ref['gate_score'])) < 1.e-10
        assert q == int(ref['routed_5_calls']) and bad == int(ref['routed_5_wrong'])
        assert abs(risk-float(ref['routed_5_cost'])) < 1.e-8
        print(label,s['gate_score'],s['gate'],'calls',q,'wrong',bad,
              'expected wrong',risk,'first/last selected',s['score'][[0,q-1]])
    print('Both archived stream-zero records match.')

if __name__=='__main__':
    np.set_printoptions(precision=8,suppress=True)
    tiny()
    matched()
