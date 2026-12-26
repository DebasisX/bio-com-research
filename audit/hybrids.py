"""Change the root and descendant arities separately. No latent labels enter the selectors."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import math
import numpy as np
from shared import (B, M, CASES, OUT, base, collapse, draw_prob, geo, measure,
                    old, rates, seed_for, weighted_root, write_table)
from roots import best_vertex, penalized, variance, FLOOR
from support import SEED as ARCHIVE

SEED = 471103
MAIN = ('2222','2333','3222','3333')
MATCHED = ('2332','3223','2323','3232')
PANELS = ([(s,.01,256) for s in MAIN+MATCHED] +
          [(s,p,128) for p in (.03,.06,.10,.15) for s in MAIN] +
          [('skew95',.01,256), ('deep',.21,256)])
ARMS = ('replay','edge','node','anywhere','local','narrow','wide','bic','blend')


def generate(fan, p, rng, founders=None):
    root = rng.integers(0,4,M,dtype=np.uint8)
    leaves = []
    step = -math.log1p(-4*p/3)
    def visit(x, depth):
        if depth == len(fan):
            leaves.append(x)
            return base.EYE[x]
        sub = []
        for _ in range(int(fan[depth])):
            changes = rng.integers(1,4,M,dtype=np.uint8)
            y = (x + changes*(rng.random(M)<p))%4
            if depth == 0 and founders is not None:
                founders.append(y)
            sub.append((visit(y, depth+1),step))
        return base.combine(sub)
    oracle = visit(root,0)
    return root, np.array(leaves)[rng.permutation(len(leaves))], oracle


def inputs(fan,p,i):
    if fan in ('skew95','deep'):
        j = CASES[fan]
        root,tips,oracle,ties,_,_,w = old.data_for(j,i,ARCHIVE)
        return root,tips,oracle,ties,w,seed_for(ARCHIVE,j,i,len(tips))
    key = [SEED,int(fan),round(p*100),i]
    rng = np.random.default_rng(key)
    root,tips,oracle = generate(fan,p,rng)
    return root,tips,oracle,rng.random((M,4)),old.weights(rng),key+[988]


def distance_ratio(tree, geometry, edge, heights):
    """Shortest path to any internal vertex divided by fitted clock height."""
    a,b,x,y = edge
    k = len(heights)
    dist = geometry[0]
    height = np.mean(np.minimum(dist[a]+x,dist[b]+y)+heights)
    # any path to an internal vertex must go through an endpoint of the edge
    gap = min(x if a>=k else math.inf, y if b>=k else math.inf)
    return gap/max(float(height),1.e-15)


def blend_weight(edge_loss, node_loss, k):
    # exp(-BIC/2) weight with equal prior model weights
    delta = k*(math.log(max(node_loss,FLOOR))-math.log(max(edge_loss,FLOOR))) - math.log(k)
    return math.exp(-float(np.logaddexp(0., .5*delta)))


def root_scores(sk, weights, key):
    k = len(sk.post)
    assert k >= 2
    rng, re, rn = [np.random.default_rng(key) for _ in range(3)]
    scores = {a:np.zeros((M,4)) for a in ('replay','edge','node','bic','blend')}
    gaps, mixture = [], []
    any_count = bic_count = 0
    for mat,w in zip(old.lambdas(sk,weights)[0],weights):
        g,s = old.graph_root(sk,mat,rng)
        scores['replay'] += draw_prob(g,s,sk.post,sk.height)[0]
        tree,_,_ = collapse(g,sk.post,w)
        any_count += any(len(adj)>=4 for adj in tree.values())
        gm = geo(tree,k)
        edge = weighted_root(tree,gm,sk.height,np.ones(k)/k,re)
        vertex = best_vertex(tree,gm[0],sk.height,3,rn)
        gap = distance_ratio(tree,gm,edge,sk.height)
        gaps.append(gap)
        pe = draw_prob(tree,edge,sk.post,sk.height)[0]
        loss = variance(gm[0],sk.height,edge)
        _, choose_node = penalized(edge,loss,vertex,k,math.log(k))
        bic_count += choose_node
        if vertex is not None:
            pn = draw_prob(tree,vertex[0],sk.post,sk.height)[0]
            weight = blend_weight(loss,vertex[1],k)
        else:
            pn,weight = pe,0.
        mixture.append(weight)
        scores['edge'] += pe
        scores['node'] += pn
        scores['bic'] += pn if choose_node else pe
        scores['blend'] += weight*pn + (1-weight)*pe
    for a in scores:
        scores[a] /= B
    counts = {'anywhere':any_count, 'local':sum(x<=1/16 for x in gaps),
              'narrow':sum(x<=1/32 for x in gaps),'wide':sum(x<=1/8 for x in gaps)}
    for tag,count in counts.items():
        scores[tag] = scores['node' if count > B//2 else 'edge']
    return scores, dict(**counts,bic_draws=bic_count,node_weight=np.mean(mixture))


def trial(task):
    fan,p,i = task
    truth,tips,oracle,ties,wt,key = inputs(fan,p,i)
    sk = old.Recorded(8,M,p)
    for tip in tips:
        sk.insert(tip)
    pred,counts = root_scores(sk,wt,key)
    row = dict(fan=fan,p=p,stream=i,tips=len(tips),k=len(sk.post),**counts)
    for a in ARMS:
        measure(row,a,pred[a],truth,ties,oracle)
    return row


def summarize(records):
    methods, decisions = [], []
    for fan,p,n in PANELS:
        block = [r for r in records if r['fan']==fan and float(r['p'])==p]
        assert len(block)==n
        info = dict(fan=fan,p=p,streams=n,tips=block[0]['tips'])
        stat = dict(info)
        for key in ('anywhere','local','narrow','wide','bic_draws'):
            z = np.array([int(r[key]) for r in block])
            stat[key+'_triggered'] = int((z>B//2).sum())
            stat[key+'_draw_pct'] = 100*z.mean()/B
            stat[key+'_near_half'] = int((np.abs(z-B//2)<=2).sum())
        stat['mean_node_weight'] = np.mean([float(r['node_weight']) for r in block])
        decisions.append(stat)
        for a in ARMS:
            methods.append(dict(**info,**rates(block,a,'anywhere')))
    return methods,decisions


def main(jobs):
    rows = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for fan,p,n in PANELS:
            block = list(pool.map(trial,[(fan,p,i) for i in range(n)],chunksize=4))
            print(fan,p,'any/local',[sum(r[k]>B//2 for r in block) for k in ('anywhere','local')],
                  'errors',[sum(r[k+'_wrong'] for r in block) for k in ARMS],flush=True)
            rows.extend(block)
    methods,decisions = summarize(rows)
    write_table('hybrid_streams.csv.gz',rows,OUT)
    write_table('hybrid_scores.csv',methods,OUT)
    write_table('root_choices.csv',decisions,OUT)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=7)
    main(parser.parse_args().jobs)
