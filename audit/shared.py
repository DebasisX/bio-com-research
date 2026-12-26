"""Reuse the frozen simulator and numerical kernel from the preceding studies."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / 'results'
sys.path.insert(0, str(HERE.parent / 'adaptive'))
from common import (B, M, base, collapse, draw_prob, geo, old, read_table,
                    seed_for, weighted_root, write_table)
from design import CASES

def intervals(diff, seed=7401):
    """Paired descriptive 95% percentile interval, resampling whole streams."""
    diff = np.asarray(diff)
    rng = np.random.default_rng(seed)
    idx = rng.integers(len(diff), size=(4000,len(diff)))
    return np.quantile(diff[idx].mean(axis=1), [.025,.975])


def rates(rows, arm, ref):
    obs = np.array([int(r[arm+'_wrong']) for r in rows])
    baseline = np.array([int(r[ref+'_wrong']) for r in rows])
    delta = 100*(obs-baseline)/M
    lo,hi = intervals(delta)
    return dict(arm=arm, wrong=obs.sum(), error_pct=100*obs.mean()/M,
                signed_pp=np.mean([float(x[arm+'_bias']) for x in rows]),
                oracle_pct=np.mean([float(x[arm+'_oracle']) for x in rows]),
                diff_pp=delta.mean(), lo_pp=lo, hi_pp=hi)


def measure(row, arm, z, truth, ties, oracle):
    assert np.all(np.isfinite(z)) and np.max(abs(z.sum(axis=1)-1)) < 1.e-10
    call = base.calls(z,ties)
    bad = call != truth
    row[arm+'_wrong'] = int(bad.sum())
    row[arm+'_bias'] = 100*(z.max(axis=1).mean()+bad.mean()-1)
    row[arm+'_oracle'] = 100*(1-oracle[np.arange(M),call]).mean()
