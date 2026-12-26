"""Risk control for two stream types with an imperfect independent gate."""
import argparse
import math
from pathlib import Path
import numpy as np

from common import M, OUT, write_table
from mix_data import (CACHE, CAL, HOLD, LEVEL, NAMES, N_CAL, N_HOLD, QUOTAS,
                      RATES, RESERVE, TARGETS, gate_bounds, load)
from ltt import log_value


def calibration(panel):
    records = []
    decisions = []
    selected = {target: [] for target in TARGETS}
    for r, d in enumerate(panel):
        err = d["errors"]
        assert err.shape == (N_CAL, len(QUOTAS[r]))
        for i, y in enumerate(err):
            records.append(dict(regime=NAMES[r], stream=i, gate_score=d["gate_score"][i],
                         **{"step_"+str(t+1): v for t, v in enumerate(y)}))
        for target in TARGETS:
            last = 0
            for j, q in enumerate(QUOTAS[r]):
                e = err[:, j]
                evidence = log_value(e, np.full(len(e), q), target-RESERVE, q)
                passed = evidence >= -math.log(LEVEL)
                decisions.append(dict(regime=NAMES[r], target_pct=100*target,
                           budget_pct=100*(target-RESERVE), quota=q, streams=len(e),
                           errors=int(e.sum()), observed_pct=100*e.mean()/q,
                           log_e=evidence, required_log_e=-math.log(LEVEL), passed=int(passed)))
                if not passed:
                    break
                last = q
            selected[target].append(last)
    return selected, records, decisions


def routed_limit(target, q, share, error_bounds):
    # valid on the simultaneous calibration event. bound the fraction of answers
    # attributable to routing errors, including unequal quotas.
    weights = np.array([share, 1-share])
    delta = np.asarray(error_bounds)
    quota = np.asarray(q)
    good = weights @ ((1.-delta)*quota)
    bad = weights @ (delta*quota[::-1])
    if good <= 0:
        return 1. if bad > 0 else None
    a = target - RESERVE
    return a + (1-a)*bad/(good+bad)


def gate_summary(cal, hold):
    rows = []
    for r in (0, 1):
        mu, delta = gate_bounds(RATES[r])
        for name, d in [("calibration", cal[r]), ("holdout", hold[r])]:
            x = d["gate_score"]
            rows.append(dict(regime=NAMES[r], split=name, streams=len(x), expected=mu,
                       minimum=x.min(), mean=x.mean(), maximum=x.max(),
                       misroutes=int((d["gate"] != r).sum()), hoeffding=delta))
    return rows


def limits(selected):
    rows = []
    delta = [gate_bounds(p)[1] for p in RATES]
    for target, q in selected.items():
        for share in [0., .1, .5, .9, 1.]:
            bound = routed_limit(target, q, share, delta)
            rows.append(dict(target_pct=100*target, share_easy=share, easy_quota=q[0],
                       deep_quota=q[1], upper_pct="" if bound is None else 100*bound,
                       passes=int(bound is not None and bound <= target)))
    return rows


def quotas_matched(score, total):
    # stable tie order by column rank within a stream, then stream id
    n, m = score.shape
    full, extra = divmod(total, n)
    equal = np.full(n, full)
    if extra:
        equal[np.argsort(-score[:, full], kind="stable")[:extra]] += 1
    if total:
        ids = np.argsort(-score.ravel(), kind="stable")[:total]
        glob = np.bincount(ids // m, minlength=n)
    else:
        glob = np.zeros(n, dtype=int)
    assert glob.sum() == equal.sum() == total
    return equal, glob


def evaluate(held, selected):
    # interleave the two equally sized test panels and reveal labels for scoring only
    def join(key):
        x = np.stack([d[key] for d in held], axis=1)
        return x.reshape((2*N_HOLD,) + x.shape[2:])
    gate = join("gate")
    score = join("score")
    assert np.all(score[:, :-1] >= score[:, 1:])
    bad = np.pad(np.cumsum(join("bad"), axis=1, dtype=int), ((0,0),(1,0)))
    risk = np.pad(np.cumsum(join("risk"), axis=1), ((0,0),(1,0)))
    idx = np.arange(len(gate))
    info = [dict(stream=i//2, regime=NAMES[i%2], gate_score=z, route=NAMES[gate[i]])
            for i,z in enumerate(join("gate_score"))]
    rows = []
    for target, q in selected.items():
        routed = np.array(q)[gate]
        equal, glob = quotas_matched(score, int(routed.sum()))
        for policy, count in [("routed", routed), ("equal_rank", equal), ("global", glob)]:
            errors = bad[idx, count]
            costs = risk[idx, count]
            stem = policy + "_" + str(round(100*target))
            for i, item in enumerate(info):
                item[stem+"_calls"] = count[i]
                item[stem+"_wrong"] = errors[i]
                item[stem+"_cost"] = costs[i]
            for group, sel in [("all", idx), ("easy", idx[::2]), ("deep", idx[1::2])]:
                total = int(count[sel].sum())
                wrong = int(errors[sel].sum())
                rows.append(dict(target_pct=100*target, policy=policy, regime=group,
                         streams=len(sel), calls=total, wrong=wrong,
                         coverage_pct=100*total/(len(sel)*M),
                         observed_pct=100*wrong/total if total else "",
                         oracle_pct=100*costs[sel].sum()/total if total else ""))
    return rows, info


def run(src, out):
    cal = [load(CAL,r,src) for r in (0,1)]
    selected, records, decisions = calibration(cal)
    print("ordered quota decisions", selected)
    write_table("calibration_streams.csv.gz", records, out)
    write_table("quota_tests.csv", decisions, out)
    write_table("mixture_bounds.csv", limits(selected), out)
    held = [load(HOLD,r,src) for r in (0,1)]
    write_table("gate.csv", gate_summary(cal, held), out)
    scores, info = evaluate(held, selected)
    write_table("held_streams.csv.gz", info, out)
    write_table("mixture_scores.csv", scores, out)
    for row in scores:
        if row["regime"] == "all":
            print(row)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=CACHE)
    p.add_argument("--out", type=Path, default=OUT)
    args = p.parse_args()
    run(args.cache, args.out)
