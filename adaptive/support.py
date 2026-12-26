"""Separate validation after inspecting the degree-four eligibility rates."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

from common import B, CASES, M, OUT, write_table
from roots import trial

SEED = 780211
N = 256
ARMS = ("replay", "collapse", "node3", "bic4", "bic3", "majority_node", "majority_bic")


def choose(records):
    tab = {r["arm"]: r for r in records}
    # a majority of draws has at least one contracted multifurcation
    eligible = int(tab["collapse"]["eligible4"]) > B // 2
    tab["majority_node"] = tab["node3" if eligible else "collapse"]
    tab["majority_bic"] = tab["bic3" if eligible else "collapse"]
    return tab, eligible


def one(task):
    data, eligible = choose(trial(task))
    row = dict(case=data["replay"]["case"], stream=task[2], majority=int(eligible),
               eligible_draws=data["collapse"]["eligible4"])
    for arm in ARMS:
        for field in ["wrong", "signed_pp", "oracle_pct"]:
            row[arm+"_"+field] = data[arm][field]
    return row


def summarize(rows):
    summary = []
    for name in CASES:
        part = [r for r in rows if r["case"] == name]
        n = len(part)
        assert n > 0
        idx = np.random.default_rng([13928, CASES[name]]).integers(0, n, size=(4000, n))
        for arm in ARMS:
            def get(field):
                return np.array([float(r[arm+"_"+field]) for r in part])
            err = get("wrong")
            if arm == "replay":
                ref = err
            diff = 100*(err-ref)/M
            lo, hi = np.quantile(diff[idx].mean(axis=1), [.025, .975])
            summary.append(dict(case=name, streams=n, arm=arm, majority_streams=sum(int(r["majority"]) for r in part),
                    wrong=int(err.sum()), observed_pct=100*err.mean()/M, signed_pp=get("signed_pp").mean(),
                    oracle_pct=get("oracle_pct").mean(), delta_pp=diff.mean(), lo_pp=lo, hi_pp=hi))
    return summary


def run(jobs, out):
    records = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for name, j in CASES.items():
            data = list(pool.map(one, [(SEED, j, i) for i in range(N)], chunksize=3))
            print(name, sum(x["majority"] for x in data), [sum(x[a+"_wrong"] for x in data) for a in ARMS], flush=True)
            records.extend(data)
    write_table("support_streams.csv.gz", records, out)
    write_table("support_scores.csv", summarize(records), out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=6)
    p.add_argument("--out", type=Path, default=OUT)
    args = p.parse_args()
    run(args.jobs, args.out)
