"""Fast checks against compressed stream-level results, plus independent spot checks."""
import math
import numpy as np

from common import B, CASES, M, OUT, S, SKEW, DEEP, read_table
import limits
import roots
import support
import mix_data as mix
import mixture
from design import BETS


def equal(actual, saved):
    assert len(actual) == len(saved), (len(actual), len(saved))
    for row, ref in zip(actual, saved):
        assert set(row) == set(ref)
        for key, value in row.items():
            if str(value) == ref[key]:
                continue
            assert math.isclose(float(value), float(ref[key]), abs_tol=1.e-9, rel_tol=1.e-10), (key, value, ref[key])


def check_tree():
    # fit on two stars with equal terminal distances or a single long arm
    for degree in (3, 4):
        for long in (1., 2.):
            g = {i: {degree: 1. if i else long} for i in range(degree)}
            g[degree] = {i: g[i][degree] for i in range(degree)}
            opts, available = roots.choices(g, np.zeros(degree),
                                             [np.random.default_rng(i) for i in range(3)])
            assert available == (degree == 4)
            assert opts["bic4"][1] == (available and long == 1.)
            assert opts["bic3"][1] == (long == 1.)
            assert opts["aic3"][1] == (long == 1.)
            d = roots.geo(g, degree)[0]
            assert roots.variance(d, np.zeros(degree), opts["collapse"][0]) < 1.e-16
    for penalty in (2., math.log(8)):
        v = ((1, 2, 0., 1.), 1.)
        for h in (-.00001, .00001):
            _, node = roots.penalized((1, 2, .3, .7), math.exp(-(penalty+h)/8), v, 8, penalty)
            assert node == (h < 0)
    streams = read_table(OUT/"root_streams.csv.gz")
    table = roots.summarize(streams)
    equal(table, read_table(OUT/"root_scores.csv"))
    assert roots.check_reference(table) == 30
    for seed, j, label in [(S, SKEW, "pilot"), (roots.FRESH, DEEP, "replication")]:
        ref = [r for r in streams if r["panel"] == label and r["case"] == roots.case_name(j) and r["stream"] == "0"]
        equal(roots.trial((seed, j, 0)), ref)
    rows = read_table(OUT/"support_streams.csv.gz")
    assert len(rows) == support.N*len(CASES)
    for r in rows:
        maj = int(r["eligible_draws"]) > B//2
        assert int(r["majority"]) == int(maj)
        for arm, source in [("majority_node", "node3"), ("majority_bic", "bic3")]:
            for key in ["wrong", "signed_pp", "oracle_pct"]:
                assert r[arm+"_"+key] == r[(source if maj else "collapse")+"_"+key]
    equal(support.summarize(rows), read_table(OUT/"support_scores.csv"))
    print("root candidates, 30 prior controls, and", len(rows), "new streams checked")


def check_gate():
    x = np.random.default_rng(123).integers(0, 4, (64, 64))
    expected = (x[:, None, :] != x[None, :, :]).sum() / (64*63*64)
    assert abs(expected - mix.mismatch(x)) < 1.e-14
    assert mix.mismatch(np.zeros_like(x)) == 0.
    assert abs(mix.mismatch(np.arange(64)[:, None] % 4)-48/63) < 1.e-14
    for p in mix.RATES:
        mu, bound = mix.gate_bounds(p)
        channel = np.full((4,4), p/3.)
        np.fill_diagonal(channel, 1-p)
        alt = np.mean([1-np.linalg.matrix_power(channel, 2*d.bit_length())[0,0] for d in range(1,64)])
        assert abs(alt-mu) < 1.e-13
        assert bound < 2.e-9
    scores = np.array([[.99,.95,.7,.5], [.98,.96,.94,.9], [.89,.87,.86,.85]])
    equal_rank, glob = mixture.quotas_matched(scores, 8)
    assert equal_rank.tolist() == [2,3,3]
    assert glob.tolist() == [2,4,2]
    # exchangeable streams with known error risks can have a better global allocation
    risks = 1. - scores
    assert np.sort(risks.ravel())[:6].sum() < risks[:, :2].sum()


def check_calibration():
    rows = read_table(OUT/"calibration_streams.csv.gz")
    tests = read_table(OUT/"quota_tests.csv")
    selected = {t: [] for t in mix.TARGETS}
    assert len(rows) == 2*mix.N_CAL
    checked = 0
    for r, name in enumerate(mix.NAMES):
        block = [x for x in rows if x["regime"] == name]
        assert [int(x["stream"]) for x in block] == list(range(mix.N_CAL))
        sample = mix.one(mix.CAL, r, 0)
        assert sample["errors"].tolist() == [int(block[0]["step_"+str(k+1)]) for k in range(len(mix.QUOTAS[r]))]
        for target in mix.TARGETS:
            use = [z for z in tests if z["regime"] == name and float(z["target_pct"]) == target*100]
            last = 0
            for i, z in enumerate(use):
                q = mix.QUOTAS[r][i]
                assert int(z["quota"]) == q
                counts = np.array([int(x["step_"+str(i+1)]) for x in block])
                assert int(z["errors"]) == counts.sum()
                a = target - mix.RESERVE
                freq = np.bincount(counts, minlength=q+1)
                values = [np.log(1+eta*(a-np.arange(q+1)/q)/(1-a))@freq for eta in BETS]
                evidence = np.logaddexp.reduce(values)-math.log(len(values))
                assert abs(evidence-float(z["log_e"])) < 2.e-9
                ok = evidence >= -math.log(mix.LEVEL)
                assert int(z["passed"]) == int(ok)
                checked += 1
                if not ok:
                    assert i == len(use)-1
                else:
                    last = q
            assert len(use) == len(mix.QUOTAS[r]) or use[-1]["passed"] == "0"
            selected[target].append(last)
    assert checked == len(tests)
    equal(mixture.limits(selected), read_table(OUT/"mixture_bounds.csv"))
    print("independent calibration paths checked", checked, selected)
    return selected


def check_holdout(selected):
    data = read_table(OUT/"held_streams.csv.gz")
    scores = read_table(OUT/"mixture_scores.csv")
    assert len(data) == 2*mix.N_HOLD
    for i, name in enumerate(mix.NAMES):
        d = mix.one(mix.HOLD, i, 0)
        assert int(d["gate"]) == mix.NAMES.index(data[i]["route"])
        assert abs(d["gate_score"] - float(data[i]["gate_score"])) < 1.e-13
        for target, qs in selected.items():
            q = qs[d["gate"]]
            assert int(d["bad"][:q].sum()) == int(data[i][f"routed_{round(target*100)}_wrong"])
    for target, qs in selected.items():
        assert all(int(x[f"routed_{round(target*100)}_calls"]) == qs[mix.NAMES.index(x["route"])] for x in data)
        totals = set()
        for row in scores:
            if float(row["target_pct"]) != target*100:
                continue
            stem = row["policy"] + "_" + str(round(target*100))
            block = [d for d in data if row["regime"] in ("all", d["regime"])]
            n = sum(int(d[stem+"_calls"]) for d in block)
            e = sum(int(d[stem+"_wrong"]) for d in block)
            risk = sum(float(d[stem+"_cost"]) for d in block)
            assert n == int(row["calls"]) and e == int(row["wrong"])
            if n:
                assert abs(e*100/n - float(row["observed_pct"])) < 1.e-10
                assert abs(risk*100/n - float(row["oracle_pct"])) < 1.e-9
            else:
                assert row["observed_pct"] == row["oracle_pct"] == ""
            if row["regime"] == "all":
                totals.add(n)
        assert len(totals) == 1
    print("matched call totals, empirical errors and oracle risks checked on",len(data),"held streams")


if __name__ == "__main__":
    equal(limits.results(), read_table(OUT/"limits.csv"))
    limits.verify()
    check_tree()
    check_gate()
    check_holdout(check_calibration())
