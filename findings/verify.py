"""Verify the published copies and recount primary errors using Python 3."""

import csv
import gzip
import hashlib
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
PAIRED = ROOT / "data" / "paired"
PACKAGES = {
    "Ancestry-Benchmark": ("benchmark", "results"),
    "Memory-Scaling": ("scaling", ""),
    "Paired-Study": ("paired", "out"),
}


def check(ok, label):
    if not ok:
        raise ValueError(label)


def verify_files():
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, filename = line.split(maxsplit=1)
        check(hashlib.sha256((ROOT / filename).read_bytes()).hexdigest() == digest, filename)
    for name, (folder, subdir) in PACKAGES.items():
        with ZipFile(ROOT / "archives" / (name + ".zip")) as archive:
            check(archive.testzip() is None, name)
            for path in (ROOT / "data" / folder).iterdir():
                prefix = "" if path.name == "plan.md" else subdir
                entry = (Path(name) / prefix / path.name).as_posix()
                check(archive.read(entry) == path.read_bytes(), entry)
            if name != "Memory-Scaling":
                report = name + ".html"
                check(archive.read(name + "/" + report) == (ROOT / "reports" / report).read_bytes(), report)
    print("Checksums, three archives and extracted tables and reports verified.")


def recount():
    calls, errors, forced = Counter(), Counter(), Counter()
    seen = set()
    methods = {"draw32", "single", "sample8", "vote", "fullnj", "upgma"}
    streaming = methods - {"fullnj", "upgma"}
    with gzip.open(PAIRED / "counts.csv.gz", "rt", newline="") as src:
        for row in csv.DictReader(src):
            size, stream, method = int(row["N"]), int(row["stream"]), row["method"]
            key = size, stream, method
            check(key not in seen, key)
            seen.add(key)
            check(size in (64, 128, 256, 512, 1024, 2048, 4096), key)
            primary = size <= 512
            check(0 <= stream < (2048 if primary else 256), key)
            check(method in (methods if primary else streaming), key)
            count, wrong, full = (int(row[k]) for k in ("selected_calls", "selected_wrong", "full_wrong"))
            check(count == {"0": 1000, "1": 18}[row["gate"]], key)
            check(0 <= wrong <= count and wrong <= full <= wrong + 1000 - count, key)
            if primary:
                calls[method] += count
                errors[method] += wrong
                forced[method] += full
    check(len(seen) == 52224, "incomplete paired panel")
    with (PAIRED / "rates.csv").open(newline="") as src:
        verified = set()
        for row in csv.DictReader(src):
            if (row["panel"], row["regime"]) != ("primary", "all"):
                continue
            method, policy = row["method"], row["policy"]
            count, wrong = (calls[method], errors[method]) if policy == "selective" else (8192000, forced[method])
            check((count, wrong) == (int(row["calls"]), int(row["wrong"])), row)
            check(abs(100 * (1 - wrong / count) - float(row["accuracy_pct"])) < 1e-9, row)
            verified.add((method, policy))
        check(verified == {(m, p) for m in methods for p in ("selective", "full")}, "missing rates")
    with (PAIRED / "primary.csv").open(newline="") as src:
        others = set()
        for row in csv.DictReader(src):
            m = row["comparator"]
            others.add(m)
            check(calls[m] == calls["draw32"] == int(row["calls"]), m)
            check((errors[m], errors["draw32"]) == (int(row["other_wrong"]), int(row["ensemble_wrong"])), m)
            gain = 100 * (errors[m] - errors["draw32"]) / calls[m]
            check(abs(gain - float(row["gain_pp"])) < 1e-9, m)
        check(others == methods - {"draw32"}, "missing comparisons")
    print(f"{len(seen):,} stream-method records verified. Primary selected errors and calls")
    for m in sorted(methods, key=errors.get):
        print(f"{m:9} {errors[m]:,} / {calls[m]:,}  ({100 * errors[m] / calls[m]:.4f}% error)")


if __name__ == "__main__":
    verify_files()
    recount()
