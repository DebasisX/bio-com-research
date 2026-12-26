"""Paths and the frozen simulator used in the paired JC69 follow-up."""
import csv
import gzip
import io
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "ancestry_followup"
OUT = HERE / "results"
sys.path.insert(0, str(PREVIOUS))

from design import B, CASES, DEEP, M, S, SKEW, base, case_name, draw_prob, old, seed_for, sketch
from structure import collapse, geo, weighted_root


def write_table(filename, rows, folder=OUT):
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / filename
    data = io.StringIO(newline="")
    writer = csv.DictWriter(data, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    raw = data.getvalue().encode()
    path.write_bytes(gzip.compress(raw, mtime=0) if filename.endswith(".gz") else raw)


def read_table(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", newline="") as src:
        return list(csv.DictReader(src))
