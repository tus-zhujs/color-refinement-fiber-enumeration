"""Reproduce the principal completion counts and paired median ratios from saved results."""
import csv
from pathlib import Path
from collections import Counter
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
METHODS = ["pairing-native", "equitable", "equitable-prefix", "matrix", "matrix-orbit",
           "star", "star-twin", "selective", "geng", "sms"]

def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))

def main():
    rows = read(ROOT / "results/general_comparison.csv")
    catalog = read(ROOT / "data/instances.csv")
    ids = {row["instance_id"] for row in rows}
    by_key = {(r["instance_id"], r["method"]): r for r in rows}
    assert len(catalog) == 438 and len(ids) == 426 and len(rows) == len(by_key) == 4260
    assert len({r["fiber_id"] for r in catalog if r["instance_id"] in ids}) == 424
    assert set(by_key) == {(iid, m) for iid in ids for m in METHODS}
    for r in rows:
        if r["status"] == "complete":
            assert r["exhausted"].lower() == "true"
            if r["exact_fiber_cardinality"]:
                assert r["recorded_outputs"] == r["exact_fiber_cardinality"]
    complete = lambda r: r["status"] == "complete"
    for label, selected in (("All inputs", rows),
                            ("Order at most 64", [r for r in rows if int(r["n"]) <= 64])):
        print("\n" + label)
        print(f"{'Method':22s} {'Completed':>10s} {'Applicable':>10s}")
        for m in METHODS:
            run = [r for r in selected if r["method"] == m]
            print(f"{m:22s} {sum(complete(r) for r in run):10d} {sum(r['status']!='inapplicable' for r in run):10d}")
    counts = Counter(r["method"] for r in rows if complete(r))
    assert [counts[m] for m in METHODS] == [151,78,180,288,304,322,322,322,29,166]
    internal = [r for r in rows if r["method"] in METHODS[:8] and complete(r)]
    assert len(internal) == 1967
    assert sum(r["verification_status"] == "complete" for r in internal) == 1926
    print("\nCompleted runs by group (paper order):")
    print("Group", *METHODS)
    for g in "ABCDEFGHIJKL":
        print(g, *(sum(complete(r) and r["method"]==m and r["group"]==g for r in rows) for m in METHODS))
    print("\nPaired ratios A/B: (N, median) for all / singleton / nonsingleton")
    for a in ("geng","sms"):
        for b in ("equitable-prefix","matrix","selective"):
            all_, single, multi = [], [], []
            for iid in sorted(ids):
                r, s = by_key[iid,a], by_key[iid,b]
                if not (complete(r) and complete(s)):
                    continue
                assert r["recorded_outputs"] == s["recorded_outputs"]
                ratio = float(r["runtime_seconds"]) / float(s["runtime_seconds"])
                all_.append(ratio)
                (single if int(r["recorded_outputs"]) == 1 else multi).append(ratio)
            print(a, b, *[f"({len(x)}, {median(x):.6g})" for x in (all_, single, multi)])
    print("\nSaved-result checks passed.")

if __name__ == "__main__":
    main()
