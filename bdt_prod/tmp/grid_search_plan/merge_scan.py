#!/usr/bin/env python3
"""Collect runs/*/metrics.json of the grid scan into scan.csv / scan.json /
best.json / top20.md.

Usage:
    python3 merge_scan.py [--runs DIR] [--out DIR] [--expected N]
"""
import argparse
import glob
import json
import os
import re
import sys

TMVA_RE = re.compile(r"NTrees=(\d+):MaxDepth=(\d+):BoostType=(\w+):(Shrinkage|AdaBoostBeta)=([\d.]+):nCuts=(\d+)")


def load(path):
    with open(path) as f:
        d = json.load(f)
    d["_dir"] = os.path.dirname(os.path.abspath(path))
    m = TMVA_RE.search(d.get("tmva", ""))
    if m:
        d["ntrees"], d["depth"], d["boost"], _, d["beta"], d["ncuts"] = m.groups()
        d["ntrees"] = int(d["ntrees"])
        d["depth"] = int(d["depth"])
        d["ncuts"] = int(d["ncuts"])
        d["beta"] = float(d["beta"])
    else:
        d.update(ntrees=None, depth=None, boost=None, beta=None, ncuts=None)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "runs"))
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--expected", type=int, default=432)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    rows = [load(p) for p in glob.glob(os.path.join(a.runs, "*", "metrics.json"))]
    if not rows:
        print(f"no metrics.json under {a.runs}", file=sys.stderr)
        return 1
    rows.sort(key=lambda r: -r["auc"])

    cols = ["tag", "auc", "auc_err", "auc_unweighted", "ntrees", "depth", "beta", "ncuts", "boost",
            "split", "folds_requested", "n_signal", "n_background",
            "rej_bkg_at_eff80", "rej_bkg_at_eff90", "eff_sig_at_rej90"]
    with open(os.path.join(a.out, "scan.csv"), "w") as f:
        f.write(",".join(cols) + ",run_dir\n")
        for r in rows:
            wp = r.get("working_points", {})
            vals = [
                r["tag"], f"{r['auc']:.8f}", f"{r['auc_err']:.8f}", f"{r['auc_unweighted']:.8f}",
                r["ntrees"], r["depth"], r["beta"], r["ncuts"], r["boost"],
                r["split"], r["folds_requested"], r["n_signal"], r["n_background"],
                f"{wp.get('rej_bkg_at_eff80', 0):.6f}", f"{wp.get('rej_bkg_at_eff90', 0):.6f}",
                f"{wp.get('eff_sig_at_rej90', 0):.6f}",
            ]
            f.write(",".join(str(v) for v in vals) + "," + r.get("_dir", "") + "\n")

    with open(os.path.join(a.out, "scan.json"), "w") as f:
        json.dump(rows, f, indent=1)

    if rows:
        best = rows[0]
        with open(os.path.join(a.out, "best.json"), "w") as f:
            json.dump(best, f, indent=1)
        with open(os.path.join(a.out, "top20.md"), "w") as f:
            f.write("| # | AUC | NTrees | Depth | Beta | nCuts | Boost | tag |\n")
            f.write("|---|---|---|---|---|---|---|---|\n")
            for i, r in enumerate(rows[:20], 1):
                f.write(f"| {i} | {r['auc']:.5f} | {r['ntrees']} | {r['depth']} | {r['beta']} "
                        f"| {r['ncuts']} | {r['boost']} | {r['tag']} |\n")

    print(f"configs collected : {len(rows)}  (expected {a.expected})")
    if best if rows else None:
        print(f"best AUC          : {rows[0]['auc']:.5f} +- {rows[0]['auc_err']:.5f}")
        print(f"best config       : NTrees={rows[0]['ntrees']} Depth={rows[0]['depth']} "
              f"Beta={rows[0]['beta']} nCuts={rows[0]['ncuts']} {rows[0]['boost']}")
        print(f"best run dir      : {rows[0].get('_dir', '?')}")
    missing = max(0, a.expected - len(rows))
    if missing:
        print(f"WARNING: {missing} configs have no metrics.json yet", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
