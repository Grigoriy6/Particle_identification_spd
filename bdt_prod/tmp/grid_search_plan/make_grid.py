#!/usr/bin/env python3
"""Generate the 432-config hyperparameter grid for BDTTrainBinary.C.

One line = one fully specified config; the line is passed verbatim to
BDTTrainBinary.C+("<line>"). Lines are sorted by an estimated cost so that a
plain array job (longest first) has a short tail.

Usage:
    BDT_PROD=/abs/path/to/bdt_prod python3 make_grid.py
Writes grid.txt and grid_costs.tsv into the current directory.
"""
import os
import sys

BASE = os.environ.get("BDT_PROD") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATASET = os.environ.get("BDT_DATASET") or os.path.join(
    BASE, "data", "minbias_simufpt4GeV_pt4GeV_merged_separation_labeling.root")
OUTDIR = os.environ.get("BDT_OUT") or os.path.join(BASE, "runs")

NTREES = [50, 100, 200, 400, 800, 1000, 1200, 1400, 1600]
DEPTH = [2, 3, 4, 5]
BETA = [0.3, 0.5, 0.8]
NCUTS = [20, 40]
BOOST = ["Grad", "AdaBoost"]

# measured on the local machine: t = 8 s + NTrees * c(depth)
C_DEPTH = {2: 0.120, 3: 0.124, 4: 0.21, 5: 0.335}
F_NCUTS = {20: 1.0, 40: 1.2}
F_BOOST = {"Grad": 1.0, "AdaBoost": 0.9}


def tmva(n, d, b, nc, boost):
    beta_key = "Shrinkage" if boost == "Grad" else "AdaBoostBeta"
    return (
        f"NTrees={n}:MaxDepth={d}:BoostType={boost}:{beta_key}={b}:nCuts={nc}"
        ":UseBaggedBoost:BaggedSampleFraction=0.5:SeparationType=GiniIndex"
    )


def make_cfg(n, d, b, nc, boost):
    return (
        f"dataset={DATASET}; signal=1,2,3,4,5,7,8; background=other; "
        f"weights=bdtWeight; norm=numEvents; split=holdout; folds=1; trainfrac=0.7; seed=12345; "
        f"outdir={OUTDIR}; tmva={tmva(n, d, b, nc, boost)}"
    )


def cost(n, d, nc, boost):
    return (8.0 + n * C_DEPTH[d]) * F_NCUTS[nc] * F_BOOST[boost]


def main():
    outdir = os.path.dirname(os.path.abspath(__file__))
    rows = []
    for boost in BOOST:
        for n in NTREES:
            for d in DEPTH:
                for b in BETA:
                    for nc in NCUTS:
                        rows.append(dict(ntrees=n, depth=d, beta=b, ncuts=nc, boost=boost,
                                         cost=cost(n, d, nc, boost)))
    rows.sort(key=lambda r: -r["cost"])

    with open(os.path.join(outdir, "grid.txt"), "w") as f:
        for r in rows:
            f.write(make_cfg(r["ntrees"], r["depth"], r["beta"], r["ncuts"], r["boost"]) + "\n")

    with open(os.path.join(outdir, "grid_costs.tsv"), "w") as f:
        f.write("index\tcost_s\tntrees\tdepth\tbeta\tncuts\tboost\n")
        for i, r in enumerate(rows):
            f.write(f"{i}\t{r['cost']:.1f}\t{r['ntrees']}\t{r['depth']}\t{r['beta']}\t{r['ncuts']}\t{r['boost']}\n")

    total = sum(r["cost"] for r in rows)
    print(f"configs      : {len(rows)}")
    print(f"serial total : {total/3600:.1f} h  (mean {total/len(rows):.0f} s)")
    print(f"longest      : {rows[0]['cost']:.0f} s  (NTrees={rows[0]['ntrees']}, D={rows[0]['depth']}, "
          f"nCuts={rows[0]['ncuts']}, {rows[0]['boost']})")
    print(f"grid         : {os.path.join(outdir, 'grid.txt')}")
    print(f"dataset      : {DATASET}")
    print(f"outdir       : {OUTDIR}")
    if not os.path.isfile(DATASET):
        print("WARNING: dataset file does not exist", file=sys.stderr)


if __name__ == "__main__":
    main()
