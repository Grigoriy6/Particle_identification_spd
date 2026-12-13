#!/usr/bin/env python3
"""Package a finished grid scan into a small git-friendly results directory.

    python3 collect_results.py --runs <bdt_prod>/runs --out <results_dir> \
        [--best TAG] [--dataset FILE] [--git-remote URL] [--push]

Produces (see OUTPUT_FORMAT.md):
    README.md, env.json, grid.csv, results.csv, results.jsonl,
    per_class/{bkg_pass,sig_eff}.csv,
    best/{config.json,metrics.json,roc.csv,scores.csv.gz,model/weights.xml}
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone

CLASSES = ["pi0_primary_merged", "pi0_primary", "pi0_secondary", "eta_primary",
           "gamma_primary", "antineutron", "merged_clusters_besides_primpi0",
           "contains_charged_particle_aw", "other"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(path):
    with open(path) as f:
        return json.load(f)


def tool_version(cmd):
    try:
        return subprocess.check_output(cmd, shell=True, stderr=subprocess.STDOUT,
                                       text=True).strip().splitlines()[0]
    except Exception:
        return "unknown"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--best", default="")
    ap.add_argument("--dataset", default="")
    ap.add_argument("--code-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    ap.add_argument("--git-remote", default="")
    ap.add_argument("--push", action="store_true")
    a = ap.parse_args()

    paths = []
    for name in sorted(os.listdir(a.runs)):
        mp = os.path.join(a.runs, name, "metrics.json")
        if os.path.isfile(mp):
            paths.append(mp)
    if not paths:
        print(f"no metrics.json under {a.runs}", file=sys.stderr)
        return 1

    rows = []
    for mp in paths:
        d = read_json(mp)
        d["_dir"] = os.path.dirname(mp)
        rows.append(d)
    rows.sort(key=lambda r: -r["auc"])

    best = None
    if a.best:
        best = next((r for r in rows if r["tag"] == a.best), None)
        if best is None:
            print(f"tag {a.best} not found", file=sys.stderr)
            return 1
    else:
        best = rows[0]

    os.makedirs(os.path.join(a.out, "per_class"), exist_ok=True)
    os.makedirs(os.path.join(a.out, "best", "model"), exist_ok=True)

    # ---- results.jsonl / results.csv / grid.csv -----------------------------
    with open(os.path.join(a.out, "results.jsonl"), "w") as f:
        for r in rows:
            r2 = {k: v for k, v in r.items() if k != "_dir"}
            f.write(json.dumps(r2) + "\n")

    cols = ["rank", "tag", "auc", "auc_err", "auc_unweighted", "n_signal", "n_background",
            "wall_s", "rej_bkg_at_eff50", "rej_bkg_at_eff80", "rej_bkg_at_eff90",
            "eff_sig_at_rej90", "eff_sig_at_rej95", "eff_sig_at_rej99", "threshold_at_eff80"]
    with open(os.path.join(a.out, "results.csv"), "w", newline="") as f:
        wcsv = csv.writer(f)
        wcsv.writerow(cols)
        for i, r in enumerate(rows, 1):
            wp = r.get("working_points", {})
            wcsv.writerow([i, r["tag"], f"{r['auc']:.8f}", f"{r['auc_err']:.8f}",
                           f"{r['auc_unweighted']:.8f}", r["n_signal"], r["n_background"],
                           f"{r.get('wall_s', 0):.1f}",
                           f"{wp.get('rej_bkg_at_eff50', 0):.6f}",
                           f"{wp.get('rej_bkg_at_eff80', 0):.6f}",
                           f"{wp.get('rej_bkg_at_eff90', 0):.6f}",
                           f"{wp.get('eff_sig_at_rej90', 0):.6f}",
                           f"{wp.get('eff_sig_at_rej95', 0):.6f}",
                           f"{wp.get('eff_sig_at_rej99', 0):.6f}",
                           f"{wp.get('threshold_at_eff80', 0):.6f}"])

    with open(os.path.join(a.out, "grid.csv"), "w", newline="") as f:
        wcsv = csv.writer(f)
        wcsv.writerow(["rank", "tag", "ntrees", "depth", "beta", "ncuts", "boost", "auc", "wall_s"])
        for i, r in enumerate(rows, 1):
            m = r["tmva"]
            import re
            g = re.search(r"NTrees=(\d+):MaxDepth=(\d+):BoostType=(\w+):(?:Shrinkage|AdaBoostBeta)=([\d.]+):nCuts=(\d+)", m)
            nt, dp, bt, be, nc = g.groups() if g else ("", "", "", "", "")
            wcsv.writerow([i, r["tag"], nt, dp, be, nc, bt, f"{r['auc']:.8f}", f"{r.get('wall_s', 0):.1f}"])

    # ---- per-class tables ---------------------------------------------------
    with open(os.path.join(a.out, "per_class", "bkg_pass.csv"), "w", newline="") as f:
        wcsv = csv.writer(f)
        wcsv.writerow(["tag", "auc"] + [f"class{c}" for c in range(9)])
        for r in rows:
            bp = r.get("background_pass_at_eff80", {})
            wcsv.writerow([r["tag"], f"{r['auc']:.8f}"] + [f"{bp.get(str(c), ''):.6f}" if str(c) in bp else "" for c in range(9)])

    with open(os.path.join(a.out, "per_class", "sig_eff.csv"), "w", newline="") as f:
        wcsv = csv.writer(f)
        wcsv.writerow(["tag", "auc"] + [f"class{c}" for c in range(9)])
        for r in rows:
            se = r.get("signal_eff_at_eff80", {})
            wcsv.writerow([r["tag"], f"{r['auc']:.8f}"] + [f"{se.get(str(c), ''):.6f}" if str(c) in se else "" for c in range(9)])

    # ---- best ---------------------------------------------------------------
    bdir = os.path.join(a.out, "best")
    shutil.copy(os.path.join(best["_dir"], "config.json"), os.path.join(bdir, "config.json"))
    shutil.copy(os.path.join(best["_dir"], "metrics.json"), os.path.join(bdir, "metrics.json"))
    roc_src = os.path.join(best["_dir"], "fold0", "roc.csv")
    if os.path.isfile(roc_src):
        with open(roc_src) as fi:
            lines = fi.read().splitlines()
        header, body = (lines[0], lines[1:]) if lines else ("tpr,fpr,threshold", [])
        step = max(1, len(body) // 2000)
        keep = body[::step]
        if body and keep[-1] != body[-1]:
            keep.append(body[-1])
        with open(os.path.join(bdir, "roc.csv"), "w") as fo:
            fo.write(header + "\n" + "\n".join(keep) + "\n")
    wxml = os.path.join(best["_dir"], "fold0", "dataset", "weights", "TMVAClassification_BDTG.weights.xml")
    if os.path.isfile(wxml):
        shutil.copy(wxml, os.path.join(bdir, "model", "TMVAClassification_BDTG.weights.xml"))

    scores_root = os.path.join(best["_dir"], "fold0", "scores.root")
    if os.path.isfile(scores_root):
        tmp_csv = os.path.join(bdir, "scores.csv")
        dump = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dump_scores.C")
        rc = subprocess.call(["root", "-n", "-l", "-b", "-q",
                              f'{dump}+("{scores_root}","{tmp_csv}")'],
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if rc == 0 and os.path.isfile(tmp_csv):
            with open(tmp_csv, "rb") as fi, gzip.open(tmp_csv + ".gz", "wb", compresslevel=9) as fo:
                shutil.copyfileobj(fi, fo)
            os.unlink(tmp_csv)
        else:
            print("WARNING: dump_scores failed; scores.csv missing", file=sys.stderr)

    # ---- env.json / README.md ----------------------------------------------
    env = {
        "created": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "host": os.uname().nodename,
        "root": tool_version("root-config --version"),
        "python": sys.version.split()[0],
        "root_version_reported": tool_version("root --version"),
        "n_configs": len(rows),
        "best_tag": best["tag"],
        "best_auc": best["auc"],
        "signal": best["signal"],
        "background": best["background"],
        "weights": best["weights"],
        "norm": best["norm"],
        "split": best["split"],
        "fold_requested": best.get("folds_requested"),
        "seed": best["seed"],
        "train_frac": best["train_frac"],
        "dataset": best["dataset"],
        "dataset_md5": md5(best["dataset"]) if os.path.isfile(best["dataset"]) else "missing",
    }
    code_md5 = {}
    for name in ("BDTTrainBinary.C",):
        p = os.path.join(a.code_dir, name)
        if os.path.isfile(p):
            code_md5[name] = md5(p)
    env["code_md5"] = code_md5
    with open(os.path.join(a.out, "env.json"), "w") as f:
        json.dump(env, f, indent=1)

    readme = f"""# BDT grid scan results

Grid search over BDT hyperparameters for the merged-cluster separation task.

- created: {env['created']}
- configs: **{env['n_configs']}**
- dataset: `{os.path.basename(env['dataset'])}` (md5 `{env['dataset_md5']}`)
- signal: `{env['signal']}` (classes 1,2,3,4,5,7,8), background: `{env['background']}` (=0,6)
- weights: `{env['weights']}` (column `bdtWeight`, per-class factors), norm `{env['norm']}`
- split: `{env['split']}`, train {env['train_frac']}, seed {env['seed']}
- metric: **weighted ROC AUC** on the held-out 30 %

Best config: **{best['tag']}**, AUC = **{best['auc']:.5f}**
(`{best['tmva']}`)

## Files

| file | content |
|---|---|
| `grid.csv` | one row per config: NTrees, Depth, Beta, nCuts, Boost, AUC, wall time |
| `results.csv` | same plus working points (rejection at fixed signal efficiency) |
| `results.jsonl` | full `metrics.json` per config (canonical source) |
| `per_class/bkg_pass.csv` | weighted fraction of each background class passing at eps_sig = 0.8 |
| `per_class/sig_eff.csv` | per-class signal efficiency at the same working point |
| `best/` | best model: config, metrics, ROC points (downsampled to ~2000), test-set scores and kinematics (gzip), weights XML |
| `env.json` | provenance: ROOT version, host, dataset/code md5, seeds |

`scores.csv.gz` columns: `score,weight,label,classId,eta,phi,clusterPt,n_cells`
(test set only). Everything here is plain text or gzip — safe for git.
"""
    with open(os.path.join(a.out, "README.md"), "w") as f:
        f.write(readme)

    # ---- optional git push --------------------------------------------------
    if a.git_remote or a.push:
        cmds = []
        if not os.path.isdir(os.path.join(a.out, ".git")):
            cmds.append(["git", "init", "-q"])
        cmds.append(["git", "add", "-A"])
        cmds.append(["git", "commit", "-q", "-m", f"BDT grid scan: {env['n_configs']} configs, best AUC {best['auc']:.5f}"])
        if a.git_remote:
            cmds.append(["git", "remote", "remove", "origin"])
            cmds.append(["git", "remote", "add", "origin", a.git_remote])
            cmds.append(["git", "push", "-u", "origin", "HEAD"])
        for c in cmds:
            print("+", " ".join(c))
            if a.push or a.git_remote:
                r = subprocess.call(c, cwd=a.out)
                if r != 0 and c[1] not in ("remote",):
                    print(f"WARNING: command failed: {' '.join(c)}", file=sys.stderr)

    print(f"collected {len(rows)} configs -> {a.out}")
    print(f"best: {best['tag']}  AUC={best['auc']:.5f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
