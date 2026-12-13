# MAINTAINER NOTES — Particle_identification_spd

Internal notes for the agent/maintainer: how this repo relates to the scripts that
actually produced the datasets, which defaults were used, and the operational
pitfalls. User-facing overview is `README.md`; Slurm details are in `ops/README.md`.

## What this repo is

Single git repo for the π⁰/γ ECAL pipeline and the BDT stage. Canonical sources for:

- `Reco2RawDatasetFullMCTree.C` — RECO DST → `clusters/cells/mcparts` (+`file_id`)
- `LabelFilterRawDataset.C` — current v3 labelling (classes 0…8), optional E/pT cuts;
  historical datasets `labeled_dataset_full_pt1GeV.root` / `4m` use v2 / v1
- `AddMetadata.C` — provenance tree `metadata` in the final merged file
- `InvariantMassFilter.C`, `ClusterTreeStatistics.C`, `TreeStatisticsViewer.C` — analysis
- `bdt_prod/` — BDT stage: `BDTPreprocess.C`, `BDTTrainBinary.C`, `BDTScanBinary.C`;
  see `bdt_prod/DOCUMENTATION.md`
- `ops/` — Slurm runners, manifest generator, final validator, ops README
- `check_state.sh`, `MANIFEST.tsv` — hash/origin bookkeeping

Remote: `https://github.com/Grigoriy6/Particle_identification_spd.git` (branch `main`).

## Provenance / versions (do not lose this)

| file | md5 | note |
|---|---|---|
| `LabelFilterRawDataset.C` | current v3: `2b98dba59e83c4684eb3cf02a4e78ada`; historical v2: `4e455305e851c5b8950db5082e6cc00e` | current v3 (9 classes); v2 used for `labeled_dataset_full_pt1GeV.root` |
| `Reco2RawDatasetFullMCTree.C` | (regenerate via `check_state.sh --update`) | version with `file_id` + `f2r_useAllCycles`; produced raw for 9899 |
| `AddMetadata.C` | `6937f3b0f2f4ac6f00c000bc15985757` (pre-repo copy) | provenance step; was not in `spdroot` |

Historical: `labeled_dataset_4m*.root` (27.11) were labelled with **v1**
(md5 `7263b35a7dd9f8f095d0d4937f9507fd`, no class 5).

NOTE: the **project snapshot of 2026-12-06** shipped an older
`Reco2RawDatasetFullMCTree.C` (31 650 B, md5 `7f915192…`, **no `file_id`**, no
`useAllCycles`). That contradicts the README data column and would break merged
keys. This repo now carries the newer, data-proven version (fileId + useAllCycles),
with defaults rewritten to repo style (relative `rucio/...`,
`spdroot_mephi/dataset_raw_hits_data/...`). The climb logic is otherwise the same.

## Old production defaults (the ones actually used for 9899 files)

Reco (called by Stage 1, explicit args):
- `inFile` = `root://eos-spd.jinr.ru:8000/eos/spd/rucio/production/MC2025_S2/.../r....root.1`
- `outFile` = `~/testroot.root` (per-job temp)
- call: `Reco2RawDatasetFullMCTree(in, out, -1, kFALSE, kFALSE, fileId)`

Manifest: `names.txt` (davs URLs) → 9899 rows → `full_all_manifest.tsv`
(`file_id` = 1-based line number; production numbering is NOT contiguous).

Stage 1 (`ops/run_full_all_slurm.sh`):
- `OUTREM=/eos/spd/scratch/users/<user>/spdout/full_all`
- `LOGDIR=/eos/user/<user>/spdout/full_all/logs`
- `CHUNK=50`, `--array=1-198%40`, `--mem=4G --time=08:00:00`
- outputs `out_XXXXX.root`; `sources_*.tsv` = `file_id, rel, size, events_processed, -1`

Stage 2 (`ops/run_label_pt_slurm.sh`):
- `RAWREM=.../full_all`, `LABREM=.../labeled_full_pt1gev`,
  `LOGDIR=/eos/user/<user>/spdout/labeled_full_pt1gev/logs`
- `CHUNK=50`, `MINPT=1.0`, `--array=1-198%40`, `--mem=8G --time=04:00:00`
- `status_*.tsv` = `file_id OK clusters_in clusters_out labname` (or `FAIL`)

Stage 3 (`ops/merge_meta_pt_slurm.sh`):
- `FINALNAME=labeled_dataset_full_pt1GeV.root`, `MINPT=1.0`,
  `USE_ENERGY=0`, `ENERGY=-1` (offset for `energy_threshold`)
- `clusters_in` = Σ Stage-2 `clusters_in` over OK; `events` = Σ Stage-1 sources col4

## Results of the 9899-file run (reference)

- raw = 9899/9899 (`6333498` + retry `6341491` for file_id 4351..4400)
- labeled = 9899/9899 (`6341991`), 0 FAIL
- hadd done by `6342501`; AddMetadata failed there (exit 6) → redone locally on `lxui11`
- final: `labeled_dataset_full_pt1GeV.root`
  - size `4 000 916 429 B`, sha256
    `d17313845caf7439ccd77fe8b68bc831defc280dbf44b3c5ccc0069b510c91d2`
  - clusters `6 756 522`, cells `124 322 942`, mcparts `18 348 325`,
    `file_id 1..9899`, events `39 596 000` (=9899×4000)
  - `clusters_in=891 154 165`, `clusters_pt_dropped=884 397 643`
  - metadata 32 keys, `param.pt_threshold=1`, `param.energy_threshold=NA`
- locations: EOS `.../spdout/labeled_full_pt1gev/` and `/scr/u/<user>/spdout/labeled_full_pt1GeV/`

## Operational pitfalls (save hours)

1. **Kerberos**: export `KRB5CCNAME=/tmp/krb5cc_$(id -u)` **before** `sbatch`.
   No export → no forwarded ccache → FUSE without auth (uid 99), `PRETOUCH_FAIL`,
   `tee: Permission denied`; scripts abort with `NO_KRB` (exit 42).
2. **Single job vs array**: on this cluster the ccache is forwarded to **array**
   jobs. A plain job (no `--array`) does **not** get it. Run single jobs as
   `--array=1-1`.
3. **AddMetadata on 4 GB over EOS-FUSE** (`cp`+`UPDATE`+`mv`) is unreliable in a
   job. Do it on a local copy: `xrdcp` final → local → `root AddMetadata.C(...)` →
   `xrdcp` back (`temp` + `xrdfs mv`) → recompute `.sha256`.
4. **hadd over 9899 files**: pass short basenames after `cd` into the output dir
   (long absolute paths exceed `ARG_MAX`).
5. `/tmp` on compute nodes is node-local (manifests must be on AFS/EOS).
6. Do not use `--exclusive` on `cicc` (no idle nodes).
7. `.sha256` must be computed **after** metadata embedding (the file changes).

## Working with the repo

```bash
cd ~/Particle_identification_spd
./check_state.sh              # hashes, divergence from sources, data/results
./check_state.sh --update     # refresh MANIFEST.tsv after editing tracked macros
git status
```

`check_state.sh` looks for `spdroot` via `$SPDPROOT` or upwards; on AFS there is
no `spdroot`, so source/data cross-checks report "unavailable" — that is fine.

### git / gh (push)

- identity: `gepetrov <grigoriy.6.petrov@gmail.com>` (set locally in repo)
- `gh` is installed at `/scr/u/<user>/tools/gh/bin/gh` (not always on PATH).
- push uses HTTPS + gh credential helper for `https://github.com`:
  `git config --global credential.https://github.com.helper '!/scr/u/<user>/tools/gh/bin/gh auth git-credential'`
- commit/push:
  ```bash
  git add -A && git commit -m "..." && git push origin main
  ```

### Reproduce the 9899-file pT>1 pipeline

See `ops/README.md` (manifest → Stage 1 → Stage 2 → Stage 3 → validate). Always
set `KRB5CCNAME`, use `--array=...%40`, and run merge as `--array=1-1`.
