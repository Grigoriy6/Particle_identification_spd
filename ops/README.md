# ops/ — production runner for the 9899-file pT>1 GeV dataset

Operational glue around the pipeline macros (which live in the repo root):

```
Reco2RawDatasetFullMCTree.C   -> raw  (clusters/cells/mcparts, file_id)
LabelFilterRawDataset.C       -> labeled per file (label/label_name, pT cut)
AddMetadata.C                 -> metadata tree in the final merged file
```

This directory holds the Slurm runners, the manifest generator and the final
validator. Paths are parameterised via environment variables; defaults assume
the JINR `eos-spd` scratch layout and `$USER`.

## Environment

- host: `lxui11.jinr.ru` (AlmaLinux 9, system ROOT 6.36 at `/usr/bin/root`)
- Slurm: `-p cicc -A users`
- EOS native: `root://eos-spd.jinr.ru:1094` (paths need `//eos/...` for ROOT/xrdcp)
- images (Stage 1): `/cvmfs/spd.jinr.ru/images/spdroot-4.3.3`

Default remote layout (override with env vars):

| var | default |
|---|---|
| `OUTREM` (raw outputs) | `/eos/spd/scratch/users/$USER/spdout/full_all` |
| `LABREM` (labeled outputs) | `/eos/spd/scratch/users/$USER/spdout/labeled_full_pt1gev` |
| `LOGDIR` (status/logs) | `/eos/user/$USER/spdout/<stage>/logs` |
| `RAWREM` (Stage 2 input) | `$OUTREM` |

## Kerberos (critical)

EOS access needs a forwarded Kerberos ccache. Export it **before** `sbatch`:

```bash
export KRB5CCNAME=/tmp/krb5cc_$(id -u)   # e.g. /tmp/krb5cc_8900
klist                                    # must show your principal
```

On this cluster the ccache is forwarded to **array** jobs. A single job without
`--array` gets **no** ccache (job aborts with `NO_KRB`, exit 42), so always launch
`--array=1-1` for single jobs (e.g. the merge/fix step). The scripts contain a
guard `klist -s || exit 42` and print `KRB5CCNAME` + `klist` at start.

## 1. Manifest

```bash
# names.txt: one davs:// URL per line (production order); file_id = line number
ops/gen_manifest_full.sh "$HOME/names.txt" 9899 "$(pwd)/full_all_manifest.tsv"
```

Output columns: `file_id \t rel_path(/eos/...) \t out_XXXXX.root`.
`file_id` is the 1-based line number (production numbering is not contiguous).

## 2. Stage 1 — raw

```bash
MAN=$PWD/full_all_manifest.tsv CHUNK=50 \
sbatch --array=1-198%40 --job-name=spd_rawall ops/run_full_all_slurm.sh
```

- 198 chunks x 50 files; `--mem=4G --time=08:00:00`.
- Writes `out_XXXXX.root` to `OUTREM`; per-file `sources_*.tsv`
  (`file_id, rel, size, events_processed, -1`) and `status_*.tsv` to `LOGDIR`.
- Retry a gap: build a manifest of only the missing `file_id` rows (keep original
  ids) and rerun with `CHUNK=N --array=1-<ceil(N/CHUNK)>`.

## 3. Stage 2 — label pT>1

```bash
MAN=$PWD/full_all_manifest.tsv CHUNK=50 MINPT=1.0 \
sbatch --array=1-198%40 --job-name=spd_labpt ops/run_label_pt_slurm.sh
```

- Reads `RAWREM/out_*.root`, writes `LABREM/lab_XXXXX.root`.
- `status_*.tsv`: `file_id  OK  clusters_in  clusters_out  labname` (or `FAIL`).
- Preflight per file: missing raw -> `RAW_MISSING` (retryable).

## 4. Stage 3 — merge + metadata

Stage 3 runs `hadd` over all `lab_*.root` (ascending file_id) and then
`AddMetadata.C`. **Run it as `--array=1-1`** (single jobs do not get Kerberos):

```bash
MAN=$PWD/full_all_manifest.tsv MINPT=1.0 USE_ENERGY=0 ENERGY=-1 \
sbatch --array=1-1 --job-name=spd_mergept ops/merge_meta_pt_slurm.sh
```

- `clusters_in` = sum of Stage-2 `clusters_in` over OK rows;
  `events_processed` = sum of Stage-1 `sources` col 4.
- `hadd` is invoked with short basenames after `cd` (9899 long paths would exceed
  `ARG_MAX`).
- AddMetadata does `cp -> UPDATE -> mv`. On a 4-GB file this is unreliable over
  EOS-FUSE; if it fails, do the metadata step on a **local** copy instead:
  `xrdcp` final to local disk -> `root AddMetadata.C(...)` -> `xrdcp` back
  (`temp` + `xrdfs mv`) -> recompute `.sha256`.

## 5. Validate

```bash
cp ops/validate_final_pt1gev.C /tmp/ && cd /tmp
/usr/bin/root -l -b -q 'validate_final_pt1gev.C("marked.root")'
```

Defaults correspond to the 9899-file pT>1.0 GeV run; pass explicit arguments for
other runs (files, clusters_in, events, manifest sha256, macro md5, minPt).
`RESULT OK` requires: metadata present, `file_id 1..N`, unique cluster keys,
`mcparts subset clusters`, `clusters[pT<=minPt]==0`, counters/hashes consistent.

## Gotchas

- `/tmp` on compute nodes is node-local (not shared) — manifests must live on AFS/EOS.
- Do not use `--exclusive` on `cicc` (no idle nodes).
- `SLURM_JOB_ID` is unique per array element (log/status names do not collide).
- `.sha256` must be computed **after** metadata embedding (the file changes).
