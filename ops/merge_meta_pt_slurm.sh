#!/bin/bash
#SBATCH -p cicc
#SBATCH -A users
#SBATCH -J spd_mergept
#SBATCH -N1 -n1 -c1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/tmp/spd_mergept_%A.log
#SBATCH --error=/tmp/spd_mergept_%A.err

# Stage 3: hadd all lab_XXXXX.root in ascending file_id order, then embed metadata.
# Runs on a compute node (no /scr): reads/writes on EOS via FUSE.
set -uo pipefail

if ! klist -s 2>/dev/null; then
    echo "NO_KRB: no kerberos credentials on $(hostname) (KRB5CCNAME=${KRB5CCNAME:-unset})"
    klist 2>&1 || true
    exit 42
fi
echo "KRB5CCNAME=${KRB5CCNAME:-unset}"; klist 2>&1 | sed -n '1,3p'

# Repo root: explicit SCRIPTS (recommended at sbatch) > submit dir > script location
if [ -z "${SCRIPTS:-}" ] && [ -n "${SLURM_SUBMIT_DIR:-}" ] \
   && [ -f "$SLURM_SUBMIT_DIR/AddMetadata.C" ]; then
    SCRIPTS="$SLURM_SUBMIT_DIR"
fi
if [ -z "${SCRIPTS:-}" ]; then
    SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd)
fi
for f in AddMetadata.C LabelFilterRawDataset.C; do
    [ -f "$SCRIPTS/$f" ] || { echo "BAD_SCRIPTS=${SCRIPTS:-unset} missing $f"; exit 3; }
done
MAN=${MAN:-$SCRIPTS/full_all_manifest.tsv}
[ -r "$MAN" ] || { echo "BAD_MAN=$MAN"; exit 3; }
LABREM=${LABREM:-/eos/spd/scratch/users/${USER}/spdout/labeled_full_pt1gev}
RAWREM=${RAWREM:-/eos/spd/scratch/users/${USER}/spdout/full_all}
LOGDIR=${LOGDIR:-/eos/user/${USER}/spdout/labeled_full_pt1gev/logs}
FINALNAME=${FINALNAME:-labeled_dataset_full_pt1GeV.root}
GEN=${GEN:-"PYTHIA8 minbias, p+p, 27 GeV"}
SPDROOT=${SPDROOT:-v4174-dev}
MINPT=${MINPT:-1.0}
USE_ENERGY=${USE_ENERGY:-0}
ENERGY=${ENERGY:--1}

MNT="/tmp/eosspd_mergept_${SLURM_JOB_ID}"
WORK="${TMPDIR:-/tmp/$USER}/spd_mergept_${SLURM_JOB_ID}"

mkdir -p "$WORK" "$LOGDIR" 2>/dev/null || { echo "MKDIR_FAIL WORK=$WORK LOGDIR=$LOGDIR"; exit 3; }
LOG_EOS="$LOGDIR/mergept_${SLURM_JOB_ID}.log"
LOG="$WORK/mergept.log"
: > "$LOG" || { echo "LOG_FAIL $LOG"; exit 3; }
exec >> "$LOG" 2>&1
copy_logs() {
    mkdir -p "$LOGDIR" 2>/dev/null || true
    [ -n "${LOG_EOS:-}" ] && cp -f "${LOG:-}" "$LOG_EOS" 2>/dev/null || true
}
trap copy_logs EXIT

echo "=== mergept start $(date) job=${SLURM_JOB_ID} host=$(hostname) ==="
mkdir -p "$MNT" "$WORK"
export EOS_MGM_URL=root://eos-spd.jinr.ru:1094
eosfusebind krb5 2>&1 || true
EOS_FUSE_LOGFILE="/tmp/eosxd_mergept_${SLURM_JOB_ID}.log" eos fuse mount "$MNT" 2>&1
sleep 2
mount | grep "$MNT" || true

FINAL="$MNT$LABREM/$FINALNAME"
LIST="$WORK/lab_list.txt"; : > "$LIST"
missing=0
while IFS=$'\t' read -r fid rel outname; do
    [ -z "${fid:-}" ] && continue
    lab=$(printf 'lab_%05d.root' "$fid")
    f="$MNT$LABREM/$lab"
    if [ -s "$f" ]; then echo "$lab" >> "$LIST"; else echo "MISSING_LAB $fid $lab"; missing=$((missing+1)); fi
done < "$MAN"
have=$(wc -l < "$LIST")
echo "lab inputs: have=$have missing=$missing"
if [ "$missing" -ne 0 ]; then echo "ERROR: missing labeled outputs; run retry first"; exit 2; fi

# clusters_in = sum of raw clusters read (col3) over Stage2 OK status files;
# events = sum of Stage1 events_processed (col4) over sources files.
STLAB=${STLAB:-$LOGDIR}
STRAW=/eos/user/${USER}/spdout/full_all/logs
clusters_in=$(awk -F'\t' '$2=="OK"{s+=$3} END{print s+0}' "$STLAB"/status_*.tsv 2>/dev/null)
events=$(awk -F'\t' '$4>=0{s+=$4} END{print s+0}' "$STRAW"/sources_*.tsv 2>/dev/null)
echo "clusters_in=$clusters_in events_processed=$events"

cp -f "$SCRIPTS/AddMetadata.C" "$WORK/AddMetadata.C" || { echo COPY_MACRO_FAIL; exit 3; }
cd "$WORK"
ROOTBIN=$(command -v root || echo "")
[ -n "$ROOTBIN" ] || { echo "NO_SYSTEM_ROOT"; exit 4; }

echo "=== hadd start $(date) -> $FINAL ==="
( cd "$MNT$LABREM" && hadd -f "$FINALNAME" $(cat "$LIST") )
hrc=$?
echo "hadd_rc=$hrc size=$(stat -c '%s' "$FINAL" 2>/dev/null || echo 0)"
[ "$hrc" -eq 0 ] || { eos fuse umount "$MNT" 2>/dev/null || true; exit 5; }

echo "=== AddMetadata start $(date) ==="
"$ROOTBIN" -l -b -q "AddMetadata.C(\"$FINAL\",\"$MAN\",\"$SCRIPTS/LabelFilterRawDataset.C\",\"labeled\",\"$GEN\",\"$SPDROOT\",$MINPT,1,$USE_ENERGY,$clusters_in,$events,$ENERGY)"
mrc=$?
echo "AddMetadata_rc=$mrc"
[ "$mrc" -eq 0 ] || { eos fuse umount "$MNT" 2>/dev/null || true; exit 6; }

sha256sum "$FINAL" > "$FINAL.sha256"
cat "$FINAL.sha256"

echo "=== mergept done $(date) job=${SLURM_JOB_ID} ==="
mkdir -p "$LOGDIR" 2>/dev/null || true
cp -f "$LOG" "$LOG_EOS" 2>/dev/null || echo "WARN copy log fail"
eos fuse umount "$MNT" 2>&1 || fusermount -u "$MNT" 2>&1 || true
rm -rf "$WORK"
