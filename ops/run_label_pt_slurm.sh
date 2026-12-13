#!/bin/bash
#SBATCH -p cicc
#SBATCH -A users
#SBATCH -J spd_labpt
#SBATCH -N1 -n1 -c1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/tmp/spd_labpt_%A.log
#SBATCH --error=/tmp/spd_labpt_%A.err

# Stage 2: per-file labeling with pT = E/cosh(eta) > MINPT (default 1.0).
# Reads raw out_XXXXX.root from EOS, writes small lab_XXXXX.root to EOS.
# STATUS records raw_clusters_in / labeled_clusters parsed from the labeler report.
set -uo pipefail

if ! klist -s 2>/dev/null; then
    echo "NO_KRB: no kerberos credentials on $(hostname) (KRB5CCNAME=${KRB5CCNAME:-unset})"
    klist 2>&1 || true
    exit 42
fi
echo "KRB5CCNAME=${KRB5CCNAME:-unset}"; klist 2>&1 | sed -n '1,3p'

# Repo root: explicit SCRIPTS (recommended at sbatch) > submit dir > script location
if [ -z "${SCRIPTS:-}" ] && [ -n "${SLURM_SUBMIT_DIR:-}" ] \
   && [ -f "$SLURM_SUBMIT_DIR/LabelFilterRawDataset.C" ]; then
    SCRIPTS="$SLURM_SUBMIT_DIR"
fi
if [ -z "${SCRIPTS:-}" ]; then
    SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd)
fi
[ -f "$SCRIPTS/LabelFilterRawDataset.C" ] || { echo "BAD_SCRIPTS=${SCRIPTS:-unset}"; exit 3; }
MACRO=$SCRIPTS/LabelFilterRawDataset.C
IMG=/cvmfs/spd.jinr.ru/images/spdroot-4.3.3
MAN=${MAN:-$SCRIPTS/full_all_manifest.tsv}
[ -r "$MAN" ] || { echo "BAD_MAN=$MAN"; exit 3; }
CHUNK=${CHUNK:-50}
RAWREM=${RAWREM:-/eos/spd/scratch/users/${USER}/spdout/full_all}
LABREM=${LABREM:-/eos/spd/scratch/users/${USER}/spdout/labeled_full_pt1gev}
LOGDIR=${LOGDIR:-/eos/user/${USER}/spdout/labeled_full_pt1gev/logs}
MINPT=${MINPT:-1.0}

MNT="/tmp/eosspd_labpt_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
WORK="${TMPDIR:-/tmp/$USER}/spd_labpt_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
START=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK + 1 ))
END=$(( START + CHUNK - 1 ))

mkdir -p "$WORK" "$LOGDIR" 2>/dev/null || { echo "MKDIR_FAIL WORK=$WORK LOGDIR=$LOGDIR"; exit 3; }
LOG_EOS="$LOGDIR/labpt_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log"
STATUS_EOS="$LOGDIR/status_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.tsv"
LOG="$WORK/labpt.log"
STATUS="$WORK/status.tsv"
: > "$LOG" || { echo "LOG_FAIL $LOG"; exit 3; }
: > "$STATUS"
exec >> "$LOG" 2>&1
copy_logs() {
    mkdir -p "$LOGDIR" 2>/dev/null || true
    [ -n "${LOG_EOS:-}" ] && cp -f "${LOG:-}" "$LOG_EOS" 2>/dev/null || true
    [ -n "${STATUS_EOS:-}" ] && [ -f "${STATUS:-}" ] && cp -f "$STATUS" "$STATUS_EOS" 2>/dev/null || true
}
trap copy_logs EXIT

echo "=== labpt start $(date) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} host=$(hostname) ==="
echo "lines=${START}-${END} chunk=${CHUNK} minPt=${MINPT}"

mkdir -p "$MNT" "$WORK/out" "$WORK/apptainer"
export EOS_MGM_URL=root://eos-spd.jinr.ru:1094
eosfusebind krb5 2>&1 || true
EOS_FUSE_LOGFILE="/tmp/eosxd_labpt_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" \
    eos fuse mount "$MNT" 2>&1
sleep 2
mount | grep "$MNT" || true
mkdir -p "$MNT$LABREM"

cp -f "$MACRO" "$WORK/LabelFilterRawDataset.C" || { echo COPY_MACRO_FAIL; exit 3; }
cd "$WORK"
ROOTBIN=$(command -v root || true)
echo "system root: ${ROOTBIN:-NONE}"

pretouch() {
    local f="$MNT$1" i
    for i in 1 2 3 4 5; do
        if stat "$f" >/dev/null 2>&1 && head -c 4 "$f" >/dev/null 2>&1; then return 0; fi
        sleep 2
    done
    return 1
}

process_one() {
    local fid="$1" outname="$2"
    local raw="$MNT$RAWREM/$outname"
    local labname
    labname=$(printf 'lab_%05d.root' "$fid")
    local out="$MNT$LABREM/$labname"
    local rlog="$WORK/lab_$fid.log"
    local rc=0

    echo "--- file_id=$fid raw=$RAWREM/$outname"
    rm -f "$out" "$rlog"
    if [ ! -s "$raw" ]; then echo "RAW_MISSING $fid"; return 6; fi
    if ! pretouch "$RAWREM/$outname"; then echo "PRETOUCH_FAIL $fid"; fi

    if [ -n "$ROOTBIN" ]; then
        "$ROOTBIN" -l -b -q \
          "LabelFilterRawDataset.C(\"$raw\",\"$out\",-1,kFALSE,kFALSE,0.0,kTRUE,$MINPT,$fid)" \
          2>&1 | tee "$rlog"
        rc=${PIPESTATUS[0]}
    else
        APPTAINER_CACHEDIR="$WORK/apptainer" apptainer exec \
            --bind "$MNT:/eosspd" --bind "$WORK:/work" "$IMG" /bin/bash -lc "
                source /opt/spdroot/bin/SetEnv.sh; cd /work
                ROOT_HIST=0 root -l -b -q 'LabelFilterRawDataset.C(\"/eosspd$RAWREM/$outname\",\"/work/out/$labname\",-1,kFALSE,kFALSE,0.0,kTRUE,$MINPT,$fid)'
            " 2>&1 | tee "$rlog"
        rc=${PIPESTATUS[0]}
        if [ "$rc" -eq 0 ] && [ -s "$WORK/out/$labname" ]; then
            cp -f "$WORK/out/$labname" "$out" || rc=5
        fi
    fi

    local cin cout
    cin=$(awk '/Clusters in input:/{print $4; exit}' "$rlog" 2>/dev/null)
    cout=$(awk '/Clusters labeled:/{print $3; exit}' "$rlog" 2>/dev/null)
    [ -z "${cin:-}" ] && cin=-1
    [ -z "${cout:-}" ] && cout=-1

    if [ "$rc" -ne 0 ] || [ ! -s "$out" ]; then
        echo "LABEL_FAIL $fid rc=$rc"
        printf '%s\tFAIL\t%s\t%s\t%s\n' "$fid" "$rc" "$cin" "$cout" >> "$STATUS"
        return 4
    fi
    echo "OK $fid size=$(stat -c '%s' "$out") in=$cin out=$cout"
    printf '%s\tOK\t%s\t%s\t%s\n' "$fid" "$cin" "$cout" "$labname" >> "$STATUS"
    return 0
}

nok=0; nfail=0
while IFS=$'\t' read -r fid rel outname; do
    [ -z "${fid:-}" ] && continue
    if process_one "$fid" "$outname"; then nok=$((nok+1)); else nfail=$((nfail+1)); echo "FILE_FAILED $fid"; fi
done < <(awk -v s="$START" -v e="$END" 'NR>=s && NR<=e' "$MAN")

echo "=== labpt summary job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} ok=$nok fail=$nfail ==="
eos fuse umount "$MNT" 2>&1 || fusermount -u "$MNT" 2>&1 || true
sleep 1
mount | grep "$MNT" || echo "unmounted"
echo "=== labpt done $(date) ==="
mkdir -p "$LOGDIR" 2>/dev/null || true
cp -f "$STATUS" "$STATUS_EOS" 2>/dev/null || echo "WARN copy status fail"
cp -f "$LOG" "$LOG_EOS" 2>/dev/null || echo "WARN copy log fail"
rm -rf "$WORK"
