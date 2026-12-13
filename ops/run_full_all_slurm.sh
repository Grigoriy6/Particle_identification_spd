#!/bin/bash
#SBATCH -p cicc
#SBATCH -A users
#SBATCH -J spd_rawall
#SBATCH -N1 -n1 -c1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --output=/tmp/spd_rawall_%A.log
#SBATCH --error=/tmp/spd_rawall_%A.err

# Stage 1: production RECO -> raw trees (clusters/cells/mcparts), file_id from
# manifest line number. Also records per-file source info for metadata:
#   sources_<jobid>_<task>.tsv : file_id, rel, size_bytes, events_processed, events_dst
set -uo pipefail

if ! klist -s 2>/dev/null; then
    echo "NO_KRB: no kerberos credentials on $(hostname) (KRB5CCNAME=${KRB5CCNAME:-unset})"
    klist 2>&1 || true
    exit 42
fi
echo "KRB5CCNAME=${KRB5CCNAME:-unset}"; klist 2>&1 | sed -n '1,3p'

# Repo root: explicit SCRIPTS (recommended at sbatch) > submit dir > script location
if [ -z "${SCRIPTS:-}" ] && [ -n "${SLURM_SUBMIT_DIR:-}" ] \
   && [ -f "$SLURM_SUBMIT_DIR/Reco2RawDatasetFullMCTree.C" ]; then
    SCRIPTS="$SLURM_SUBMIT_DIR"
fi
if [ -z "${SCRIPTS:-}" ]; then
    SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd)
fi
for f in Reco2RawDatasetFullMCTree.C rootlogon.C; do
    [ -f "$SCRIPTS/$f" ] || { echo "BAD_SCRIPTS=${SCRIPTS:-unset} missing $f"; exit 3; }
done
MAN=${MAN:-$SCRIPTS/full_all_manifest.tsv}
[ -r "$MAN" ] || { echo "BAD_MAN=$MAN"; exit 3; }
IMG=/cvmfs/spd.jinr.ru/images/spdroot-4.3.3
CHUNK=${CHUNK:-50}
OUTREM=${OUTREM:-/eos/spd/scratch/users/${USER}/spdout/full_all}
LOGDIR=${LOGDIR:-/eos/user/${USER}/spdout/full_all/logs}

MNT="/tmp/eosspd_rawall_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
WORK="${TMPDIR:-/tmp/$USER}/spd_rawall_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
START=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK + 1 ))
END=$(( START + CHUNK - 1 ))

mkdir -p "$WORK" "$LOGDIR" 2>/dev/null || { echo "MKDIR_FAIL WORK=$WORK LOGDIR=$LOGDIR"; exit 3; }
LOG_EOS="$LOGDIR/rawall_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log"
STATUS_EOS="$LOGDIR/status_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.tsv"
SRC_EOS="$LOGDIR/sources_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.tsv"
LOG="$WORK/rawall.log"
STATUS="$WORK/status.tsv"
SRC="$WORK/sources.tsv"
: > "$LOG" || { echo "LOG_FAIL $LOG"; exit 3; }
: > "$STATUS"; : > "$SRC"
exec >> "$LOG" 2>&1
copy_logs() {
    mkdir -p "$LOGDIR" 2>/dev/null || true
    [ -n "${LOG_EOS:-}" ] && cp -f "${LOG:-}" "$LOG_EOS" 2>/dev/null || true
    [ -n "${STATUS_EOS:-}" ] && [ -f "${STATUS:-}" ] && cp -f "$STATUS" "$STATUS_EOS" 2>/dev/null || true
    [ -n "${SRC_EOS:-}" ] && [ -f "${SRC:-}" ] && cp -f "$SRC" "$SRC_EOS" 2>/dev/null || true
}
trap copy_logs EXIT

echo "=== rawall start $(date) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} host=$(hostname) ==="
echo "lines=${START}-${END} chunk=${CHUNK}"
echo "manifest=$MAN outrem=$OUTREM"
id

mkdir -p "$MNT" "$WORK/out" "$WORK/apptainer"
export EOS_MGM_URL=root://eos-spd.jinr.ru:1094
eosfusebind krb5 2>&1 || true
EOS_FUSE_LOGFILE="/tmp/eosxd_rawall_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" \
    eos fuse mount "$MNT" 2>&1
sleep 2
mount | grep "$MNT" || true
mkdir -p "$MNT$OUTREM"

pretouch() {
    local f="$MNT$1"
    local i
    for i in 1 2 3 4 5; do
        if stat "$f" >/dev/null 2>&1 && head -c 4 "$f" >/dev/null 2>&1; then
            return 0
        fi
        sleep 3
    done
    return 1
}

process_one() {
    local fid="$1" rel="$2" outname="$3"
    local local_out="$WORK/out/$outname"
    local eos_out="$MNT$OUTREM/$outname"
    local rlog="$WORK/run_$fid.log"
    local rc=0
    local events=-1 sizeb=-1

    echo "--- file_id=$fid $rel"
    rm -f "$local_out" "$rlog"

    sizeb=$(stat -c '%s' "$MNT$rel" 2>/dev/null || echo -1)

    if ! pretouch "$rel"; then
        echo "PRETOUCH_FAIL $fid"
        rc=99
    else
        local cmd="source /opt/spdroot/bin/SetEnv.sh && cd /macro && ROOT_HIST=0 root -l -b -q '/macro/Reco2RawDatasetFullMCTree.C(\"/eosspd$rel\",\"/out/$outname\",-1,kFALSE,kFALSE,$fid)'"
        APPTAINER_CACHEDIR="$WORK/apptainer" apptainer exec \
            --bind "$MNT:/eosspd" \
            --bind "$SCRIPTS:/macro" \
            --bind "$WORK/out:/out" \
            "$IMG" /bin/bash -lc "$cmd" 2>&1 | tee "$rlog"
        rc=${PIPESTATUS[0]}
        echo "fuse_run_rc=$rc out_size=$(stat -c '%s' "$local_out" 2>/dev/null || echo 0)"
    fi

    if [ "$rc" -ne 0 ] || [ ! -s "$local_out" ]; then
        echo "FUSE_RUN_FAIL $fid rc=$rc; trying xrdcp fallback"
        if ! xrdcp -f "root://eos-spd.jinr.ru:1094/$rel" "$WORK/in_$fid.root" >/dev/null 2>&1; then
            echo "XRDC_INPUT_FAIL $fid"
            printf '%s\t%s\t%s\t%s\t%s\n' "$fid" "$rel" "$sizeb" "-1" "-1" >> "$SRC"
            return 3
        fi
        local cmd2="source /opt/spdroot/bin/SetEnv.sh && cd /macro && ROOT_HIST=0 root -l -b -q '/macro/Reco2RawDatasetFullMCTree.C(\"/work/in_$fid.root\",\"/out/$outname\",-1,kFALSE,kFALSE,$fid)'"
        APPTAINER_CACHEDIR="$WORK/apptainer" apptainer exec \
            --bind "$WORK:/work" \
            --bind "$WORK/out:/out" \
            --bind "$SCRIPTS:/macro" \
            "$IMG" /bin/bash -lc "$cmd2" 2>&1 | tee -a "$rlog"
        rc=${PIPESTATUS[0]}
        echo "fallback_rc=$rc out_size=$(stat -c '%s' "$local_out" 2>/dev/null || echo 0)"
        if [ "$rc" -ne 0 ] || [ ! -s "$local_out" ]; then
            echo "FALLBACK_FAIL $fid rc=$rc"
            printf '%s\t%s\t%s\t%s\t%s\n' "$fid" "$rel" "$sizeb" "-1" "-1" >> "$SRC"
            return 4
        fi
    fi

    if ! cp -f "$local_out" "$eos_out"; then
        echo "COPY_OUT_FAIL $fid"
        printf '%s\t%s\t%s\t%s\t%s\n' "$fid" "$rel" "$sizeb" "-1" "-1" >> "$SRC"
        return 5
    fi

    events=$(grep -m1 'Events processed:' "$rlog" 2>/dev/null | awk '{print $NF}')
    [ -z "${events:-}" ] && events=-1
    printf '%s\t%s\t%s\t%s\t%s\n' "$fid" "$rel" "$sizeb" "$events" "-1" >> "$SRC"

    rm -f "$WORK/in_$fid.root"
    echo "OK $fid size=$(stat -c '%s' "$local_out") events=$events"
    return 0
}

nok=0
nfail=0
while IFS=$'\t' read -r fid rel outname; do
    [ -z "${fid:-}" ] && continue
    if process_one "$fid" "$rel" "$outname"; then
        nok=$((nok+1))
        printf '%s\tOK\n' "$fid" >> "$STATUS"
    else
        rc=$?
        nfail=$((nfail+1))
        printf '%s\tFAIL\t%s\n' "$fid" "$rc" >> "$STATUS"
        echo "FILE_FAILED $fid $rel rc=$rc"
    fi
done < <(awk -v s="$START" -v e="$END" 'NR>=s && NR<=e' "$MAN")

echo "=== rawall summary job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} ok=$nok fail=$nfail ==="
eos fuse umount "$MNT" 2>&1 || fusermount -u "$MNT" 2>&1 || true
sleep 1
mount | grep "$MNT" || echo "unmounted"
echo "=== rawall done $(date) ==="
mkdir -p "$LOGDIR" 2>/dev/null || true
cp -f "$STATUS" "$STATUS_EOS" 2>/dev/null || echo "WARN copy status fail"
cp -f "$SRC" "$SRC_EOS" 2>/dev/null || echo "WARN copy sources fail"
cp -f "$LOG" "$LOG_EOS" 2>/dev/null || echo "WARN copy log fail"
rm -rf "$WORK"
