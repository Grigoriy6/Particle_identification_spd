#!/bin/bash
# Build a Slurm manifest for the full SPD dataset.
# Columns (TAB): file_id, input path relative to EOS root, output name.
# file_id is the 1-based line number in names.txt (NOT the file number in the
# file name: the production numbering is not contiguous).
set -euo pipefail

SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
NAMES=${1:-$HOME/names.txt}
NFILES=${2:-9899}
OUT=${3:-$SCRIPTS/full_all_manifest.tsv}

[ -r "$NAMES" ] || { echo "ERROR: cannot read $NAMES" >&2; exit 1; }

awk -v n="$NFILES" '
    NR <= n {
        rel = $0
        sub(/^davs:\/\/eos-spd\.jinr\.ru:8000/, "", rel)
        printf "%d\t%s\tout_%05d.root\n", NR, rel, NR
    }
' "$NAMES" > "$OUT"

lines=$(wc -l < "$OUT")
[ "$lines" -eq "$NFILES" ] || {
    echo "ERROR: expected $NFILES lines, got $lines" >&2
    exit 1
}

dups=$(cut -f2 "$OUT" | sort | uniq -d | head)
[ -z "$dups" ] || { echo "ERROR: duplicate inputs:" >&2; echo "$dups" >&2; exit 1; }

bad=$(awk -F'\t' 'NF!=3 || $1=="" || $2!~/^\/eos\// || $3!~/^out_[0-9][0-9][0-9][0-9][0-9]\.root$/' "$OUT" | head)
[ -z "$bad" ] || { echo "ERROR: malformed manifest rows:" >&2; echo "$bad" >&2; exit 1; }

echo "OK manifest=$OUT lines=$lines file_id=1..$NFILES"
echo "first: $(head -1 "$OUT")"
echo "last:  $(tail -1 "$OUT")"
