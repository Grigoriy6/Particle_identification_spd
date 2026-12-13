#!/bin/bash
# Run exactly one grid config:  run_one.sh <index>   (0-based line in grid.txt)
#   --print <index>  : only print the command that would be executed
set -u
if [ "${1:-}" = "--print" ]; then shift; print=1; else print=0; fi
i=${1:?usage: run_one.sh [--print] <index>}
here=$(cd "$(dirname "$0")" && pwd)
cfg=$(sed -n "$((i+1))p" "$here/grid.txt")
if [ -z "${cfg:-}" ]; then echo "no config for index $i" >&2; exit 2; fi
cd "$here/../.." || exit 3
cmd=(root -n -l -b -q "BDTTrainBinary.C+(\"$cfg\")")
if [ "$print" = "1" ]; then printf '%s ' "${cmd[@]}"; echo; exit 0; fi
mkdir -p "$here/logs"
exec "${cmd[@]}"
