#!/usr/bin/env bash
# Decoy-receptor benchmark — docking runner with shard retries.
#
# rxcmd 0.1.0 from bioconda segfaults on a minority of shards when many run at once; a single
# shard run alone completes. The committed driver marks a shard .done only on rc==0 with its
# .sd present, and skips .done shards on resume, so re-running a cell retries exactly the
# failed shards and nothing else. This loops each decoy until no shard is missing.
#
# Only the four NEW decoys are ever passed as a filter, so no committed Phase 3 cell is
# re-docked or overwritten.
set -u
REPO=/home/yangmoshi/robin/robin-g4-selectivity
PY=/home/yangmoshi/robin/.venv/bin/python
PREFIX=/home/yangmoshi/robin/tools/rxdock_prefix
NPROC=${1:-12}
PASSES=${2:-6}
cd "$REPO" || exit 1
for pass in $(seq 1 "$PASSES"); do
  for decoy in 2gdi 2qwy 3q50 4plx; do
    echo "########## pass $pass  decoy $decoy  nproc $NPROC  $(date +%H:%M:%S)"
    timeout 20000 "$PY" -I rerun_2026-12-23/scripts/benchmark_rdock.py \
        phase3_structures_docking "$PREFIX" "$NPROC" "_${decoy}_" 2>&1
  done
  missing=0
  for t in CKIT:ckit:218 KRAS:kras:236 TERRA:terra:248; do
    low=$(echo "$t" | cut -d: -f2); want=$(echo "$t" | cut -d: -f3)
    for d in 2gdi:blind 2qwy:ref 3q50:ref 4plx:ref; do
      dd=$(echo "$d" | cut -d: -f1); mm=$(echo "$d" | cut -d: -f2)
      f="phase3_structures_docking/rdock/phase3_rdock_${low}_${dd}_rdock_${mm}_s1.csv"
      got=0; [ -f "$f" ] && got=$(( $(wc -l < "$f") - 1 ))
      [ "$got" -lt "$want" ] && missing=$((missing+1)) && echo "  INCOMPLETE $f  $got/$want"
    done
  done
  echo "########## pass $pass done, $missing incomplete cells  $(date +%H:%M:%S)"
  [ "$missing" -eq 0 ] && echo "ALL CELLS COMPLETE" && break
done
