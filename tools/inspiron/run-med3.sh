#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
# MV2 (Munim, Inc.) medicine batch 3 for Inspiron. Written by AI agents (Claude) working in MV2's name.
# kfre-sim3-v1: simulation v3 (findings/sim3-prereg-2026-12-02.md), code tag v0.2.10.
# Synthetic data only, standard-library Python, no downloads besides the public git clone.
# Start:  systemd-run --user --collect --unit=mv2-med-batch3 -p CPUWeight=1 -p MemoryMax=3G sh ~/mv2-med/run-med3.sh
# Resumable: a job whose out/<job>/done.txt exists is skipped. Results land in ~/mv2-med/out,
# which the MV2-med-mirror task copies to the Dell every 30 minutes.
set -u
B="$HOME/mv2-med"
OUT="$B/out"
PY="$B/venv/bin/python"
REPO="https://github.com/munimtechnologies/kfre-transport.git"
mkdir -p "$OUT"
cd "$B" || exit 1

log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$OUT/progress.log"; }

clone() {
  tag="$1"
  if [ -d "$B/src-$tag/kfretransport" ]; then return 0; fi
  for i in 1 2 3 4 5 6; do
    rm -rf "$B/src-$tag"
    if git clone --quiet --depth 1 --branch "$tag" "$REPO" "$B/src-$tag"; then
      (cd "$B/src-$tag" && git rev-parse HEAD) > "$B/src-$tag.sha"
      return 0
    fi
    sleep 300
  done
  return 1
}

step() {
  sj="$1"; sn="$2"; shift 2
  t0=$(date +%s)
  "$@" > "$OUT/$sj/$sn.stdout.txt" 2> "$OUT/$sj/$sn.stderr.txt"
  rc=$?
  t1=$(date +%s)
  printf '%s\t%s\t%s\n' "$sn" "$rc" "$((t1 - t0))" >> "$OUT/$sj/steps.tsv"
  log "$sj $sn rc=$rc seconds=$((t1 - t0))"
  return $rc
}

begin() {
  if [ -f "$OUT/$1/done.txt" ]; then log "$1 already done, skipped"; return 1; fi
  rm -rf "$OUT/$1"
  mkdir -p "$OUT/$1/out"
  log "$1 start"
  return 0
}

finish() { echo "$2" > "$OUT/$1/done.txt"; log "$1 finished: $2"; }

log "batch3 start; $($PY --version 2>&1); host $(hostname); nproc $(nproc)"

J=kfre-sim3-v1
if begin "$J"; then
  if clone v0.2.10; then
    cp "$B/src-v0.2.10.sha" "$OUT/$J/source-sha.txt"
    W="$B/w-sim3"; rm -rf "$W"; mkdir -p "$W"
    cp -r "$B/src-v0.2.10/kfretransport" "$W/"
    cd "$W"
    if step "$J" run-01 "$PY" -m unittest -v kfretransport.test_sim3 kfretransport.test_sim2; then
      # smoke test of the worker pool (tiny, not graded); fall back to one worker if it fails
      NW=3
      if ! step "$J" run-02 "$PY" -m kfretransport.sim3 --n 3000 --reps 1 --reps-secondary 1 --cal-reps 2 --scenarios T69 --workers 3 --out-dir "$W/smoke"; then
        NW=1
        log "$J worker-pool smoke test failed; the main run uses 1 worker"
      fi
      echo "$NW" > "$OUT/$J/workers.txt"
      if step "$J" run-03 "$PY" -m kfretransport.sim3 --workers "$NW" --out-dir "$OUT/$J/out"; then finish "$J" ok; else finish "$J" run-failed; fi
    else finish "$J" tests-failed; fi
    cd "$B"
  else finish "$J" clone-failed; fi
fi

log "batch3 end"
date -u +%Y-%m-%dT%H:%M:%SZ > "$OUT/ALL-DONE-3.txt"
