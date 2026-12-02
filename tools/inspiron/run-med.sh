#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
# MV2 (Munim, Inc.) medicine batch for Inspiron. Written by AI agents (Claude) working in MV2's name.
# Runs four pre-registered kfre-transport jobs exactly as they were filed in the Blade compete
# queue (same git tags, same commands, same seeds), because that queue has held them 5-13 days.
# Differences from the container: Ubuntu's python3 (version logged) instead of python:3.12,
# and outputs go to ~/mv2-med/out/<job>/out instead of /out.
# Start:  systemd-run --user --collect --unit=mv2-med-batch -p CPUWeight=1 -p MemoryMax=2G sh ~/mv2-med/run-med.sh
# Resumable: a job whose out/<job>/done.txt exists is skipped.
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
    sleep 120
  done
  return 1
}

# step JOB STEPNAME CMD... : runs CMD in the current directory, logs rc and seconds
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

log "batch start; $($PY --version 2>&1); host $(hostname); nproc $(nproc)"

# 1. kfre-power-v1 (queue id 1fd25f8fb007): tag v0.2.4 + run_power.py from run 20261117T163326Z
J=kfre-power-v1
if begin "$J"; then
  if clone v0.2.4; then
    W="$B/w-power"; rm -rf "$W"; mkdir -p "$W"
    cp -r "$B/src-v0.2.4/kfretransport" "$W/"
    cp "$B/inputs/run_power.py" "$W/"
    cd "$W"
    if step "$J" run-01 "$PY" -m unittest -v kfretransport.test_power kfretransport.test_selection; then
      if step "$J" run-02 "$PY" run_power.py "$OUT/$J/out"; then finish "$J" ok; else finish "$J" run-failed; fi
    else finish "$J" tests-failed; fi
    cd "$B"
  else finish "$J" clone-failed; fi
fi

# 2. kfre-nhanes-v1 (queue id 18683427b1a1): tag v0.2.2, downloads public NHANES 2007-2018 files
J=kfre-nhanes-v1
if begin "$J"; then
  if clone v0.2.2; then
    W="$B/w-nhanes"; rm -rf "$W"; mkdir -p "$W" "$B/data/nhanes"
    cp -r "$B/src-v0.2.2/kfretransport" "$W/"
    cd "$W"
    if step "$J" run-01 "$PY" -m unittest -v kfretransport.test_nhanes kfretransport.test_metrics kfretransport.test_pool kfretransport.test_equations; then
      if step "$J" run-02 "$PY" -m kfretransport.nhanes --data-dir "$B/data/nhanes" --out-dir "$OUT/$J/out"; then finish "$J" ok; else finish "$J" run-failed; fi
    else finish "$J" tests-failed; fi
    cd "$B"
  else finish "$J" clone-failed; fi
fi

# 3. kfre-sim2-v1 (queue id d1a4de33842f): tag v0.2.6, prereg findings/sim2-prereg-2026-11-19.md
J=kfre-sim2-v1
if begin "$J"; then
  if clone v0.2.6; then
    W="$B/w-sim2"; rm -rf "$W"; mkdir -p "$W"
    cp -r "$B/src-v0.2.6/kfretransport" "$W/"
    cd "$W"
    if step "$J" run-01 "$PY" -m unittest -v kfretransport.test_sim2 kfretransport.test_nested; then
      if step "$J" run-02 "$PY" -m kfretransport.sim2 --reps 200 --n 20000 --seed 20261119 --out-dir "$OUT/$J/out"; then finish "$J" ok; else finish "$J" run-failed; fi
    else finish "$J" tests-failed; fi
    cd "$B"
  else finish "$J" clone-failed; fi
fi

# 4. kfre-sim-v1 (queue id d858e74830fb): the workdir of run 20261116T021804Z, copied as is
J=kfre-sim-v1
if begin "$J"; then
  W="$B/w-sim"; rm -rf "$W"
  cp -r "$B/inputs/kfre-sim" "$W"
  cd "$W"
  if step "$J" run-01 "$PY" -m unittest discover -v; then
    if step "$J" run-02 "$PY" -m kfretransport.sim --k 200 --n 10000 --seed 20261116 --out-dir "$OUT/$J/out"; then finish "$J" ok; else finish "$J" run-failed; fi
  else finish "$J" tests-failed; fi
  cd "$B"
fi

log "batch end"
date -u +%Y-%m-%dT%H:%M:%SZ > "$OUT/ALL-DONE.txt"
