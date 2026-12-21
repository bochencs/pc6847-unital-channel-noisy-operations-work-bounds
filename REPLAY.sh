#!/usr/bin/env bash
set -euo pipefail
shasum -a 256 -c SHA256SUMS.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for s in check_gap.py check_universal.py check_rank.py check_weyl_audit.py check_weyl_blocks.py; do
  python3 -B "$s" > "${s%.py}.replay.log"
  diff -u "${s%.py}.log" "${s%.py}.replay.log"
  rm -f "${s%.py}.replay.log"
done
echo "REPLAY PASS: all 5 PC-6847 verification scripts matched byte-for-byte."
