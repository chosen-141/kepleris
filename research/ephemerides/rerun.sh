#!/usr/bin/env bash
# Use a fresh workspace for live replays. Invoke from the research/ephemerides folder.
set -euo pipefail
export W="${W:-/tmp/kepleris-timing}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p "$W"
case "${1:-verify}" in
  verify) python tests.py ;;
  acquire) python targets.py; python collect.py --replay ;;
  fit) python batch.py; python trends.py; python transfer.py; python trajectory.py; python offset.py; python clocks.py; python holdback.py; python inject.py; python plot.py; python tests.py ;;
  search) python papers.py; python references.py 2505.07927 2409.12069 2508.18355; python literature.py ;;
  *) echo 'Choose verify, acquire, fit or search' >&2; exit 2 ;;
esac
