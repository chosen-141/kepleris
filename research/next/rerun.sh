#!/usr/bin/env bash
# Run with bash from the research/next directory, in a fresh checkout for a full replay.
set -euo pipefail
export V="${V:-/tmp/kepleris-galaxy}"
export OG="${OG:-/tmp/kepleris-clouds}"
export A="$V"
export PYTHONPATH="$PWD/../accelerations:$PWD/../magellanic:$PWD/../../src"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p "$V" "$OG"
tasks() {
    for program in "$@"; do
        echo "Running $program"
        python "$program.py"
    done
}
case "${1:-verify}" in
  verify) tasks audit verify_reserve regression; (cd ../priority && python verify.py); (cd ../newworlds && python verify.py) ;;
  milkyway) tasks collect bulge; python stars.py gd2 gd3 gd4 blg2 blg3; tasks census
      python galaxy.py gd; python galaxy.py blg
      tasks bulge_targets bulge_test prior_blg seasons blgmodel bspace btestspace second diskspace detest clocks gspace gtiming gdjoint spatial ;;
  clouds) (cd ../magellanic && g++ -std=c++17 -O3 unpack.cpp -lz -o "$OG/unpack" && python sources.py)
      tasks acquire check reduce project timing locate smc smctest map_smc direct joint disks recovery ;;
  crossmatch) tasks db gsearch papers; python papers.py 2202.05790 2309.14200 2510.27470 2110.02391 1903.00674 1910.07108 2608.22935 2608.26931 2203.05098 2306.10849 2407.01160 2506.05631; tasks known ;;
  validation) (export V="$V/validation"; export A="$V"; mkdir -p "$V"; tasks reserve validate reserve_map reserve_gaia)
      tasks reversal influence octave halfnull halfmap companion nearby gaia_period cohort ;;
  finish) tasks check robustness audit assemble forecast charts cards practice atlas_next ;;
  *) echo 'Choose verify, milkyway, clouds, crossmatch, validation or finish' >&2; exit 2 ;;
esac
