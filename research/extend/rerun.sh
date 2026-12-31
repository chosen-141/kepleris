#!/usr/bin/env bash
set -euo pipefail
export W="${W:-/tmp/kepleris-extend}" OG="${OG:-/tmp/kepleris-clouds}" V="${V:-/tmp/kepleris-galaxy}" H="${H:-/tmp/kepleris-history}"
export A="${A:-$V}" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR="$W/mpl"
export PYTHONPATH="$PWD/../next:$PWD/../accelerations:$PWD/../magellanic:$PWD/../../src"
mkdir -p "$W"
tasks(){
  for stage in "$@";do echo "Running $stage"; python "$stage.py";done
}
case "${1:-verify}" in
verify) tasks verify; (cd ../sourcecheck && python verify.py); (cd ../history && python verify.py); (cd ../ephemerides && bash rerun.sh verify);;
screen) python driftsearch.py gd 4; python driftsearch.py gd 3; python driftsearch.py blg 3
    tasks follow; python curvature.py gd4; python curvature.py blg3;;
forecast) tasks future; python predict.py early; tasks broad cadence summary transfer second_date;;
timing) tasks seasons coherence split_fit orbits velocities rvstress nullwaves ensemble depth;;
fourier) bash residual.sh; tasks flag neighbours pairs counts origin locate;;
archives) tasks gaia external rotation stress gaia_bulge;;
papers) tasks references prior literature prior_tables;;
images) tasks sky; python predict.py sky;;
retry) python retry.py "${2:-20}"; python predict.py sky;;
finish) tasks plots dossiers exercise atlas verify;;
*) echo 'Use verify, screen, forecast, timing, fourier, archives, papers, images, retry or finish';exit 2;;
esac
