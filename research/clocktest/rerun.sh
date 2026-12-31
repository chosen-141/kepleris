#!/usr/bin/env bash
set -euo pipefail
export X="${X:-/tmp/kepleris-clock}" W="${W:-/tmp/kepleris-extend}" V="${V:-/tmp/kepleris-galaxy}" OG="${OG:-/tmp/kepleris-clouds}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR="$X/mpl" A="$V"
export PYTHONPATH="$PWD/../extend:$PWD/../next:$PWD/../accelerations:$PWD/../magellanic:$PWD/../../src"
mkdir -p "$X" "$X/space" "$X/follow" "$V" "$OG" "$W"
tasks(){ for stage in "$@";do echo "Running $stage"; python "$stage.py";done; }
case "${1:-verify}" in
verify) tasks verify;;
archives) (cd ../next; python collect.py blg_README blg_ident.dat blg_ecl.dat blg_ell.dat blg_remarks.txt gd_ident.dat gd_remarks.txt gd_ecl.dat gd_ell.dat gd_phot_ogle4.tar.gz; python bulge.py)
    (cd ../magellanic; g++ -std=c++17 -O3 unpack.cpp -lz -o "$OG/unpack"; python sources.py);;
papers) tasks sources previous contacts machine literature_search update;;
historical) tasks fetch target panel harmonic ensemble; python timing.py bd; tasks substellar curvature;;
hong) tasks hong merger older longclock extrapolate later validate stress periods leave arcs forecast comparison direction nearby;;
satellites) python satellite.py gaia tess; tasks independent; python follow.py gaia tess; tasks forced satellite_phase;;
clouds) tasks cloud extra_scan cloud_check cloud_fit cloud_sources preprints check_ids vault; python vault.py gaia
    tasks backwards baseline smc velocity redness early robustness halves shorttest quick alias_lit fields_lit;;
south) tasks space_clouds final_space; tasks extra_space evaluate images crowd;;
review) tasks test3437 score3437 challenge; python -c "import final_space; final_space.run('challenge.csv','paired_test')"; tasks unbinned spacecraft inspect_phase audit_review;;
report) tasks inventory results observe figures transfer quick_plot atlas verify; python brief.py;;
*) echo 'Use verify, archives, papers, historical, hong, satellites, clouds, south, review or report';exit 2;;
esac
