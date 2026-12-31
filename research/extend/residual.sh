#!/usr/bin/env bash
set -euo pipefail
g++ -O3 -std=c++17 residual.cpp -o "$W/residual" -l:libfftw3f.so.3
awk -F, 'FILENAME==ARGV[1]{seen[$2]=1;next}FILENAME==ARGV[2]{if($1=="I"&&$4>=300&&!($2 in seen))idx[$2]=$3" "$4;next}{split($0,c,/ +/);if(c[1] in idx && c[2]!="-" && c[2]<18 && c[4]>.16 && c[4]<100) print c[1],idx[c[1]],c[4],c[2]}' "$V/gd_phot_ogle3.tar.gz.csv" "$V/gd_phot_ogle4.tar.gz.csv" "$V/gd_ecl.dat" "$V/gd_ell.dat" > "$W/index"
"$W/residual" > "$W/total"
