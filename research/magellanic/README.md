# Magellanic Cloud searches

Run here on Linux with Python 3.12, NumPy, SciPy, pandas, Numba, requests and Matplotlib, plus g++ and zlib headers. The four OGLE archives need about 3.5 GB of working space. Set OG outside the repository.

```sh
export OG=/tmp/kepleris-ogle OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$OG"
g++ -std=c++17 -O3 unpack.cpp -lz -o "$OG/unpack"
python sources.py 2>"$OG/skipped"
python inventory.py
python phase.py
python sweep.py
python secondary.py
python literature.py
python related.py
```

The download command checks hashes and builds local binary indices. The compact format assumes little-endian Linux. If an unpack fails remove the corresponding incomplete .bin and .csv before restarting. Use a new cache on any source change. The residual scan resumes from the last complete CSV row. Use a new output path if changing search parameters. Rates refer to the observed clock and use seconds per Julian year. Photometric time is HJD minus 2450000 throughout. The second harmonic has twice the orbital phase. Its fitted curvature coefficient therefore multiplies minus period squared divided by 365.25 to give days per year. All initial ranking statistics are screening measurements.

The photometry belongs to the Optical Gravitational Lensing Experiment. Use the archive citations and acknowledgments in the survey READMEs. See Głowacki et al. (2024), Acta Astron. 74, 241 [arXiv 2503.15596](https://arxiv.org/abs/2503.15596), Graczyk et al. (2011) for the OGLE-III LMC data and Pawlak et al. (2013) for the SMC. The project supplies code, digests and derived measurements. Get survey data directly from the URLs in [sources.csv](sources.csv).
