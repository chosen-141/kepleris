# Testing three fast photometric clocks

See [the research report](../../ACCELERATIONS.md). This directory is an extension of [the survey](../magellanic/README.md). All source observations are public. No raw survey data are redistributed.

Start by completing the previous survey download through `python sources.py` in its directory. Set OG to that absolute cache directory. No need to repeat its discovery sweep. Use the Python dependencies from that study, Astropy and the pdftotext command from Poppler. Then run the following commands here.

```sh
export A=/tmp/ogle-extra PYTHONPATH="$PWD:$PWD/../magellanic" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python manifest.py
python baseline.py
python halves.py
python travel.py
python test_bound.py
python space.py
python timings.py
python independent.py
python position.py
python literature_checks.py --query
```

The extra files require about 1.1 GB. The manifest records the actual 93 MAST TESSCut files, coordinates and direct survey assets. Rerun to resume missing files. Service-generated FITS headers or live catalogues may change, in which case compare new data and preserve the original hashes before making a separate release. `python manifest.py --check` verifies a populated cache offline. OpenAlex searches are supporting literature checks, separate from the numerical pipeline. Download failures for Gaia light curves and SIMBAD left gaps in the review.

Target shorthand uses the cloud initial followed by the last five digits of the current OGLE eclipsing binary name. Times are HJD minus 2450000 or the approximate equivalent for TESS. Rates are seconds per Julian year and positions are J2000 catalogue coordinates in degrees. The columns called score or power are ranking statistics. They cannot be converted directly into false-alarm probabilities. The time-dependent signals of other sources in these crowded fields and the observing window of TESS must be considered.
