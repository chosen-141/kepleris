# Stellar signal atlas

Serve the static files from the repository root with `python -m http.server 3000 --directory docs --bind 127.0.0.1`, then open <http://127.0.0.1:3000/>. Browser security can block JSON requests from a double-clicked HTML file. GitHub Pages can serve the same files from the `main` branch, `/docs` folder. No build, third-party scripts, tracking or API keys are required.

The atlas reads three versioned snapshots each time the page loads. Its plots and statistics do not query live archives. The illustrated transit in the masthead is decorative.

* `docs/data.json` supplies the survey sample, classifications and recovery tests. Follow [the pipeline instructions](../REPRODUCIBILITY.md) to regenerate it. Each target contains arrays of time and brightness, hours from transit and brightness, and trial period and BLS power. The explorer displays a subset of the full candidate catalogue.
* `docs/focus.json` contains the 140 finite sector 1 samples with quality flag zero in BTJD 1341.85–1342.05 for TIC 231090784. Generate it with `python dashboard/focus.py /path/to/tess2018206045859-s0001-0000000231090784-0120-s_lc.fits`. The plotted percent change uses median PDCSAP flux over the entire clean sector. A local baseline can give a different flare amplitude.
* `docs/rank.json` is a compact subset of [the Kepler rankings](../research/catalog_rank.csv). After regenerating that file and its metrics, run `python dashboard/rank.py`. The unfiltered order gives each star’s rank. The ratio is the geometric mean of noise relative to peer medians over the 14 durations. Only this Kepler table uses the Kirk cross-match.

## Testing and inspection

Run `python -m pip install playwright`, install Chromium with `python -m playwright install chromium` if no system Chromium is available, then execute `python dashboard/check.py`. The test starts a temporary loopback server and checks four viewport widths, both searches, filtering, all three plot types, keyboard selection, zoom and SVG download. To inspect any plot manually, focus it and use the arrow keys. Press Escape to return to the initial view.

## Extended follow-up

The cross-prediction panel in index.html contains the measured and predicted coefficients from [projection.csv](../research/full/projection.csv) rounded to 0.01 ppm and the per-quarter squared errors from the same table. Select the flux product and sine or cosine component. The displayed quarter count uses total residual error for the selected flux series. The original survey sample and its controls remain separate. The extended analysis and scripts are linked in [the new report](../FOLLOWUP.md).
