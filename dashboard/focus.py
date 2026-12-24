"""Extract a high-cadence TESS event for the field note."""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

source = Path(sys.argv[1])
if source.name != "tess2018206045859-s0001-0000000231090784-0120-s_lc.fits":
    raise ValueError("Expected TIC 231090784 sector 1 SPOC light curve")
data = fits.getdata(source, 1)
t, f = data["TIME"], data["PDCSAP_FLUX"].astype(float)
good = (data["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(f)
keep = good & (t >= 1341.85) & (t <= 1342.05)
flux = 100 * (f[keep] / np.median(f[good]) - 1)
out = {"source": source.name,
       "points": np.column_stack([t[keep].round(7), flux.round(5)]).tolist()}
assert out["points"]
(Path(__file__).resolve().parents[1] / "docs/focus.json").write_text(
    json.dumps(out, separators=(",", ":"), allow_nan=False) + "\n"
)
