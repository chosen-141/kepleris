# V31 and the off-target signal in KOI-4909.01

**The 3.3064-day dips have a Kepler archive counterpart.** Kepler's pipeline registered events on the neighboring target KIC 2437897. Its published difference-image offsets point back toward KIC 2437884, the star now under investigation. Ground surveys had already classified a variable at the latter position as an eclipsing binary, with inconsistent periods. The useful result here is the link between these records and a check of which period and location explain the events. This evidence cannot establish a new planet or a first detection.

## How two stars became one signal in the archive

[KOI-4909.01](https://exoplanetarchive.ipac.caltech.edu/overview/KOI-4909.01) is a false positive on KIC 2437897, around 6.5″ from KIC 2437884. Kepler's DR25 record has the centroid flag set, the comment `CENT_RESOLVED_OFFSET---HALO_GHOST` and no stellar-eclipse flag. The label addresses the candidate on the catalogued target. It does not classify the true source of the displaced signal.

We queried the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/Kepler_KOI_docs.html) for both objects. For each Kepler Object of Interest (KOI) and threshold-crossing event (TCE) release we added the **KIC-referenced** difference-image sky offsets to its own aperture target coordinates. The east offset in arcseconds was divided by 3,600 cos(dec) before adding to RA in degrees. For comparison, the [IRIS fit](../transit_fit.csv) gives 3.30640587 d and BKJD 132.40804. BKJD is BJD minus 2,454,833.

| Release on KIC 2437897 | Period (d) | Epoch (BKJD) | East, north from target (″) | Distance to KIC 2437884 Gaia position (″) |
|---|---:|---:|---:|---:|
| Q1–12 KOI | 1.65320653 | 132.40623 | −4.311, −4.734 | 0.123 |
| DR24 TCE | 3.30639 | 132.412 | −4.430, −4.835 | 0.080 |
| DR25 KOI | 1.65320144 | 132.40988 | −4.410, −4.814 | 0.094 |
| DR25 TCE | 3.30637 | 132.414 | −4.410, −4.814 | 0.072 |

The DR25 TCE lists 403 transits, 225.1 ± 30.5 ppm depth and 1.763 ± 0.886 h duration in that aperture. Its projected position is (290.260240°, +37.785853°). The reported offset errors are 0.113″ east and 0.083″ north. We compare to the Gaia reference epoch 2016.0 position. Proper motion moves the source by around 0.015″ over 6.5 years. The extra digits in the [release calculations](releases.csv) show arithmetic precision. Systematic errors, rounded target coordinates and differences between catalogues limit the accuracy. The releases reuse the same Kepler photons and some of the same offset measurements.

**The factor-of-two discrepancy is already present in Kepler's products.** Twice the DR25 KOI period differs from the IRIS result by 0.26 seconds, and its epoch by 2.66 minutes. At cycle 440 near the end of Kepler the doubled KOI ephemeris predicts the IRIS dip within 0.76 minutes. This uses the first epoch difference in minutes plus 440 times the period difference in seconds divided by 60. DR24 and DR25 TCE periods match the longer cycle directly. This is consistent with [primary and weaker half-phase events](../transit_tests.csv). A periodic dip in flux from the neighboring aperture and a centroid displacement toward V31 are expected if V31 or an unresolved neighbor caused the dips. The pipeline's planet radius and stellar parameters for KIC 2437897 cannot simply be applied to KIC 2437884.

## The ground-based history

| Record | Published evidence |
|---|---|
| [Mochejska et al. 2002](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/123/3460&-c=290.26026%20%2B37.78584&-c.rs=5) | V31 at (290.26027°, +37.78592°), 1.5362 d. [VSX V627 Lyr](https://www.aavso.org/vsx/index.php?view=detail.top&oid=137421) carries this period and an ELL label. |
| [Mochejska et al. 2003, p. 9](https://arxiv.org/pdf/astro-ph/0303002#page=9) | The authors report that they could not recover coherent variability at the earlier period for V31. |
| [Bruntt et al. 2003, Table 4](https://arxiv.org/pdf/astro-ph/0308072#page=9) | V31, Stetson ID 11307, classified as a close eclipsing binary with period 3.34154 d and V amplitude 0.015 mag. |
| [Mochejska et al. 2005, Table 4](https://arxiv.org/pdf/astro-ph/0501145#page=16) | V31 appears in the eclipsing binary table at 3.3147 d. Amplitudes are 0.021 mag in R and 0.036 in V. [Machine-readable row](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/129/2856/var&ID=V31). |
| [de Marchi et al. 2007](https://doi.org/10.1051/0004-6361:20077386) | The [catalogue](../priority/demarchi.csv) records V31 as LON with no period. |
| [Sanjayan et al. 2023, Table 3](https://arxiv.org/abs/2303.07422v1) | KIC 2437884 and Gaia 2051293427302195584 are associated with 3.23 d rotational variability. |

The 3.3147 and 3.34154 d values differ from the Kepler dip period by about 0.25% and 1.06%. Their identification with the same physical clock remains uncertain. Brightness changes from spots, aperture dilution, sample timing and blends can complicate the comparison. The earlier 1.5362 d differs appreciably from the KOI period of 1.6532 d. It is unsafe to merge them as a single harmonic.

## Host identification and remaining blends

[ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=122364417) cross-identifies KIC 2437884 with TIC 122364417, 2MASS J19210245+3747091, UCAC4 639-065994 and Gaia DR3 2051293427302195584. It returned empty TOI, community TOI and planet parameter lists. The cumulative KOI query for **2437884 itself** returned no rows. The [positional search](neighbors.csv) also covers the DR25 TCE list, the 2016 [Kepler eclipsing binary catalogue](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/151/68/catalog), the TOI list and the Archive's composite planet table in a local rectangle. The nearest confirmed planet host in that query is Kepler-156 at 167″.

Gaia G = 16.871, BP−RP = 1.172 and Pan-STARRS g−r ≈ 0.694 describe the dominant light. VSX also lists KU B5 and a hot subdwarf spectral label. The discrepancy warrants care with blended source identities. [Hunt & Reffert](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/673/A114/members&GaiaDR3=2051293427302195584) assign a cluster membership probability of 0.688. [Cantat-Gaudin & Anders](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/633/A99/members&Source=2051293427302195584) give 1.00 for the same numeric DR2 ID. These are model-specific membership estimates. They cannot determine which component varies.

The [Hubble Source Catalog v3](hubble.csv) places match 27548810 within 0.0094″ of the bright Gaia star. Another match, 93518905, lies 0.608″ from Gaia and 0.559″ from the projected DR25 TCE position. All four of its records carry flags and automatic versus aperture magnitudes differ by several magnitudes. Other nearby catalogue entries also need image-level verification. Treat these as possible blends or extraction artifacts. The Hubble data alone do not identify the source of the eclipses.

## Reproduce

The [query log](queries.csv) records 35 successful OpenAlex works searches with the text shown and up to ten results per query. These include recent literature, periods, alternate names and both KIC numbers. I did not find a paper in those results explicitly joining KOI-4909.01 to V31. Search indexes can miss individual table entries and recent work. The historical eclipse classifications and Kepler pipeline records already establish substantial prior evidence.

After restoring the [parent stamp cache](../RUN.md), its `priority/suba` VizieR response and the IRIS fit, run these commands from the repository root.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python research/stamps/transit_lit/audit.py research/stamps/cache/transit_lit --fetch
```

The [29 source URLs and digests](sources.csv) include the targeted NASA queries and literature PDFs. Omitting `--fetch` uses cached files. VizieR headers and online records can change. The script regenerates the releases, neighbors and Hubble tables. The literature interpretation and search log describe the retrieved sources. No additional Kepler light curves were downloaded in this audit.
