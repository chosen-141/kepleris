# NGC 6791 · Which star varies?

**Three candidate host changes recover ground-based positions published in 2007.** The periods and locations agree with V23, 09831_9 and 07483_9 in [de Marchi et al.](https://doi.org/10.1051/0004-6361:20077386) The Kepler light curves in [Sanjayan et al. (2023), Tables 1, 4 and 5](https://arxiv.org/abs/2303.07422v1) appear associated with brighter neighboring Gaia IDs. One case also has the expected phase in separate Gaia epoch photometry. V522 Lyr is more ambiguous. A fifth signal remains displaced from the only listed star. None should be counted as a new variable.

## Earlier positions

Distances below are from the earlier ground-based position to each candidate Gaia source, in arcseconds. The final column gives twice the inverse median frequency of the Kepler stamp localizations, which estimates the full period for a double wave. It does not prove binarity or resolve the rotation versus orbital ambiguity.

| Stamp | Earlier record | Period, d | To proposed source | To Sanjayan ID | Stamp period, d |
|---|---|---:|---:|---:|---:|
| 6791-02 | Mochejska V06, V522 Lyr | 0.2790 | 0.693 | **0.044** | 0.27903 |
| 6791-06 | de Marchi V23, V691 Lyr | 0.27180 | **0.343** | 2.042 | 0.27183 |
| 6791-29 | de Marchi 09831_9 | 0.29488 | **0.195** | 1.897 | 0.29468 |
| 6791-39 | de Marchi 07483_9 | 0.43750 | **0.316** | 1.864 | 0.43711 |
| 6791-42 | No match within 3″ | — | — | — | 0.51328 |

The [host table](hosts.csv) gives Gaia, Pan-STARRS and Hubble Source Catalog (HSC) identifiers, angular offsets, magnitudes and membership information. KIC identifies the published Kepler entry for a pair. The role `gaia_nearest` denotes the proposed source and `paper_gaia` the literature association. We used coordinate-wise medians of the available [Kepler positions](../positions.csv) for a descriptive check. The ground-based positions and Gaia DR3 positions are at different epochs. We have not applied a common local astrometric transformation. The [de Marchi comparison](demarchi.csv) preserves all 341 positions in [VizieR J/A+A/471/515](https://doi.org/10.26093/cds/vizier.34710515), including entries without a periodic signal. It lists up to two Gaia sources and the closest stamp within 3″. The parent 15 arcmin Gaia cone with G < 21 covers only part of the ground survey. Of 341 entries, 233 have a Gaia match and 26 a stamp match by this positional rule. Blank entries can reflect this footprint.

## V691 Lyr shows the predicted wave in Gaia

Gaia DR3 2051291228279112448 has an RS classifier label with score 0.472. Its neighbor 2051291228279113216 lacks a Gaia variability flag. We retained 46 of 47 G visits accepted by Gaia variability processing from [I/355/epphot](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/epphot&Source=2051291228279112448). The unweighted Lomb–Scargle maximum over 0.1–15 cycles/day with 24 samples per inverse baseline is at 7.357620 cycles/day. Twice the frequency predicted from Sanjayan's 0.27182769-day period is 7.357602.

The [independent fold](gaia_fold.csv) uses transit times in JD − 2455197.5 and the published minimum at BJD 2454964.81810. Positive magnitude deviations mean dimming. A fixed-frequency cosine and sine explain 74.45% of the G variance with semiamplitude 26.2 millimagnitudes. Correlation with the **fixed phase** dimming cosine is +0.856 overall, +0.802 and +0.931 in the chronological halves. [Results](gaia_period.csv) include a control that rotates phases independently per integer observing day, retaining within-day differences. None of 10,000 draws over 31 blocks matched the absolute correlation. This conditional diagnostic assumes exchangeable day phases and ignores the wider target selection. It is not a calibrated false-alarm probability. Restoring the one rejected observation gives a fixed-phase correlation of +0.761. Requiring all nine CCDs on retained visits leaves 38 observations and gives +0.862. The phase agreement favors this Gaia source even though Gaia and the ground survey assigned different variability classes.

## Two faint stars resolve the cluster ambiguity

- **6791-29** matches 09831_9, an EW variable with V = 20.902 and reported amplitude 0.300 mag. HSC 53015145 matches Gaia DR3 2051105720049095168 within 0.024″, with ACS F606W = 20.880. The brighter KIC 2438148 association is Gaia 2051105720053889536, G = 16.613. Its HSC measurements are flagged. Assigning a short orbital period to the bright star would conflate the two objects.
- **6791-39** matches 07483_9, classified RO2 with V = 21.367 and amplitude 0.170 mag. HSC 100624555 matches Gaia 2051105273372213248 within 0.016″. ACS F435W is 22.653 versus 19.238 for HSC 45116951 at the published Gaia ID. The earlier variability establishes a plausible faint counterpart. The double wave alone leaves its mechanism open.

[Hubble fluxes](hst.csv) give individual HSC v3 detections, product names, raw catalogue FluxAper2, aperture and automatic magnitudes, and flags. The 19 photometric records cover six HSC matches and nine distinct image products. HST resolves the pairs. Sparse and combined exposures cannot determine their periods. [Hunt & Reffert membership probabilities](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/673/A114/members) are 0.884 and 0.496 respectively for the **bright** published associations. [Cantat-Gaudin & Anders](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/633/A99/members) list probability 1.00 for the same numeric DR2 ID as the bright 6791-29 star. Neither faint source has a matched probability in these queries. The de Marchi membership fields read `nmB06` and `m` respectively. These historical codes should remain separate from modern probabilities. Gaia parallaxes of −0.67 ± 1.27 and −1.44 ± 1.02 mas for the faint pair are too imprecise to infer cluster membership.

## V522 Lyr has conflicting evidence

[Mochejska et al. (2002), V06](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/123/3460&-c=290.26117%20%2B37.81342&-c.rs=5) and VSX V0522 Lyr both favor the brighter position. The two Gaia stars are roughly 0.70″ apart. Gaia reports multi-peak images in 69% of the brighter star's astrometric windows and RUWE 2.39. The fainter source lacks a five-parameter astrometric solution. HSC resolves both. Their catalogue coordinates agree with Gaia to 0.027″ or better.

[WFC3 F502N photometry](v522.csv) includes all four measurements of HSC 97330899 at the proposed Gaia 2051293530375014784 and three matched images of the brighter HSC 40208399. Two analyses of the same Kepler data give similar predicted dimming. We use the published eclipse BJD 2454964.57880 ± 0.00001 and period 0.279027932 ± 0.000000031 days, plus the [Kepler IRIS second harmonic](../frequencies.csv). The latter uses 0.279027833962 days and phase −0.03861549 cycles at BKJD 850. Dimness is positive. For the literature ephemeris the predictor is cos(4π orbital phase). For IRIS it is minus the cosine of the second harmonic's flux phase.

The HSC times are midpoints of reported image intervals, converted from assumed UTC MJD to approximate BJD TDB with a geocentric correction. We propagate published epoch and period errors in quadrature, ignoring covariance. The formal orbital phase uncertainty is 0.00022–0.00111 cycles. For IRIS we tabulate the period contribution alone in harmonic cycles. The observed segment phase scatter of 0.00455 cycles and model drift can add further error. The actual distribution of exposures dominates. Half the image interval spans **0.051–0.204 orbital cycles**, so the midpoints do not define precise instantaneous phases.

[Field comparisons](v522_check.csv) subtract per-image median offsets of unflagged sources with magnitudes 14–23 appearing in the same images within 45″. For the candidate, four unflagged aperture magnitudes span 0.379 mag after correction versus 0.047 for the median of 34 comparison stars. Correlations with predicted dimming are +0.956 and +0.966. With only four points these are suggestive. The bright star has one flagged measurement out of three and a correlation of −0.52 with the published clock. In the two common unflagged images the faint source's aperture flux rises from 118.8 to 165.7 while the bright source drops from 243.5 to 205.5. The sum changes little. Deblending may redistribute flux. Resolved time series with image-level checks are needed.

## 6791-42 remains unresolved

The median stamp position is 1.48″ from Gaia DR3 2051294629893394176. A 5.4″ Gaia query without a magnitude cut returns only this source. Pan-STARRS DR2 mean and stack queries also return only its neighbor at the published position. HSC returned no rows within 4.32″, which can reflect coverage. The nearest de Marchi position is over 42″ away. No specific replacement host follows from these results.

## Scope and reproduction

The [OpenAlex search log](prior.csv) records 15 queries to the works endpoint with `search` as shown and six results per page. Searches included all five KIC numbers, the candidate Gaia IDs, ground source names and the cluster. The results recovered the earlier papers without locating a later explicit reassignment. Unindexed catalogues, missing full text and alternate spellings limit this check. The search cannot establish priority. ZTF light-curve requests timed out.

The [38 response records](sources.csv) preserve exact public URLs and byte digests for the numerical audit, including empty responses. VizieR headers include request dates. A digest change warrants checking the data rows. Starting from the parent stamp analysis with its `6791gaia` file, [positions](../positions.csv) and [literature comparison](../literature6791.csv), run from the repository root. Set the cache path to a subdirectory of the stamp cache.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=research/stamps/priority
c=.cache/stamps/priority
python "$p/audit.py" "$c" --fetch
python "$p/hst.py" "$c"
```

Omit `--fetch` after filling the cache. There are no new Kepler pixel or IRIS products here. The Gaia G epoch series and the Hubble catalogue measurements are independent data.
