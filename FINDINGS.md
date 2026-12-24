# KEPLERIS | What survived the search?

**First-release archive.** Read the [follow-up report](FOLLOWUP.md) first. Two TIC 271891181 flares have published matches. The signal called Kepler-1517 b is physically disputed. We retain the initial searches and their accounting below.

## First-release measurements

No independently established new phenomenon or planet emerged from this initial sample.

## The sample

| Unit | Count | Scope |
|---|---:|---|
| Distinct DR25 Kepler IDs screened | 200,038 | Catalogue, with 168,251 eligible for scoring |
| Automated anomaly queue | 500 | Matched against 48 peers per star |
| Kepler quarter products | 910 retrieved, 907 usable | 462 stars, 445 with two quarters |
| TESS Sector 1 field sample | 40 retrieved and used | Separate random sample |
| TESS focus and comparisons | 47 retrieved and used | 35 target-sector curves for 3 stars and 12 comparisons |
| Total distinct light-curve files | **997 retrieved, 994 analysed** | **517 target IDs** across 462 KIC and 55 TIC labels |
| Other observational products | 5 pixel files and 4 validation products | Excluded from light-curve totals |
| Period-search outputs | 2,726 | Multiple fits per curve, 2,537 flagged by initial diagnostics |
| Repeating Kepler signals passing initial gates | 38 stage-specific pairs | 32 distinct stars, all withheld as new planets |
| Transit injections | 1,024 | Same trials used for three methods |
| New discoveries, validated new candidates, credible novelty claims | **0, 0, 0** | No independent discovery validation |

The 462 Kepler stars are already in the screened catalogue. The 55 TESS targets are in a separate southern field. We report the two populations separately. The 102-target roster was unavailable and the owner approved using online data. This is a fresh study with targeted checks on all three specified stars. No attempt was made to inflate the field sample to 102.

## Ten findings worth inspecting

1. **TIC 231090784, Sector 1.** The clean PDCSAP peak at BTJD 1341.899241 was 10.32% above a local baseline. Günther et al. resolved two components. Pietras et al. also recorded it. The target lies 0.053 pixel from the difference centroid, closer than the tested neighbour at 0.390 pixel. The emitting component is unresolved. [Evidence and original references](research/focus/README.md)
2. **TIC 231090784, Sector 97.** Three flare-like peaks are almost equally spaced. A conditional random-time experiment found such close alignment in 122 of 100,000 trials after searching all triples within each eligible sector. Four subsequent predicted windows lacked comparable peaks. The timing pattern is interesting, but evidence for periodicity is inadequate. [Timing dossier](candidates/TIC231090784.md)
3. **TIC 271891181.** An isolated, approximately 1.9% brightening appears in both flux reductions. Five same-detector targets show much smaller simultaneous changes. The aperture could contain a flaring neighbour. No claim of novelty, intrinsic energy or host identity. [Dossier](candidates/TIC271891181.md)
4. **Kepler-1517 b.** A conventional search on the median-filtered series favoured 1.31 d. Removing oscillations revealed the catalogued 5.546 d signal in both Q2 and Q11, with BLS and TLS agreement. The same KIC has a different period in the binary catalogue. [Control and timing results](candidates/KIC7515679.md)
5. **KIC 8916492.** Q2 and Q11 yielded 36 and 23 ppm dips at approximately 4.024 d. This exceptionally shallow repeat is an existing false positive. Even agreement between quarters, aperture flux and a transit filter is insufficient. [Dossier](candidates/KIC8916492.md)
6. **Three likely blends.** KIC 7879404, 7432476 and 8906045 align in frequency and phase with different known eclipsing binaries about four arcseconds away. Centroid variations support contamination. [Folded evidence](research/catalog.md)
7. **KIC 5395645.** Three frequencies predicted held-back flux better than a three-harmonic model in both quarters. Combination-frequency structure deserves a longer time series. It is not evidence of a new source. [Four-star comparison](research/bright.md)
8. **TIC 144048277.** The M giant HD 212870 is an existing variable. Corrected sector peaks over eight sectors range from about 5.55 to 12.63 d. Windowing and detrending can explain part of the disagreement with the VSX period. [Sector measurements](research/focus/sectors.csv)
9. **TIC 369715879.** A hot subdwarf with an existing variable classification has a stacked maximum at 57.668 cycles/day. In 936 of 999 shifted-spectrum controls an equal or stronger maximum appeared. No additional stable mode is established. [Null experiment](research/focus/summary.json)
10. **TIC 31870361 and KIC 6762992.** The former passed initial gates at 1.195753 d, almost thirteen times a 0.092025 d oscillation. In the latter, the residual 0.714 d fit recurred in two quarters but matched nine times a separate 0.07933 d mode. Checking only the dominant oscillation would miss this alias. [Additional spectral peaks](results/harmonics.csv)

## What was rejected?

- Of 947 first-pass scans, 87 passed the numerical gates. Of 872 masked scans, 47 passed. Of 907 longer-period, oscillation-subtracted scans, 55 passed. The remaining 75 possible masked runs retained less than half the data and were skipped. [All 2,726 peak fits, including rejected ones](results/searches.csv)
- The three searches produced respectively 21, 9 and 8 passing Kepler pairs at relative period agreement better than 0.2%. For the first group, 17 pairs coincide with dominant variability or its integer multiples, one has degenerate scatter, two match known KOI false positives and one has a binary host. For the masked group, seven match dominant variability or harmonics, one matches a secondary oscillation and one has a binary host. For the last group, six match KOI false positives, one is the known control and one is on a known binary host. Catalogue periods within 1% are review flags. Target membership alone cannot identify the origin of an individual dip.
- One of 40 field TESS targets passed the initial transit gates, TIC 31870361. No second sector was available for this subsample. TIC 89004350 illustrates an instrumental or reduction concern. Its largest corrected brightening is absent with the same sign in SAP, and the strongest apparent dip is near an edge. Its extreme score cannot substantiate an astrophysical event.
- The [six SPOC threshold crossings](research/focus/tce.csv) of TIC 231090784 showed overlap with flares or inconsistent later depths. After flare masking, 19 windows met coverage criteria. None retained half its reported depth under all four [baseline and reduction comparisons](results/revisit.csv). They remain unpromoted. No confirmed instrumental cause is asserted.
- The [review catalogue](candidates/catalogue.csv) records the two quarters for every passing pair plus all 40 TESS first-pass results. There are 116 records. The [500-object review queue](research/catalog_rank.csv) and [focus study](research/focus/README.md) are separate.

## Method comparison

Each depth has 256 injected trials on measured TESS backgrounds. Success means the top peak was within 1% of the injected period. Matching a harmonic did not count.

| Dimming (ppm) | Global median | 0.6 d median | Two windows |
|---:|---:|---:|---:|
| 250 | 68 | 81 | 86 |
| 500 | 127 | 160 | 157 |
| 1,000 | 178 | 215 | 209 |
| 2,000 | 211 | 233 | 231 |
| **Total** | **584** | **689** | **683** |

The short median improved recovery by 10.25 percentage points over global normalization. Resampling the 32 stars as clusters gives a central 95% interval of +5.37 to +15.72 points. Against the two-window mean, the interval runs from −0.98 to +2.15 points. There is no clear average advantage for the extra window in this sample. [Per-trial data](results/injections.csv)

In a separate retrospective benchmark, sorting by 6-hour CDPP found 124 known eclipsing binaries among 500, versus 53 for the ensemble. Plain scatter is effective for that specific task. The peer ensemble also identifies unusual duration dependence and quiet stars. Neither benchmark measures novelty.

## Next observations

The first release recommended the following checks, now [partly completed](FOLLOWUP.md). Prioritize difference imaging for TIC 271891181 and the Sector 97 triplet, then untouched Kepler quarters for KIC 5395645 and the three suspected blends. Freeze a pulse timing statistic and selection rule before adding sectors. Repeat the planetary search on quieter dwarfs and known multiplanet systems once archive access resumes. Obtain independent analyst review and a documented literature and citizen-science search before proposing novelty.

[Methods](METHODOLOGY.md) · [Unresolved work](LIMITATIONS.md) · [Reproduction](REPRODUCIBILITY.md) · [Unsent drafts](research/drafts.md)
