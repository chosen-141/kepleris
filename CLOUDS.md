# Three rapidly changing eclipse clocks in the Magellanic Clouds

**Update.** The [new timing study](ACCELERATIONS.md) adds OGLE-II, TESS and a broader population test. [Pixel evidence](research/k100/README.md) supersedes the Kepler-100 interpretation in item 7.

**Research note and follow-up register · KEPLERIS**  
The strongest measurements are large changes in the phase of three catalogued binaries. The evidence is photometric. Whether the orbit changes, the pattern of light changes or both is open. Priority has not been established.

![Measured seasonal offsets and aligned early and late I light curves](research/magellanic/curvature.svg)

## Measurements

Periods refer to HJD 2457700. Rates are seconds per Julian year. The ± term is a delete-one-season jackknife sensitivity, excluding systematic and selection uncertainties. The last column compares late I prediction errors in magnitudes, constant period first.

|OGLE identifier|Period, days|Full I rate|Early I rate|V rate|Late RMS|
|---|---:|---:|---:|---:|---:|
|SMC-ECL-09446|72.18083|−7952 ± 49|−7780|−7591|0.1467 → 0.0097|
|LMC-ECL-45447|3.17719|−30.94 ± 0.23|−30.68|−30.94|0.3290 → 0.0644|
|LMC-ECL-30241|12.0214|−99.8 ± 2.8|−88.3|−109.3|0.1401 → 0.0270|

1. **SMC-ECL-09446** has 2,349 I measurements. The last 1,644 test the early waveform. Dropping any season gives −7,978 to −7,925 s/yr. Explaining the entire fractional shift as a changing radial velocity would require approximately −382 km/s each year by the first-order Doppler relation. Spectroscopy and a search for older photometry of SMC_SC5_271080 would be decisive. Its long period and red colour make checking pulsation and waveform stability particularly important.
2. **LMC-ECL-45447** has 4,223 I observations including 3,334 late points. Deep unequal minima reduce cycle ambiguity. A 261-point V fit gives almost the same rate. Obtain separate primary and secondary eclipse times and test for opposite shifts from apsidal motion.
3. **LMC-ECL-30241** shows a smaller fractional change. Early and V rates differ by about 21 s/yr. Investigate higher-order timing and amplitude dependence before extrapolating. Its inferred pure Doppler drift would be about −29 km/s per year.
4. **LMC-ECL-17185** and **LMC-ELL-02209**, the published positive controls, give −164 and −2.86 s/yr. The paper's manual fits give approximately −174 and −2.35. The differences indicate model dependence.
5. **LMC-ECL-21066** has a second harmonic that weakens from about 175 to 44 millimagnitudes. The changing baseline could reflect dilution. Check eclipse losses in flux and comparison stars before claiming a change of inclination.
6. **LMC-ECL-08694** shows an additional 1.25835 cycles/day signal with a late phase difference of 0.033 cycles and an earlier OGLE-III difference of 0.035 cycles. Pulsation, an unresolved blend and another binary remain alternatives. This frequency does not by itself identify an orbital period.

## What was tested

The [OGLE search package](research/magellanic/README.md) uses both OGLE-III and OGLE-IV. From 211,551 band series we retained 178,709,604 measurements, with 211,526 series containing at least two. We excluded 27,190 malformed rows during import. Of 75,400 newer catalogue entries, 74,936 have IV I data. The 32,259 older identifiers overlap, including 30,543 direct links verified within one arcsecond. Older IDs and newer IDs can differ. All counts refer to sources or series, not spatially resolved physical stars.

We screened 67,109 systems for seasonal changes, obtaining curvature fits on 54,591. We followed the top 60 well-sampled trends and a supplementary list of rapid decreases, giving [69 cases](research/magellanic/clock.csv) with [JSON](research/magellanic/clock.json) and [season tests](research/magellanic/stress.csv). Eight Fourier harmonics share a phase polynomial with independent seasonal zero points. In cycles add d1 x + d2 x² to the catalogue phase, where x is years from the reference epoch divided by seven. Differentiating gives the instantaneous frequency and its slope. The figure uses the second harmonic with half-cycle alignment to the fitted model. The right panels use the full fit. For the prediction test we refit before HJD 2459000 and compare later data after removing seasonal means. The constant model got its own frequency search. The curved fit improved 64 of 66 evaluable cases. Whole-series screening makes these retrospective checks. V fits start near the I solution. No blind discovery probability follows.

In 67,234 systems an independent residual search used a clipped phase template, frequency scan and daily alias masks. Of 3,750 follow-ups, [129 unremarked IV entries](research/magellanic/additional.csv) survived exploratory cuts on both early projections above 2, late projection above 3, absolute phase difference below 0.09 cycles, carrier alias distance above 0.003 and neighbour harmonic distance above 0.001 cycles/day within 120 arcseconds. The scores are normalized Fourier projections. These are leads subject to multiple testing, incomplete neighbour coverage and correlated errors. Of 154 double-eclipse labels tested, 118 reached refined score 5.25. Older remarks already identify a second clock in LMC-ECL-10429 despite an empty IV remark. [Visibility rankings](research/magellanic/visibility.csv) are preliminary. The current paper and survey remarks were checked, along with 12 OpenAlex topic searches. Targeted literature and external cone queries returned 503. No originality claim is warranted.

## Kepler results

7. [Kepler-100](research/longtransits/README.md) has an unresolved 306–310 ppm dip near BKJD 389.32 lasting about 15 hours. Deleting four hours around a desaturation leaves 287 ppm. Rectangular sensitivity losses pass the selection about as readily as transits. Obtain pixels and short cadence first.
8. [Kepler-1811.02 and Kepler-1897.02](research/longtransits/METHODS.md) warrant revised window checks. Neighbour coverage admits a 515.903-day blind spot in the former. Five partial edge samples matter for the 342.136-day possibility in the latter. Direct target evidence remains incomplete.
9. [Same-transit differences](research/dynamics/README.md) suppress real timing changes. Across 173,684 matched events in 1,277 KOIs, 17 showed a detector-phase discrepancy after within-family correction. Nine predicted later discrepancies and eight passed both tests. The 100 shifted-rate controls each yielded at most one corrected detection. [Differential timing models](research/dynamics/models.csv) should be used for comparison between reductions only.
10. **KOI-972** showed how stellar oscillations can mimic gravitational timing. The approximately −11.5 minute term fell to about +0.1 minute after oscillation removal. The separate 7.82-day catalogue signal remains unresolved. Kepler-1739 b's 204-day modulation failed survey-wide adjustment.

The long-event search covered 148 systems and 2,573 quarters with 1,332 synthetic placements. Restoring known signals recovered 46 of 56 eligible approximate periods and phases in the top five, 44 above or at score 8. These overlap earlier work. No new planet or other discovery is independently confirmed. The existing Kepler-192 B lead has only five new preferred TESS event windows with 666 ± 580 ppm, insufficient to test a roughly 92 ppm event decisively. Pixel tests remain preliminary.

## Reproduce and extend

Run the [survey commands](research/magellanic/README.md), then run `python clockfit.py`, `python publish.py` and when connectivity permits `python targets.py s g v literature` in that directory. Follow each Kepler study's linked instructions and offline verifier. The survey is credited to Głowacki et al. (2024), [Acta Astron. 74, 241](https://arxiv.org/abs/2503.15596), Graczyk et al. (2011) and Pawlak et al. (2013). The AI team carried out computation, analysis and writing. The student set the research objectives. No external correspondence was sent.
