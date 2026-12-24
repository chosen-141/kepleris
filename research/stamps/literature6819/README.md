# Prior variability in the NGC 6819 field

**All 30 frozen Q1 directions have published counterparts within 3.45 arcseconds.** Their signals are consistent with reported frequencies or harmonics at the approximate resolution of Q1. This argues against claiming any of them as a newly discovered variable. The required positional and frequency tolerances matter. With both a 3 arcsecond radius and a 0.01 cycle/day limit, 28 remain.

[Summary by direction](summary.csv) gives one representative comparison per direction. [All comparisons](matches.csv) retains the nearest entry in each publication and every additional entry within 8 arcseconds. Counts below are directions within 4 arcseconds. The same star can occur in several papers, which largely analyse the same Kepler photons.

| Source and table | Coverage checked | Position | Position and frequency |
|---|---|---:|---:|
| S24 · [Sanjayan et al., tables 1–10](https://arxiv.org/html/2405.03887v1) | 385 rows, including 24 sky positions in table 10 | 30 | 28 |
| G23 · [Guzik et al., table 5](https://doi.org/10.3847/1538-3881/acc0f0) | [512 frequencies for five stars](https://content.cld.iop.org/journals/1538-3881/165/5/188/revision3/ajacc0f0t5_mrt.txt) | 2 | 2 |
| SF26 · [Soares-Furtado et al., table 1](https://doi.org/10.3847/1538-3881/ae877e) | [87 entries](https://content.cld.iop.org/journals/1538-3881/172/3/137/revision1/ajae877et1_mrt.txt) | 9 | 5 |
| SG · [Sagynbayeva et al.](https://doi.org/10.3847/1538-4357/aec1df) | [152 catalogued rotation periods](https://doi.org/10.5281/zenodo.23431597) | 1 | 0 |

## What the matches establish

- **6819-02 and 6819-06** are δ Scuti entries in S24 table 2, which gives magnitudes in column 3. G23 resolves both frequencies. KIC 5024468 mode f2 has 11.37962770 cycles/day against Q1's 11.37906845. KIC 5024084 mode f1 has 0.4905974 against 0.4911426.
- **6819-23** is 3.448 arcseconds from the S24 contact binary KIC 5023779. Q1 gives 10.18738 cycles/day, close to twice the orbital frequency for 0.1963 day. **6819-24** is 0.210 arcsecond from KIC 5024318. Its 0.50310 cycles/day is 0.02419 below the second harmonic of S24's 3.793-day rotation. SG reports 13.288 days there. This association is the least secure in frequency.
- **6819-04, 6819-15 and 6819-20** have nearer Gaia neighbours than the S24 counterpart. For 6819-15, SF26 lists nearby eclipsing sources with comparable periods. **6819-19** matches an S24 table 10 position with a 0.2734-day contact signal. Sky proximity alone cannot assign the signal to an individual component or establish cluster membership.

## Method and repeatability

The [script](crossmatch.py) compares angular distances on the sphere at catalogue coordinates, without epoch correction. It uses the existing Gaia DR3 field with G < 21 plus four explicit IDs outside that cut for the S24 positions. The nearest Gaia column always uses the original cut. S24 repeated Gaia IDs remain separate rows. G23 and SG use [KIC coordinates](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=V/133/kic), avoiding SG's floating-point Gaia IDs.

For reported periods we check whether the Q1 frequency differs from 0.5, 1, 2, 3 or 4 times the published frequency by at most 1/33.5 cycle/day. For G23 we compare the closest listed frequency directly. The representative order is S24, G23, SF26, SG, then nearest position. This gives 13 direct, 15 second-harmonic and two fourth-harmonic matches. These screening conventions provide neither formal errors nor independent confirmation. SF26 periods are coarsely rounded. The frequency flag uses central values, ignoring period errors. The SG error column takes the larger tabulated interval.

From `research/stamps`, after the field and freeze steps have produced `cache/6819gaia` and `cache/6819freeze.csv`, run `python literature6819/crossmatch.py`. The script fetches missing tables into `cache/literature6819`, checks input counts and verifies the representative totals. Coordinates are in degrees, separations in arcseconds and periods in days. Keep Gaia identifiers as strings when reading either CSV.
