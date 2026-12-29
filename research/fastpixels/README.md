# How a fixed rotation period can produce apparently delayed flare peaks

**TIC 206556679, TESS sectors 104 and 105.** We can reproduce the apparent delays in this [three-crest event](../qpp/README.md) without moving the emitting region in longitude. In a model with two fading components, the fast component pulls the first crest toward earlier times. As the slow component comes to dominate, the maximum returns toward the time of best visibility.

A spatial check supports the identification. Both detector columns in the sector 104 aperture carry the sequence. A one-pixel brightening fails a conditional spatial test. Direct images of this target are still needed, and a sequence of smooth, distinct brightenings also fits well.

![Recovering the same crests from separate detector columns and comparing one and two decay fits](detector.svg)

Top panels show ten-minute medians from the two detector columns relative to their own pre-event levels. Lower panels show five-minute medians of corrected light with one fading component on a small rotating patch and two on a finite circular cap. Vertical scales vary by panel. The shared phase reference is 148 minutes after the flash plus multiples of 373.387 minutes.

## What the data can resolve spatially

The flash in sector 104 occurred at BTJD 4183.990554. We call the following three broad crests A, B and C. A separate brief burst in sector 105 peaked at BTJD 4222.441115 in the 20-second series. BTJD means barycentric Julian date in TDB minus 2,457,000. We use SPOC aperture light (SAP) and corrected light (PDC) with quality zero. The 20 and 120 s products share exposures.

### Inverting the first moment

SPOC provides total aperture flux $F$ and flux-weighted column $x$. The photometry and moment masks in this sector 104 aperture coincide and cover only detector columns 853 and 854. With two unknown column totals the solution is exact up to measurement and storage precision,

$$
F_{854} = (x-853) F, \qquad F_{853} = F - F_{854}.
$$

We checked this premise against 13 [existing two-minute pixel and light curve pairs](calibration.csv) from other objects. Over 201,067 clean cadences, summing the pipeline pixel fluxes within the aperture gives first moments agreeing with the reported coordinates to within $4.1\times 10^{-8}$ pixel. We count each cadence once, although the file also includes alternate mask tests. The validation covers other two-minute images. Application to 20 s uses the corresponding reported masks and products. We recover column totals only. Individual row fluxes remain ambiguous.

Each column was divided by its own median over −120 to −15 minutes. We measured the complex first Fourier harmonic of 24 phase-bin medians per rotation, requiring at least 25 fast or four slow samples in every bin. The mean harmonic of the 80 other complete cycles was subtracted. Here $A,B,C$ denote harmonic magnitudes. If the same template simply faded by a fixed factor per rotation, $AC/B^2=1$.

| Cadence | Column | B/A | C/A | AC/B² |
|---|---:|---:|---:|---:|
| 20 s | 853 | 0.0980 | 0.0342 | 3.56 |
| 20 s | 854 | 0.0996 | 0.0328 | 3.31 |
| 120 s | 853 | 0.1016 | 0.0343 | 3.33 |
| 120 s | 854 | 0.1021 | 0.0323 | 3.10 |

In both columns and both cadences the projection of C on the phase of A exceeds every control. The columns have distinct pixels but share pointing, extraction and background systematics. These rankings are descriptive. [Harmonic results](columns.csv) · [Column profiles in electrons per second](profile.csv) · [Code](columns.py)

### How much light must be outside a single pixel?

For each window we estimate excess flux and first moments by subtracting either a constant or a linear fit to the two pointing corrections from pre-event data. The reference lengths start 120, 240 or 360 minutes before the flash and end at −12 min. For sector 105 they start 20, 40 or 60 minutes before the peak and end at −4 min. We then maximize the possible fraction of the excess at each individual pixel with a linear program over all nonnegative pixel fractions reproducing the two excess coordinates and unit sum.

Across all six background choices and both cadences, **at least 42.8%** of the inferred excess must be outside any one pixel for the sector 104 flash and broad-crest windows. The corresponding bound for the sector 105 peak is **28.7%**. These bounds assume the reported differences arise from additive nonnegative pixel flux and use the measured moments as exact. Signed residuals from image motion or background errors can violate this assumption. [All solutions](constraints.csv)

### Which star is favored?

The [Gaia DR3 query](../qpp/context_sources.csv) returned [five sources](../qpp/field.csv) within 53 arcsec of the target field center. We propagate each to the observing epoch, map to detector coordinates and integrate circular Gaussian images with widths 0.50, 0.65, 0.80, 0.95 and 1.10 pixels over the actual aperture. The test compares the **farthest** predicted target centroid to the **nearest** prediction for each other star. All four events favor Gaia DR3 4910314961376339584 across the grid.

For A, B and C we compare the central ±60 min with the trailing +155 to +185 min of the same cycle. For the separate sector 105 peak we compare the nearest sample to −40 through −4 min. We repeat those flux and moment differences at matched phase in other cycles. Subtracting each control vector in turn preserves covariance between flux and moments. For sector 104 we exclude cycles 0–7 from the controls. For sector 105 we exclude only the burst cycle.

- At 20 s the target remains closer than every other modeled source for all 78 control subtractions for each of A, B and C and all 77 for the sector 105 peak.
- At 120 s one of 79 controls spoils the separation for B and one for C. All 79 for A and 73 for the second-sector peak preserve it.

These comparisons cannot exclude an unresolved companion, a missing source, an inaccurate point-response model or instrumental changes during the event. The source test shares the moment data used above. In the table, the target row compares the target to itself. Use the four other rows per window to assess separation. [All margins in pixels](sources.csv) · [Spatial model](sources.py)

## Testing the physics of the delays

The period $P=373.38742$ min comes from [light outside the event](../qpp/rotation.csv). We fit [five-minute profiles](../qpp/profile.csv) from +15 to +1,080 min, leaving the sharp initial flash outside every fit. Times are in minutes. We divide the residuals in the three successive cycles by 2, 0.2 and 0.06 to give the weaker crests leverage. The loss is a descriptive scaled root mean square. The scales are approximate event sizes chosen after inspection. All models include a floating baseline and slope.

### Small patch and pulse models

A small patch has normalized projected visibility

$$
v=\max\{0,[b+\cos(2\pi(t-148-\delta)/P)]/(1+b)\},
\qquad b=\cot i\tan\lambda,
$$

with inclination $i$, latitude $\lambda$ and timing offset $\delta$. We allow a factor $1-u(1-v)$ for an effective limb law. The fading envelope is one exponential, two positive exponentials or a shifted power law. As alternatives we fit three pulses with common or independent widths, symmetric or asymmetric profiles, fixed or floating spacings. Constrained least squares provides local solutions. For the double exponential the allowed time constants are 20–250 and 250–3,000 min. A boundary solution signals weak identification. In particular, the full 20 s PDC fit with one exponential and a limb term reaches the upper bound of 1.6 for the geometry parameter b. Its error is specific to these constraints.

**Interpolation test.** We withhold 30, 60 or 90 minute blocks in six interleaved folds. Within each fold we initialize the fitted baseline from the training troughs alone. The table shows pooled scaled errors on held-out 20 s PDC points. These tests compare descriptions of a selected event. Blocks can still share correlated variations on longer scales.

| Model | Parameters | 30 min | 60 min | 90 min |
|---|---:|---:|---:|---:|
| One decay, limb law | 7 | 0.200 | 0.245 | 0.294 |
| Two decays, limb law | 9 | 0.106 | 0.123 | 0.127 |
| Two decays, limb law, free period | 10 | 0.107 | 0.126 | 0.130 |
| Power law, limb law | 8 | 0.110 | 0.129 | 0.163 |
| Three Gaussians, shared width, free centers | 9 | 0.108 | 0.122 | 0.126 |
| Three Gaussians, separate rise and fall widths | 14 | 0.102 | 0.107 | 0.136 |
| Three exponential rises and falls | 14 | 0.236 | 0.282 | 0.319 |

A two-component envelope gives a substantial gain over one exponential. Independent smooth brightenings are competitive. Across both products and cadences the two-component fixed-period limb model gives fitted e-folding times of **109–114 and 447–466 min**. With period free, fits land at 370.1–372.4 min. Common-width Gaussians with free common spacing land at 381.2–382.8 min. Inferred timing depends on the model. [All 14 families and four reductions](models.csv) · [Fitted values](fits.csv) · [Code](models.py)

**Whole-cycle test.** We fit A and B and then predict all of C. The range between the predicted 10th and 90th percentiles divided by the observed range is 0.26–0.29 for one exponential, 1.51–1.65 for two and 0.77–0.85 for the power law, across all products at fixed period with the limb term. The double exponential can run to the 3,000 min boundary without C. A range match alone also misses baseline and timing errors. Two-component interpolation therefore provides little security about extrapolation. [All omissions and three weighting choices](prediction.csv) · [Code](predict.py)

### A finite cap crossing the stellar limb

A point approximation can fail near the limb. We integrate the visible part of a circular cap on a sphere, using the actual ray cosine $\mu$ at each location. The projected signal is proportional to

$$
\frac{1}{\pi}\int_{\mathrm{cap},\mu>0}
\mu [1-u(1-\mu)]\,d\Omega.
$$

The azimuthal integral is analytic. Sixteen-point Gauss–Legendre quadrature in the cosine of angular distance from the cap center gives model fluxes within 0.0001 of a 64-point calculation in all fitted bins. The disk reference is a spatially uniform 2,884 K blackbody. At +148 minutes the cap has a chosen disk-center excess radiance relative to the photosphere from blackbody photon counts through the [TESS v2 response](../energy/calibrations.csv). The contrast evolves as the sum of two exponentials. This parametrization sets a brightness scale. It does not require temperatures to decay exponentially.

At a reference brightness temperature of 9,000 K and inclination of 45°, the fit to the 20 s PDC series yields a cap radius of 9.13°, latitude of 44.5°, limb coefficient 0.50 and e-folding times of 114 and 459 minutes. The slow component supplies 18.5% of the intrinsic excess at +148 minutes. For the brightness normalization we approximate the unperturbed disk flux by the sector median. The photospheric properties, inclination and flare spectrum are assumptions. The inferred cap geometry is highly degenerate.

We measure apparent delays using [the same template correlation](../qpp/morphology.csv) between the first and later crests. The template slides over ±50 minutes, comparing points within 125 minutes of each later reference center.

| Input | B delay | C delay |
|---|---:|---:|
| Observed 20 s PDC data | 15 min | 20 min |
| Best fit at 9,000 K and 45°, limb coefficient free | 15 min | 21 min |
| All 12 full-data cap fits | 14–15 min | 20–21 min |
| Eighteen block deletions (up to one hour each) at 9,000 K and 45° | 11–21 min | 20–27 min |

The grid uses 6,000, 9,000, 12,000 and 15,000 K at 45°, with 15° and 75° also at 9,000 K. The limb coefficient is fitted or set to zero. These are in-sample checks. **An apparent lag does not require a change of longitude, differential rotation or a new clock.**

**The flash tests the limits of this interpretation.** The smooth continuation back to time zero falls short by at least a factor of 3.37 across the full grid and by at least 1.76 in the 18 deletion tests. The 9,000 K, 45° example predicts 0.156 in sector-median units versus the measured 0.897 excess over the local level in those same units. The sharp flash needs additional time structure, perhaps a separate heating impulse. The `T_required` column is an illustrative passband brightness temperature for putting all the flash in the same cap at that instant. It diverges when the cap is hidden and is unreliable near the limb. We have no temperature measurement. [Cap fits](caps.csv) · [Integration and tests](cap.py)

## What might be hidden in the data gap?

The next expected center D is at +1,268 min, inside a gap. To constrain possible behavior without specifying spot shape we consider a conditional model. Suppose each component returns with identical geometry, fades exponentially and contributes a nonnegative central-minus-trough flux contrast. There may be arbitrarily many components with different fading times and spatial profiles. The background wave must be repeatable. Sampling and integration must cover equivalent phases. Actual cadences vary slightly, so these are approximate observational applications of exact model inequalities. Under these assumptions the sequence of contrasts divided by A consists of moments of $X=\exp(-P/\tau)$ on $[0,1]$, weighted by each component's contribution to A.

Here A, B and C are **linear flux contrasts**. Signed Fourier coefficients cannot be used in this argument. We average within ±60 minutes of the center and subtract the mean 155–185 min later. Each window needs 80% coverage. We subtract the median such difference in the controls before cycle 0 or from cycle 8 onward. In units of local pre-flash light the 20 s PDC contrasts are 1.92056, 0.20390 and 0.05171. The corresponding C is 2.39 times the single-component forecast. Across 24 choices of data and windows the factor spans 2.15–3.03. These windows change the statistic compared with the harmonic calculation.

Let $m=B/A$, $n=C/A$ and $d=(m-n)/(1-m)$. Then

$$
m=E[X],\quad n=E[X^2],\quad
\frac{n^2}{m} \le \frac{D}{A} \le n-\frac{(m-n)^2}{1-m}.
$$

The lower bound follows by Cauchy–Schwarz. The upper one follows by expanding $E[(1-X)(X-d)^2]\ge 0$. The support of the survival factors must reach down to at most $d$ and up to at least $n/m$, since these are weighted means using weights $1-X$ and $X$. For the default measurements this requires fading times reaching **154 minutes or shorter and 272 minutes or longer**. The resulting D contrast lies between **1.31% and 3.82% of pre-event light**, conditional on the model and measured inputs. These values describe a model bound on missing light. Measurement errors and model uncertainty can move the interval.

We can test an additional consequence after the gap. At E, one cycle beyond D, log-convexity gives $E_{\rm contrast}/A\ge n^3/m^2$. An upper bound is attained by masses on $d$ and 1 matching $m,n$, since the quadratic interpolating $x^4$ at $d$ with matching derivative and at 1 majorizes $x^4$ throughout the interval. The allowed E contrast is **0.33–3.70%**. We measure **0.95%**, with nine of 78 controls at least this large. The mean of E through G is also unexceptional in corrected light, with four of 70 consecutive control triplets matching or exceeding it. **There is no secure post-gap return.**

The [full table](bounds.csv) includes a what-if calculation taking E as exact. It imposes positivity of the quadratic moment matrix and the linear moment matrix weighted by $X(1-X)$, then constructs a two-component solution at the upper feasible D. In the actual data E is weak, so the resulting parameters are examples only. To examine sensitivity to structured baseline errors, the code subtracts each consecutive control triplet from A–C. The default 20 s PDC C factor ranges from 1.53 to 3.21. Some alternate windows admit one control reducing the factor below unity. Controls overlap and event selection was retrospective. [Individual contrasts](contrasts.csv) · [Moment and sensitivity calculations](mixture.py)

## Reproduction and archive status

Use the repository Python environment with NumPy, SciPy, Astropy, pandas, Matplotlib and requests. The script below uses existing summaries from [the event study](../qpp/) and verifies SHA-256 hashes against the previous data manifests. The complete rerun needs 30 public FITS files including 13 calibration pairs, plus the TESS response curve. It can reuse existing cache directories. No external calls are required for the model, prediction, figure and verification scripts when their CSV inputs are present.

```bash
cd research/fastpixels
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
C=../../.cache/coolstars
F=../../.cache/qpp
K=../../.cache/energy
python inputs.py "$C" "$F" "$K"
python calibrate.py "$C"
python columns.py "$C" "$F"
python mixture.py "$C" "$F"
python sources.py "$C" "$F"
python models.py
python predict.py
python cap.py "$K"
python figure.py
python verify.py
```

[Verification](verify.py) tests synthetic two-column recovery, analytical limiting projections of a cap, 500 random exponential mixtures and the numerical summaries. [Input hashes](inputs.py) reference [paired cohort files](../coolstars/receipts.csv), [extended files](../coolstars/extension/receipts.csv), [20 s files](../qpp/receipts.csv) and [response calibration](../energy/calibrations.csv). The analysis added no new raw telescope files.

Direct target files and full-frame cutouts returned upstream HTTP 503 responses at the time of this analysis. To retry the two SPOC cadences and TESSCut and build per-pixel difference tables from any recovered SPOC pairs, use the commands below. The [difference calculation](direct.py) has been exercised on an available sector 104 control. The TESSCut route saves cutouts for separate full-frame extraction. Confirming the source with the true instrument response and testing for uncatalogued companions remain open.

```bash
D=../../.cache/fastpixels
python retrieve.py "$D"
python retrieve.py "$D" --fast
python cutouts.py "$D"
python direct.py "$C" "$F" "$D"
```
