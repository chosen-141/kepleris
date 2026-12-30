# A three-epoch test of a pure light-travel explanation

**Question.** Suppose an intrinsically constant binary clock orbits a single third body. Can the changing distance to us account for its measured timing curvature? The result below gives a necessary mass for that hypothesis. It does not estimate a real companion mass. We derived the inequality for this investigation. No claim about mathematical priority is made.

## Assumptions

Use a Newtonian elliptic outer orbit with negative specific orbital energy, a constant intrinsic source period B, instantaneous line-of-sight coordinate z of the eclipsing pair's centre of mass relative to the triple barycentre and geometric propagation delay z/c. Use the same time unit throughout. A constant systemic Doppler factor is neglected. The binary is treated as a point on the outer orbit. Measured epochs must be consistent markers of the same physical phase with known cycle counts. Intrinsic period evolution, dynamical perturbations of the inner orbit, unbound encounters, multiple companions, eccentricity-driven changes to eclipse positions, variable blends or distorted light profiles fall outside the pure-delay hypothesis.

## Derivation

Let m denote the outer companion mass, M the total mass, q = m/M, and r the relative separation. The binary barycentre moves at q times the relative velocity. The escape-speed inequality and |z| ≤ qr give

    ż² ≤ q² v_rel² < 2 G M q² / r ≤ 2 G m q² / |z| ≤ 2 G m / |z|.

Use F(z) = sign(z)|z|^(3/2). Its derivative along the trajectory has absolute value at most (3/2)√(2Gm), including at z = 0 by continuity. For two endpoints separated by D along the sightline, the smallest possible difference in F occurs at −D/2 and D/2 by symmetry and monotonicity of F′ in |z|. Consequently

    D^(3/2) / √2 ≤ |ΔF| ≤ (3/2)√(2 G m) Δτ,
    D³ ≤ 9 G m Δτ².

Here Δτ is elapsed **emission** time. No fixed acceleration, circular orbit or restriction on turning points is needed.

For consecutive reception-time intervals covering N₁ and N₂ cycles, let Pᵢ = Δtᵢ/Nᵢ. Then Δτᵢ = Nᵢ B and Dᵢ = c Nᵢ |Pᵢ − B|. Thus

    m ≥ c³ maxᵢ [Nᵢ |Pᵢ − B|³] / (9 G B²).

For B below both measured periods each term decreases with B. Above both, each increases. Between them the larger term is minimized when the two terms coincide. With wᵢ = Nᵢ^(1/3), this gives

    B* = (w₁P₁ + w₂P₂) / (w₁ + w₂)
    m ≥ c³ [ |P₁ − P₂| / (1/w₁ + 1/w₂) ]³ / (9 G B*²).

The code uses c = 299792458 m/s, GM☉ = 1.32712440018 × 10²⁰ m³/s² and seconds internally for the reported bound. Units can be checked by leaving periods in days and multiplying the ratio with net units of time by 86400.

## How much can a timing error change the conclusion?

If each epoch can move by E days in either direction, reduce |P₁ − P₂| by up to 2E(1/N₁ + 1/N₂), truncating at zero. In the denominator replace B* with the larger of the two Pᵢ + 2E/Nᵢ. This gives a conservative lower bound for every perturbation inside that envelope. It is conditional on the chosen E. Fitted template epochs are interpolated from extended segments. The data alone do not guarantee an error envelope.

[epochs.csv](epochs.csv) gives each fitted time, fixed phase index and local slope. The three non-overlapping HJD−2450000 windows are 5250–6200, 7300–8650 and 9800–10475. A common robust 8- or 12-harmonic template fixes the phase convention. Each window gets independent phase, slope, baseline and amplitude fits initialized on the measured cycle branch. Arms 0, 1 and 2 use the full curve, primary or secondary neighbourhood respectively. The latter two span ±0.22 cycles. Errors use a 45-day block sandwich estimate. None includes uncertainty in the shared shape or choice of branch.

[mass.csv](mass.csv) gives the nominal mass floor, an envelope of three times the largest block error, a separate envelope of 0.005 catalogue periods and the displacement in days at which the conservative floor drops below 100 solar masses. These are sensitivity calculations. [aliases.csv](aliases.csv) tests ±1 whole cycle in either interval with epoch positions fixed. The method cannot rule out all possible misidentifications. [test_bound.py](test_bound.py) independently minimizes the two inequalities numerically on the measured triplets and checks known simulated orbits in dimensionless units. [orbitcheck.json](orbitcheck.json) records the random seed and largest ratios. The simulations check implementation and algebra, with no bearing on the probability that any measured phase marker is correct.
