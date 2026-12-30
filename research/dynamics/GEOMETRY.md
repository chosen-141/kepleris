# Predicting the sign of a timing error

This is a post-selection extension. I examined the 17 most significant quarter-level differences and compared the signs with the expected behavior of a symmetric shape mismatch at two edges. The signs broadly agreed, motivating this sensitivity test. I have not yet checked the relation on the other 1,260 KOIs. These objects are selected by failing the first screen and are not a blind validation sample.

If the two edges of a symmetric transit introduce comparable periodic timing errors as they move relative to the long-cadence grid, adding their first harmonics gives

    sin(2πφ − πW/Δ) + sin(2πφ + πW/Δ) = 2 sin(2πφ) cos(πW/Δ).

Here φ is the transit center's fractional cadence number, Δ the measured exposure spacing, and W the separation of the two stellar limb crossings by the planet center. Use the catalog approximation W = T14 sqrt[(1−b²)/((1+k)²−b²)] for impact parameter b < 1 and radius ratio k > 0. Predict that the Rowe-minus-Holczer sine coefficient is **positive for positive cosine factor**. Actual pipeline differences may involve limb darkening, discrete integration, geometry, masking, stellar variability and other terms. There is no assumption of constant amplitude.

Primary extension. In all paired KOIs outside the 17 and with available geometry, project a separate linear trend out of every quarter with four or more samples, fit the two common Fourier components, and scale the sine coefficient by the root sum of squared contributions of its quarters. Multiply by cos(πW/Δ), average over KOIs within each star and average over stars. Report the one-sided probability under whole-star sign reversals. Use the out-of-phase cosine coefficient as a control. Include the 17 cases separately. Further cuts, controls, model fitting and weight choices are descriptive.
