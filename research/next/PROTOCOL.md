# Testing OGLE outside its survey

This log precedes inspection of the new TESS fluxes. It is a retrospective choice of systems previously selected using OGLE. We have seen sector metadata. The key new test is an instrument independent of the timing fits.

- Use 9 × 9 TESSCut sectors centred by WCS. Use the existing OGLE comparison pipeline quality and sky filtering. Fit five outer-pixel components and remove slow trends, treating individual sectors separately. Compare with a small aperture and fewer or more components.
- At 14013 compare the fixed OGLE predictions (I before HJD 2459000 and all I) with the two-linear and cubic alternatives. Start with a signed, weighted template projection at the expected phase. Also test the two minima separately. Compare phases fitted from TESS and check spatial localization. Evaluate sectors after the OGLE measurements separately. Do not assign source identity on unresolved fields.
- At 07352 test the fixed gap evolution inferred from OGLE and compare with fixed spacing. At 06746 test the two clocks together, and check the appearance of the second pair over time. Do not count these as unselected discoveries. Report ambiguous, negative and low-power outcomes.
