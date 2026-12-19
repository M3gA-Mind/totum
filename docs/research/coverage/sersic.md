# Sérsic profile holdout

Use the complete V-band major-axis composite profiles of M 87 (NGC 4486)
and NGC 4478 from Kormendy et al. (2009), ApJS 182, 216, Table 3.
[Paper](https://arxiv.org/abs/0810.1681) · [Electronic table](https://doi.org/10.26093/cds/vizier.21820216)

Use the archived draft's calibration windows, 19.971–1778.279 arcsec for
M 87 and 2.191–105.682 arcsec for NGC 4478. In each window sort by radius
and use only the first, upper middle and last row to determine the curve.
Compare every other row in Table 3, including rows outside the windows.
Keep the calibration magnitudes at their tabulated values, so this tests
the predictions of a fixed curve and does not propagate errors in the fit.

Use 0.1 mag arcsec⁻² as the absolute residual limit before doing the
comparison. This is the accuracy estimate for the outer profiles in
section 6, used here as a single test threshold at all radii. The paper
does not report individual errors. Report every miss and its direction.
