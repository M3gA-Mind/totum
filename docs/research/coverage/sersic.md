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

## Results

A positive residual means the model predicts a fainter surface brightness.
The signed residuals are rounded to 0.001 mag after classification.

### M 87

45 of 95 held-out rows met the limit.

| Radius (arcsec) | Model minus table (mag arcsec⁻²) |
| ---: | ---: |
| 0.017 | -6.238 |
| 0.044 | -5.347 |
| 0.088 | -4.741 |
| 0.176 | -4.023 |
| 0.220 | -3.816 |
| 0.264 | -3.651 |
| 0.308 | -3.510 |
| 0.352 | -3.388 |
| 0.396 | -3.292 |
| 0.440 | -3.211 |
| 0.484 | -3.130 |
| 0.548 | -2.998 |
| 0.604 | -2.887 |
| 0.660 | -2.803 |
| 0.727 | -2.714 |
| 0.795 | -2.628 |
| 0.867 | -2.544 |
| 0.950 | -2.446 |
| 1.038 | -2.349 |
| 1.147 | -2.247 |
| 1.254 | -2.157 |
| 1.365 | -2.058 |
| 1.515 | -1.947 |
| 1.669 | -1.844 |
| 1.825 | -1.741 |
| 1.998 | -1.643 |
| 2.196 | -1.539 |
| 2.419 | -1.429 |
| 2.640 | -1.333 |
| 2.835 | -1.251 |
| 3.218 | -1.122 |
| 3.823 | -0.941 |
| 4.546 | -0.762 |
| 5.413 | -0.606 |
| 6.092 | -0.504 |
| 7.118 | -0.392 |
| 7.780 | -0.335 |
| 8.610 | -0.275 |
| 9.441 | -0.230 |
| 10.304 | -0.188 |
| 11.552 | -0.141 |
| 12.322 | -0.120 |
| 61.094 | +0.101 |
| 67.531 | +0.117 |
| 72.277 | +0.117 |
| 77.179 | +0.120 |
| 84.918 | +0.124 |
| 93.972 | +0.113 |
| 1995.262 | +0.217 |
| 2443.700 | +0.384 |

### NGC 4478

33 of 72 held-out rows met the limit.

| Radius (arcsec) | Model minus table (mag arcsec⁻²) |
| ---: | ---: |
| 0.011 | +2.311 |
| 0.023 | +2.090 |
| 0.046 | +1.625 |
| 0.068 | +1.292 |
| 0.091 | +1.179 |
| 0.114 | +1.122 |
| 0.137 | +1.102 |
| 0.160 | +1.104 |
| 0.182 | +1.066 |
| 0.205 | +1.025 |
| 0.228 | +0.976 |
| 0.251 | +0.952 |
| 0.274 | +0.924 |
| 0.296 | +0.940 |
| 0.319 | +0.939 |
| 0.342 | +0.926 |
| 0.376 | +0.893 |
| 0.422 | +0.833 |
| 0.456 | +0.790 |
| 0.490 | +0.756 |
| 0.543 | +0.655 |
| 0.639 | +0.594 |
| 0.752 | +0.522 |
| 0.884 | +0.459 |
| 1.040 | +0.337 |
| 1.138 | +0.248 |
| 1.224 | +0.215 |
| 1.431 | +0.121 |
| 24.081 | -0.115 |
| 26.455 | -0.140 |
| 28.796 | -0.152 |
| 31.647 | -0.152 |
| 34.594 | -0.163 |
| 38.004 | -0.173 |
| 42.658 | -0.166 |
| 45.583 | -0.162 |
| 49.431 | -0.198 |
| 54.075 | -0.183 |
| 59.156 | -0.156 |

The inward extrapolation of M 87 is brighter than the observations. NGC 4478
shows the reverse: the observed center is brighter than the extrapolated envelope.
M 87 also misses at the outermost two radii, where interpretation depends on the
sky subtraction. The rows in each profile share calibration and sky systematics.
