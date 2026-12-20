"""Test the conclusion of Einstein and Rosen's 1936 draft with an exact plane wave.

The draft inferred that exact plane gravitational waves could not exist from a
singular form of the metric. The library pulls a Brinkmann wave back to Rosen
coordinates. The charts agree where sin(u) ≠ 0. The Rosen chart degenerates at
u = 0, but the Brinkmann metric stays regular there, with determinant -1 and
nonzero Riemann curvature in vacuum. The revised 1937 paper treated cylindrical
waves.

Eddington's coordinate waves are a separate test. A smooth coordinate shift
with phase t - k z gives a transported ripple with speed 1/k for k ≠ 0 and zero
first-order Riemann curvature for every k.
"""

_gravity = use("einstein_equations")
_linear = use("linear_gravity")

# Checks the pull-back, the overlap, and the exact vacuum wave through u = 0.
assert _gravity.rosens_plane_wave_singularity_is_only_in_the_coordinates()


def _claim_from_1936(curvature):
    """The draft's conclusion would exclude a regular nonflat plane wave in vacuum."""
    return not _gravity.empty_space(curvature) or _gravity.has_no_curvature(curvature)


@theorem
def the_rosen_caustic_does_not_rule_out_exact_plane_waves():
    """Refute the 1936 claim at u = t - z = 0 in the regular Brinkmann chart."""
    wave = _gravity.wave(lambda u: -1)
    at_caustic = _gravity.Curvature(wave, (0, 0, 0, 0))
    return not _claim_from_1936(at_caustic)


assert _linear.a_gauge_wave_of_any_slowness_is_transported_and_flat()


# Prints:
#
#     1936 claim refused: a regular vacuum plane wave has curvature at the Rosen caustic.
#     Eddington's coordinate waves carry zero first-order curvature.
@main
def test_whether_gravitational_waves_exist():
    """Report the exact counterexample and the curvature of coordinate waves."""
    print("1936 claim refused: a regular vacuum plane wave has curvature at the Rosen caustic.")
    print("Eddington's coordinate waves carry zero first-order curvature.")
