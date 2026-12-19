"""The bending energy of a closed membrane with the topology of a sphere."""

from fractions import Fraction as _Fraction


def _spherical_topology(energy_ratio, genus, smooth_closed_embedded):
    """The caller attests to a connected smooth closed embedded genus-zero surface in R³.
    The genus is the integer zero and the energy ratio is a nonnegative exact rational.
    """
    return (
        smooth_closed_embedded is True
        and type(genus) is int
        and genus == 0
        and type(energy_ratio) in (int, _Fraction)
        and energy_ratio >= 0
    )


@law(
    when=_spherical_topology,
    source="Marques and Neves, The Willmore Conjecture, §1",
)
def sphere_minimizes_bending(energy_ratio, genus, smooth_closed_embedded: bool):
    """The integral of H² over the surface is at least 4π, with equality only for round spheres.

    H is the average of the two principal curvatures. Supply the integral divided by 4π.
    Any positive area admits a round sphere with this energy, so the bound is sharp at fixed
    area. This is the mean-curvature term at zero spontaneous curvature and fixed positive
    bending rigidity. Other energy terms and constraints are outside the comparison.

    On a genus-zero surface, Gauss-Bonnet gives the integral of Gaussian curvature as 4π.
    The difference H² - K is the square of half the difference of the principal curvatures.
    The caller establishes the surface hypotheses and computes the integral independently.
    """
    return energy_ratio >= 1


@theorem
def round_membranes_of_two_sizes_attain_the_bending_bound():
    """For radius r, H² is 1/r² and area is 4πr². The factors of 4π cancel."""
    for radius in (1, 3):
        area_over_four_pi = radius**2
        mean_curvature = 1 / radius
        energy_ratio = area_over_four_pi * mean_curvature**2
        if not sphere_minimizes_bending(energy_ratio, 0, True):
            return False
    return True


@theorem
def a_torus_is_outside_the_same_topology_comparison():
    """The fixed-topology comparison to a sphere requires genus zero."""
    return not sphere_minimizes_bending.applies(2, 1, True)
