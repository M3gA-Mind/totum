"""Feshbach resonances: how a magnetic field tunes the scattering length of cold atoms.

Two cold atoms that collide can briefly stick as a molecule in another spin state. A magnetic field
shifts that molecule's energy, as its magnetic moment differs from the atoms'. Where its energy
crosses the atoms', the scattering length `a` runs off to plus and minus infinity, and a width
away it crosses zero (Moerdijk et al. 1995; Chin et al. 2010, eq. 1):

    a(B) = a_bg (1 - width / (B - centre))

The background length `a_bg` is the scattering length far from the resonance. The width and
`a_bg` can each be positive or negative.
"""

# Other programs of the library, which this one builds on.
_constants = use("constants")
_bohr = _constants.bohr_radius_codata

# Where the measured numbers below come from.
use("sources")


def scattering_length(field, centre, width, background):
    """The s-wave scattering length at `field`, near a resonance at `centre` of `width`."""
    if field == centre:
        raise ChemError(f"the scattering length is infinite at the centre {centre}")
    return background * (1 - width / (field - centre))


def zero_crossing(centre, width):
    """The field at which the scattering length vanishes: the centre shifted by the width."""
    return centre + width


def _off_the_centre(length, field, centre, width, background):
    """The fields are above zero, the field is not at the centre, and the width is not zero."""
    zero = 0 * centre
    return field > zero and centre > zero and field != centre and width != zero


@law(
    when=_off_the_centre,
    source=(
        "Chin, Grimm, Julienne and Tiesinga, Feshbach resonances in ultracold gases, Rev. Mod. "
        "Phys. 82, 1225 (2010), eq. 1, doi:10.1103/RevModPhys.82.1225"
    ),
)
def length_follows_the_resonance(length, field, centre, width, background):
    """The scattering length at a field agrees with a_bg (1 - width / (B - centre)),
    `scattering_length`: it vanishes at `zero_crossing`, the centre shifted by the width, and
    runs off to infinity at the centre.

    Approximate: the formula takes the background length and the width as fixed, and leaves out
    how they change with the field. That matters most for a broad resonance, whose crossing lies
    far from its centre, and is why a measured crossing can sit off the centre shifted by the
    width. It holds for a resonance with no way for the two atoms to leave as other atoms.
    """
    return agrees(length, scattering_length(field, centre, width, background))


# One gauss, the unit of magnetic field used in these papers.
_gauss = quantity("0.1 mT")

# Lithium-6 in its two lowest states: the broad resonance near 834 G, from Chin et al. 2010,
# Table IV, after Bartenstein et al. 2005, who found it from the binding energies of molecules.
# The table gives no uncertainty: one unit of the last digit.
_lithium_6_centre = measured("834.1(1)", "chin-2010") * _gauss
_lithium_6_width = measured("-300(1)", "chin-2010") * _gauss
_lithium_6_background = measured("-1405(1)", "chin-2010") * _bohr
# The crossing, measured from how fast the gas comes to equilibrium (Du et al. 2008, as quoted
# by Chin et al. 2010, §III.A.3).
_lithium_6_crossing = measured("527.5(2)", "chin-2010") * _gauss

# Lithium-7 in its lowest state, from the size of a condensate over seven decades of `a`
# (Pollack et al. 2009). They write a_bg (1 + width / (B - centre)), so their width of 192.3 G
# is -192.3 G here. The crossing is where the mean length was 0.01(2) Bohr radii.
_lithium_7_centre = measured("736.8(2)", "pollack-2009") * _gauss
_lithium_7_width = measured("-192.3(3)", "pollack-2009") * _gauss
_lithium_7_crossing = measured("543.6(1)", "pollack-2009") * _gauss


# The crossing of lithium-6 lies between 0.5% and 4% of the width from the formula's, outside the
# errors of the three numbers; that of lithium-7 agrees with it. These are reports of how far
# the measured crossings sit from the formula, not a law: no tolerance is claimed beyond them.


@theorem
def lithium_6_crosses_zero_a_little_before_its_resonance_says():
    """Lithium-6 crosses zero at 527.5 G, where its resonance's numbers give 534.1 G: the gap is
    between 0.5% and 4% of the width once the errors of all three are counted, so it is real. The
    numbers come from different experiments, and the formula leaves out how a_bg and the width
    change over the 300 G between the centre and the crossing."""
    gap = zero_crossing(_lithium_6_centre, _lithium_6_width) - _lithium_6_crossing
    share = gap / abs(_lithium_6_width)
    return exact("0.005") < share < exact("0.04")


@theorem
def lithium_7_crosses_zero_where_its_resonance_says():
    """Lithium-7 crosses zero at 543.6 G, and its resonance gives 544.5 G, which agree within
    their errors. Both come from one experiment's fit, so this is a check that the fit is
    consistent with its own crossing, not an independent test."""
    return agrees(_lithium_7_crossing, zero_crossing(_lithium_7_centre, _lithium_7_width))


@theorem
def the_formula_vanishes_a_width_from_the_centre():
    """With lithium-6's numbers taken as exact, the formula gives zero at 534.1 G and the
    background length 1000 widths away; the centre itself is outside the law."""
    centre, width, background = exact("834.1") * _gauss, exact(-300) * _gauss, exact(-1405) * _bohr
    law = length_follows_the_resonance
    crossing = zero_crossing(centre, width)
    far = centre + 1000 * abs(width)
    return (
        crossing == exact("534.1") * _gauss
        and law(0 * _bohr, crossing, centre, width, background)
        and law(background * exact("1.001"), far, centre, width, background)
        and not law(0 * _bohr, centre - 10 * _gauss, centre, width, background)
        and not law.applies(0 * _bohr, centre, centre, width, background)
        and not law.applies(0 * _bohr, crossing, centre, 0 * _gauss, background)
    )


@theorem
def the_length_changes_sign_across_the_centre_and_at_the_crossing():
    """For lithium-6, the length is large and positive just below the centre, large and negative
    just above it. Far above, it returns to the background."""
    params = (_lithium_6_centre, _lithium_6_width, _lithium_6_background)
    below = scattering_length(_lithium_6_centre - 10 * _gauss, *params)
    above = scattering_length(_lithium_6_centre + 10 * _gauss, *params)
    far = scattering_length(_lithium_6_centre + 30000 * _gauss, *params)
    return (
        below > 10000 * _bohr
        and above < -10000 * _bohr
        and abs(far - _lithium_6_background) < 20 * _bohr
    )
