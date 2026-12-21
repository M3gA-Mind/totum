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


def _a_crossing_on_the_side_of_the_width(crossing, centre, width):
    """The fields are above zero, the width is not zero, and the crossing lies on the side of
    the centre that the width points to."""
    zero = 0 * centre
    return (
        crossing > zero
        and centre > zero
        and width != zero
        and (crossing - centre > zero) == (width > zero)
    )


@law(
    when=_a_crossing_on_the_side_of_the_width,
    source=(
        "Chin, Grimm, Julienne and Tiesinga, Feshbach resonances in ultracold gases, Rev. Mod. "
        "Phys. 82, 1225 (2010), eq. 1, doi:10.1103/RevModPhys.82.1225"
    ),
)
def the_length_vanishes_a_width_from_the_resonance(crossing, centre, width):
    """The measured field where the scattering length vanishes lies within 4% of the width from
    `zero_crossing`, the centre shifted by the width.

    Approximate: the formula leaves out how the background length and the width themselves
    change with the field, which matters most for a broad resonance, whose crossing lies far
    from its centre. For lithium-6 the crossing that Du et al. measured lies 2.2% of the width
    from the one the resonance's parameters give, and for lithium-7 0.5%. It holds for a
    resonance with no way for the two atoms to leave as other atoms, as both of these have.
    """
    return abs(crossing - zero_crossing(centre, width)) < abs(width) * exact("0.04")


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


@theorem
def lithium_6_and_lithium_7_cross_zero_where_their_resonances_say():
    """Lithium-6 crosses at 527.5 G, where its resonance gives 534.1 G, and lithium-7 at
    543.6 G, where its resonance gives 544.5 G."""
    six = (_lithium_6_crossing, _lithium_6_centre, _lithium_6_width)
    seven = (_lithium_7_crossing, _lithium_7_centre, _lithium_7_width)
    return the_length_vanishes_a_width_from_the_resonance(
        *six
    ) and the_length_vanishes_a_width_from_the_resonance(*seven)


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


@theorem
def a_crossing_on_the_wrong_side_is_refused():
    """A crossing above lithium-6's centre is outside the range, as its width points down; one
    at 527.5 G is inside. A crossing 50 G from the shifted centre would break the law."""
    centre, width = _lithium_6_centre, _lithium_6_width
    law = the_length_vanishes_a_width_from_the_resonance
    wrong = law.applies(centre + 100 * _gauss, centre, width)
    inside = law.applies(_lithium_6_crossing, centre, width)
    off = zero_crossing(centre, width) - 50 * _gauss
    return inside and not wrong and law.applies(off, centre, width) and not law(off, centre, width)
