"""Earthquakes: how big one is, how much stress it drops, and what brings the next fault closer.

A fault slips by an average D over an area A of rock of rigidity mu. The product mu D A is the
seismic moment M0, in newton metres, and it is the size of the earthquake. The moment magnitude
is its logarithm, scaled to match the older magnitudes, so one unit of magnitude is 10^(3/2),
about 32 times the moment. A rupture that slips over a circle of radius R drops the stress across
it by (7/16) M0 / R^3. And the slip changes the stress on the faults around it: a change of shear
along the slip, and a loosening of the clamp across the fault, both bring a fault closer to
slipping.

The magnitude is a convention, here the standard of IASPEI. The rigidity cannot be measured from
the waves; it is assumed, and so is the shape of the rupture. The stress changes are those that
the slip leaves behind, in rock that answers elastically, with the friction of the receiving fault
given.
"""

_NMSOP = (
    "Bormann, Wendt and Di Giacomo, Seismic sources and source parameters, New Manual of"
    " Seismological Observatory Practice 2, chapter 3, GFZ Potsdam (2013),"
    " doi:10.2312/GFZ.NMSOP-2_CH3, eq. 3.1 and sections 3.1-3.2; Hanks and Kanamori,"
    " J. Geophys. Res. 84, 2348 (1979); Eshelby, Proc. R. Soc. A 241, 376 (1957)"
)
_COULOMB = (
    "Toda, Stein, Sevilgen and Lin, Coulomb 3.3 user guide, U.S. Geological Survey Open-File"
    " Report 2011-1060, section 7.1, eq. 7.1; King, Stein and Lin, Bull. Seismol. Soc. Am. 84,"
    " 935 (1994)"
)

_newton_metre, _metre, _pascal = quantity("1 N m"), quantity("1 m"), quantity("1 Pa")
# IASPEI's offset of the moment magnitude, for a moment in newton metres.
_OFFSET = exact("9.1")


def _need_above_zero(**values):
    """Refuse a value that is zero or less, and say which."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def seismic_moment(rigidity, slip, area):
    """M0 = mu D A: the rigidity of the rock times the mean slip times the area that slipped."""
    _need_above_zero(rigidity=rigidity, slip=slip, area=area)
    return rigidity * slip * area


def magnitude_of(moment):
    """Mw = (log10(M0 / 1 N m) - 9.1) / 1.5, the moment magnitude."""
    _need_above_zero(moment=moment)
    return (log(moment / _newton_metre) / log(10) - _OFFSET) / exact("3/2")


def moment_of(magnitude):
    """The moment of a moment magnitude: 10^(1.5 Mw + 9.1) N m."""
    return exp((exact("3/2") * magnitude + _OFFSET) * log(10)) * _newton_metre


def _a_moment(magnitude, moment):
    """The moment is above zero: something slipped."""
    return moment > 0 * _newton_metre


@law(when=_a_moment, source=_NMSOP)
def moment_magnitude(magnitude, moment):
    """An earthquake of seismic moment M0 has moment magnitude Mw = (log10(M0 / N m) - 9.1) / 1.5.

    It is the IASPEI standard, and a definition: it was chosen to agree with the older magnitudes
    where they work, and unlike them it does not saturate for the largest earthquakes. With no
    moment there was no earthquake, and the law refuses it.
    """
    return agrees(magnitude, magnitude_of(moment))


def stress_drop(moment, radius):
    """(7/16) M0 / R^3: how much a slip over a circle of radius R drops the stress across it."""
    _need_above_zero(moment=moment, radius=radius)
    return exact("7/16") * moment / radius**3


def _a_circular_rupture(drop, moment, radius):
    """The moment and the radius are above zero."""
    return moment > 0 * _newton_metre and radius > 0 * _metre


@law(when=_a_circular_rupture, source=_NMSOP)
def circular_stress_drop(drop, moment, radius):
    """A crack that slips over a circle of radius R, with moment M0, drops the stress across it by
    (7/16) M0 / R^3 (Eshelby).

    It takes the rupture as a flat circle in uniform rock. R is the hard part: it is read from the
    corner frequency of the waves, and an error there is cubed. A rupture of no size is refused.
    """
    return agrees(drop, stress_drop(moment, radius))


def coulomb_stress_change(shear, unclamping, friction):
    """Delta sigma_f = Delta tau + mu' Delta sigma_n: how much nearer a fault is to slipping.

    Delta tau is the change of shear along the fault's slip, Delta sigma_n the change of normal
    stress, counted positive when the fault is loosened, and mu' the effective friction, which
    takes in the pore fluid. A positive change brings the fault closer to failure.
    """
    if not friction >= 0:
        raise ChemError(f"the friction cannot be below zero: it is {friction}")
    return shear + friction * unclamping


@theorem
def one_unit_of_magnitude_is_ten_to_the_three_halves_of_moment():
    """M0 = 10^18 N m is Mw 5.9 and 5.5 10^23 N m is Mw 9.76, as the manual has them; one unit of
    magnitude is a factor 10^(3/2), about 31.6, in moment."""
    small, great = quantity("1e18 N m"), quantity("5.5e23 N m")
    step = moment_of(exact(7)) / moment_of(exact(6))
    return (
        abs(magnitude_of(small) - exact("5.9")) < exact("0.05")
        and abs(magnitude_of(great) - exact("9.76")) < exact("0.005")
        and exact("31.6") < step < exact("31.7")
        and agrees(magnitude_of(moment_of(exact("6.5"))), exact("6.5"))
        and moment_magnitude(magnitude_of(small), small)
        and not moment_magnitude(exact(7), small)
        and moment_magnitude.applies(magnitude_of(small), small)
        and not moment_magnitude.applies(exact(0), 0 * small)
    )


@theorem
def the_stress_drop_of_a_circle_is_seven_pi_over_sixteen_of_the_strain():
    """For every rigidity, slip and radius above zero, a circle of area pi R^2 has
    (7/16) M0 / R^3 = (7 pi / 16) mu D / R. A moment of 10^18 N m over a circle 3 km across drops
    about 16 MPa; spread over 30 km it drops a thousandth of that."""
    mu, slip = unknown("rigidity", "Pa"), unknown("slip", "m")
    radius, circle = unknown("radius", "m"), unknown("circle constant")
    with given(mu > 0, slip > 0, radius > 0, circle > 0):
        moment = mu * slip * circle * radius**2
        strain = show(exact("7/16") * moment / radius**3 == 7 * circle / 16 * mu * slip / radius)
    moment_n, radius_n = quantity("1e18 N m"), quantity("3 km")
    drop = stress_drop(moment_n, radius_n)
    return (
        strain
        and quantity("16 MPa") < drop < quantity("16.3 MPa")
        and agrees(stress_drop(moment_n, 10 * radius_n), drop / 1000)
        and circular_stress_drop(drop, moment_n, radius_n)
        and not circular_stress_drop(2 * drop, moment_n, radius_n)
        and circular_stress_drop.applies(drop, moment_n, radius_n)
        # A rupture of no size has no stress drop to speak of.
        and not circular_stress_drop.applies(drop, moment_n, 0 * radius_n)
    )


@theorem
def loosening_a_fault_brings_it_closer_to_slipping():
    """With mu' = 0.4, a fault loosened by 1 bar and sheared back by 0.3 bar is brought 0.1 bar
    closer to failure; clamped by the same bar, it is taken 0.7 bar further away."""
    bar = quantity("1e5 Pa")
    friction = exact("0.4")
    closer = coulomb_stress_change(-exact("0.3") * bar, bar, friction)
    further = coulomb_stress_change(-exact("0.3") * bar, -bar, friction)
    return agrees(closer, exact("0.1") * bar) and agrees(further, -exact("0.7") * bar)
