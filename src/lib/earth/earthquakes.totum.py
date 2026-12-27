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


# How many earthquakes: Gutenberg and Richter's count by size, and Omori and Utsu's decay of
# the aftershocks.
_SEISMICITY = (
    "Nanjo, Izutsu, Orihara and Kamogawa, Changes in seismicity pattern due to the 2016 Kumamoto"
    " earthquake sequence, Tectonophysics 822, 229175 (2022), doi:10.1016/j.tecto.2021.229175,"
    " arXiv:2104.01598, sections 1 and 2; after Gutenberg and Richter (1944), Omori (1894) and"
    " Utsu (1961)"
)
_day = quantity("1 day")
_calculus_for_aftershocks = use("calculus")


def gutenberg_richter_count(a_value, b_value, magnitude):
    """N = 10^(a - b M): how many earthquakes reach magnitude M or more, for given a and b."""
    _need_above_zero(**{"b-value": b_value})
    return exp((a_value - b_value * magnitude) * log(10))


def _a_catalogue(count, a_value, b_value, magnitude):
    """The b-value is above zero and the count is not below zero.

    The magnitudes must be at or above those the network records completely, or small shocks
    go missing and the count falls short of the line.
    """
    try:
        _need_above_zero(**{"b-value": b_value})
        return not count < 0
    except ChemError, TypeError:
        return False


@law(when=_a_catalogue, source=_SEISMICITY)
def gutenberg_richter(count, a_value, b_value, magnitude):
    """The earthquakes of magnitude M or more number 10^(a - b M): log10 N = a - b M.

    b is close to 1 almost everywhere, so each unit of magnitude has about ten times fewer
    earthquakes; a sets how active the region is. It is a law of counts in a catalogue, true
    for a large enough sample above its magnitude of completeness, and says nothing of when.
    """
    return agrees(count, gutenberg_richter_count(a_value, b_value, magnitude))


def _in_days(name, value):
    if getattr(value, "dimension", None) != _day.dimension:
        raise ChemError(f"the {name} must be a time")
    return value / _day


def omori_utsu_rate(k_value, c_value, p_value, time):
    """lambda = k (c + t)^-p: aftershocks per day a time t after the mainshock, with c and t in
    days and k the rate when c + t is one day."""
    c, t = _in_days("c-value", c_value), _in_days("time", time)
    _need_above_zero(**{"c-value": c, "p-value": p_value})
    if t < 0:
        raise ChemError("the time must not be before the mainshock")
    return k_value * exp(-p_value * log(c + t))


def omori_utsu_count(k_value, c_value, p_value, time):
    """The aftershocks from the mainshock to t: the integral of k (c + t)^-p, in days.

    It is k (c^(1-p) - (c + t)^(1-p)) / (p - 1), or k ln((c + t) / c) when p = 1.
    """
    c, t = _in_days("c-value", c_value), _in_days("time", time)
    _need_above_zero(**{"c-value": c, "p-value": p_value})
    per_day = k_value * _day
    if p_value == 1:
        return per_day * log((c + t) / c)
    rise = 1 - p_value
    return per_day * (exp(rise * log(c)) - exp(rise * log(c + t))) / (p_value - 1)


def _an_aftershock_sequence(rate, k_value, c_value, p_value, time):
    """The c-value and p-value are above zero, the times are times, and t is not before the shock.

    The decay is that of one mainshock's aftershocks, above the catalogue's completeness, and
    not of the background rate or of the aftershocks' own aftershocks.
    """
    try:
        omori_utsu_rate(k_value, c_value, p_value, time)
    except ChemError, TypeError:
        return False
    return True


@law(when=_an_aftershock_sequence, source=_SEISMICITY)
def omori_utsu(rate, k_value, c_value, p_value, time):
    """A time t after a mainshock its aftershocks come at k (c + t)^-p per day.

    p is near 1, so the rate falls almost as 1 / t; c, a fraction of a day, keeps it finite at
    the start. Omori's original law is p = 1 and c = 0. The total from 0 to t grows without
    end for p of 1 or less, slowly, as a logarithm when p = 1.
    """
    return agrees(rate, omori_utsu_rate(k_value, c_value, p_value, time))


@theorem
def each_unit_of_magnitude_has_ten_times_fewer_earthquakes_when_b_is_one():
    """With a = 5 and b = 1 there are 100 shocks of magnitude 3 or more and 10 of 4 or more,
    exactly. With b = 0.9 the step is 10^0.9 = 7.94. The count is the one the law asks for,
    and the law refuses a b-value of 0."""
    hundred, ten = gutenberg_richter_count(5, 1, 3), gutenberg_richter_count(5, 1, 4)
    step = gutenberg_richter_count(5, exact("0.9"), 3) / gutenberg_richter_count(5, exact("0.9"), 4)
    return (
        agrees(hundred, 100)
        and agrees(ten, 10)
        and exact("7.94") < step < exact("7.95")
        and gutenberg_richter(hundred, 5, 1, 3)
        and not gutenberg_richter(ten, 5, 1, 3)
        and not gutenberg_richter.applies(ten, 5, 0, 3)
    )


@theorem
def a_hundred_aftershocks_a_day_add_up_to_555_in_ten_days():
    """With k = 100 per day, c = 0.05 day and p = 1.1, the count to 10 days is 555 and to one day
    354: most come in the first day. The count's slope is the rate at 1/2, 1 and 5 days, so it
    is the rate added up. The rate at the start is 28.5 times that a day later. With p = 1 the count
    to 10 days is 530, from the logarithm. The law refuses a time before the mainshock."""
    k, c, p = quantity("100 day^-1"), quantity("0.05 day"), exact("1.1")
    ten, one = omori_utsu_count(k, c, p, 10 * _day), omori_utsu_count(k, c, p, _day)
    calc = _calculus_for_aftershocks

    def count_in_days(days):
        rest = calc.exponential((1 - p) * calc.logarithm(exact("0.05") + days))
        return 100 * (exp((1 - p) * log(exact("0.05"))) - rest) / (p - 1)

    # The count's slope is the rate, so the closed form is the rate added up.
    per_day = quantity("1 day^-1")
    slopes = all(
        agrees(calc.slope(count_in_days, at) * per_day, omori_utsu_rate(k, c, p, at * _day))
        for at in (exact("1/2"), exact(1), exact(5))
    )
    start = omori_utsu_rate(k, c, p, 0 * _day) / omori_utsu_rate(k, c, p, _day)
    plain = omori_utsu_count(k, c, 1, 10 * _day)
    rate = omori_utsu_rate(k, c, p, _day)
    return (
        555 < ten < 556
        and 354 < one < 355
        and slopes
        and exact("28.4") < start < exact("28.6")
        and 530 < plain < 531
        and omori_utsu(rate, k, c, p, _day)
        and not omori_utsu(2 * rate, k, c, p, _day)
        and not omori_utsu.applies(rate, k, c, p, -_day)
    )
