"""Electrons in a storage ring turn their spins against the field, all by themselves.

Each time a fast electron bends in a magnet it sheds light, and a very few of those photons flip
its spin. Flipping against the field is a little likelier than flipping back, so a beam polarizes
by up to 8 / (5 sqrt 3) = 92.4%, in a time that falls as the fifth power of the energy (Sokolov and
Ternov, 1964). Positrons settle along the field. The two flip rates are taken from their paper, not
derived: that needs the Dirac equation in a magnetic field. What follows from them is held here.
"""

from totum import *
from totum.units import middle

_constants = use("constants")
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck
_dipoles = use("radiating_charges")
_moments = use("magnetic_moments")
_particles = use("particles")
_simulation = use("simulation")
_electron = _particles.electron.mass
_r_e = _dipoles.classical_electron_radius

# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))
_root_3 = sqrt(3)
_GEV, _KM, _HOUR = quantity("1 GeV"), quantity("1 km"), quantity("1 h")

polarization_limit = 8 / (5 * _root_3)
"""The most that flips alone can reach: (toward - away) / (toward + away) of the two rates."""


def _like(value, unit):
    """Whether `value` is a quantity in this unit, or in a unit of its kind."""
    return isinstance(value, Quantity) and value.dimension == quantity(f"1 {unit}").dimension


def _stretch(energy):
    """The Lorentz factor: the total energy, with the rest energy, over m c^2."""
    return energy / (_electron * _c**2)


def _scale(energy, radius):
    """The rate r_e hbar gamma^5 / (m rho^3), of which both flip rates are a share."""
    if not _like(energy, "J"):
        raise ChemError(f"the energy must be a quantity in J, such as 45 GeV: {energy!r}")
    if not _like(radius, "m"):
        raise ChemError(f"the bending radius must be a quantity in m: {radius!r}")
    if not radius > 0 * radius:
        raise ChemError(f"the bending radius must be above zero: it is {radius}")
    if not _stretch(energy) > 1:
        raise ChemError(
            f"the energy is the total energy, with the rest energy, and must be above "
            f"m c^2 = 0.511 MeV: it is {energy}"
        )
    return _rate_scale(_stretch(energy), radius, _r_e * _hbar / _electron)


def _rate_scale(gamma, radius, coefficient):
    """The common rate scale for the two flips."""
    return coefficient * gamma**5 / radius**3


def _rates(scale, root):
    """Resolve the common scale into rates toward and away from the stable direction."""
    return scale * (5 * root / 16 + exact("1/2")), scale * (5 * root / 16 - exact("1/2"))


def flip_rates(energy, radius):
    """The two spin-flip rates of an electron in a bend, as (toward, away).

    `toward` flips into the direction that the beam settles in, `away` out of it. They are
    (5 sqrt 3 / 16) r_e hbar gamma^5 / (m rho^3) times 1 + 8 / (5 sqrt 3) and 1 - 8 / (5 sqrt 3),
    as Sokolov and Ternov found. They are taken from the paper, not derived.
    """
    return _rates(_scale(energy, radius), _root_3)


def build_up_time(energy, radius):
    """The time constant of the build-up in a ring that is all magnet, of one bending radius."""
    return _time_from_scale(_scale(energy, radius), _root_3)


def _time_from_scale(scale, root):
    """The inverse total flip rate."""
    return 8 / (5 * root * scale)


def ring_build_up_time(energy, radius, circumference):
    """The same for a ring of which only part bends, at `radius` in the magnets.

    The rate goes as 1 / rho^3, averaged around the ring. The magnets bend the beam through one
    turn, 2 pi rho of length, so the time grows by circumference / (2 pi rho).
    """
    time = build_up_time(energy, radius)  # refuses a bad energy or radius first
    if not _like(circumference, "m"):
        raise ChemError(f"the circumference must be a quantity in m: {circumference!r}")
    if not circumference >= 2 * pi * radius:
        raise ChemError(
            f"a ring that bends the beam through a full turn at radius {radius} is at least "
            f"2 pi rho long: the circumference {circumference} is too short"
        )
    return time * circumference / (2 * pi * radius)


def polarization_after(energy, radius, time):
    """The polarization in the direction it settles in, a time after the beam is unpolarized."""
    if not _like(time, "s") or time < 0 * time:
        raise ChemError(f"the time must be a quantity in s, not below zero: {time!r}")
    return polarization_limit * (1 - exp(-time / build_up_time(energy, radius)))


def settles_along_field(charge_):
    """+1 if a beam of this charge polarizes along the field, -1 if against it.

    The charge is a whole number of elementary charges, as in `particles`: -1 for the electron.
    """
    if isinstance(charge_, bool) or not isinstance(charge_, int):
        raise ChemError(
            f"the charge must be a whole number of elementary charges, such as -1: {charge_!r}"
        )
    if charge_ == 0:
        raise ChemError("a particle with no charge does not radiate in a field: no polarization")
    return 1 if charge_ > 0 else -1


def _in_range(energy, radius):
    """Never raises: the electron has gamma above 100, and a photon takes under 1% of its energy."""
    if not (_like(energy, "J") and _like(radius, "m") and radius > 0 * radius):
        return False
    stretch = _stretch(energy)
    return stretch > 100 and 3 * _hbar * stretch**2 / (2 * _electron * _c * radius) < exact("1/100")


def _classical_beam(limit, time, energy, radius):
    """The electron has a Lorentz factor above 100, and a photon takes under 1% of its energy.

    The share of the energy that a photon takes, at the critical energy, is
    3 hbar gamma^2 / (2 m c rho), which Mohanmurthy and Dutta (arXiv:1309.6711) call xi. The 1%
    is a chosen margin and not a computed limit: no raw physics here tests it. For the radiated
    power the first quantum correction is 1 - (55 sqrt 3 / 24) xi, about 4% at xi = 1% (same
    source, equation 4). The size of the correction to the flip rates is not known to this
    program. LEP at 45 GeV has xi = 1.5e-6.
    """
    return _in_range(energy, radius)


@law(when=_classical_beam)
def sokolov_ternov(limit, time, energy, radius):
    """A beam in a bend polarizes to 8 / (5 sqrt 3) in 8 m rho^3 / (5 sqrt 3 r_e hbar g^5).

    Holds for a flat ring with no spin rotators and no depolarization, which lower the limit
    and change the time. Where a photon takes more than 1% of the energy the rates are no longer
    these, and nothing here says by how much. Inside the range the quantum corrections are not
    zero, only small, and unknown for the rates: see the range.
    """
    closed = 8 * _electron * radius**3 / (5 * _root_3 * _r_e * _hbar * _stretch(energy) ** 5)
    return agrees(limit, 8 / (5 * _root_3)) and agrees(time, closed)


@law
def against_or_along(direction, charge_):
    """Electrons polarize against the field (-1), positrons along it (+1)."""
    return direction == settles_along_field(charge_)


def _follow_the_rates(energy, radius, time):
    """Change the polarization by the two flip rates, in 400 steps with a midpoint rule.

    In a step it changes by toward * (1 - P) - away * (1 + P), for half of 1 - P and 1 + P of
    the beam in each state. No formula for the limit or the time is used. The bounds do not cover
    the steps: the gap to the formula is under 0.0002% at the ends of the range.
    """
    toward, away = flip_rates(energy, radius)
    step = time / 400
    p = 0 * _ROUND
    for _ in range(400):
        slope = toward * (1 - p) - away * (1 + p)
        guess = p + slope * step
        p += (slope + toward * (1 - guess) - away * (1 + guess)) / 2 * step
    return p


def _in_taus(energy, radius, time):
    """The time over the build-up time, as a plain number: a range only decides, bounds or not."""
    return middle(time / build_up_time(energy, radius)).value


def _within_five_times(energy, radius, time):
    """The beam is in range, and the time is from 0 to 5 times the build-up time."""
    return (
        _in_range(energy, radius) and _like(time, "s") and 0 <= _in_taus(energy, radius, time) <= 5
    )


_flat = (45 * _GEV, 3 * _KM)


@reduction(
    of=_follow_the_rates,
    when=_within_five_times,
    tried=[
        (*_flat, _HOUR),
        (*_flat, 4 * _HOUR),
        (100 * _GEV, 3 * _KM, quantity("5 min")),
        (5 * _GEV, quantity("30 m"), _HOUR),
    ],
    within=exact("0.00001"),
)
def polarization_by_formula(energy, radius, time):
    """The polarization is 8 / (5 sqrt 3) times 1 - exp(-t / tau), with the time constant tau."""
    return polarization_after(energy, radius, time)


def _toss_electrons(energy, radius, time):
    """Give 20000 electrons a die each, and flip each with the chance of its rate in a step.

    Half start in each state. In each of 50 steps an electron flips with the chance rate times
    step, from its own state. The polarization is how many more are settled than not. Chance
    scatters it: the standard error is sqrt((1 - P^2) / 20000) in P, which is at most 1.0% of P
    in the range, so `within` is four standard errors. Over 40 seeds the largest gap in the range
    was 2.9% (most seeds, under 2%); with 100 and 200 steps, over 5 seeds, it was 2.4% with no
    trend: chance, not steps. `within` was not set from these runs.
    """
    toward, away = flip_rates(energy, radius)
    step = time / 50
    fine = 10**9  # a chance is cut to a whole number of billionths, so the dice stay whole numbers
    below_in = int(middle(toward * step).value * fine)
    below_out = int(middle(away * step).value * fine)
    dice, count = _simulation.Dice(7), 20000
    settled, others = count // 2, count - count // 2
    for _ in range(50):
        gone_in = sum(dice.below(fine) < below_in for _ in range(others))
        gone_out = sum(dice.below(fine) < below_out for _ in range(settled))
        settled, others = settled + gone_in - gone_out, others - gone_in + gone_out
    return exact(settled - others) / count


def _worth_throwing(energy, radius, time):
    """The beam is in range, and the time is from 1 to 2 times the build-up time."""
    return (
        _in_range(energy, radius) and _like(time, "s") and 1 <= _in_taus(energy, radius, time) <= 2
    )


@reduction(
    of=_toss_electrons,
    when=_worth_throwing,
    tried=[
        (*_flat, 5 * _HOUR),
        (*_flat, 7 * _HOUR),
        (100 * _GEV, 3 * _KM, quantity("5 min")),
    ],
    within=exact("0.04"),
)
def polarization_of_a_bunch(energy, radius, time):
    """The polarization of a bunch of electrons that flip by chance is the same exponential."""
    return polarization_after(energy, radius, time)


_ring = (45 * _GEV, quantity("3100 m"), quantity("27 km"))


def _refused(call, *words):
    """Whether the call raises a ChemError that says all of the words."""
    try:
        call()
    except ChemError as error:
        return all(word in str(error) for word in words)
    return False


@theorem
def any_two_state_population_relaxes_at_the_sum_of_the_rates():
    """Check the master equation, initial value, and stationary population for every pair.

    The opposite population is 1 - p. The normalized deviation obeys a homogeneous
    linear equation with constant negative coefficient, so the exponential solution is
    unique and tends to zero. A vanishing rate gives an absorbing state.
    """
    forward, reverse = unknown("forward"), unknown("reverse")
    initial = unknown("initial", between=(0, 1))
    t = unknown("t")
    with given(forward >= 0, reverse >= 0, forward + reverse > 0):
        limit, rate = two_state_relaxation(forward, reverse)

        def population(time):
            return limit + (initial - limit) * exp(-rate * time)

        p = population(t)
        return (
            show(population(0) == initial)
            and show(forward * (1 - limit) == reverse * limit)
            and show(rate == forward + reverse)
            and show(partial(p, t) == forward * (1 - p) - reverse * p)
        )


@theorem
def the_spin_flip_limit_and_time_hold_throughout_the_range():
    """Apply the two-state identities for every positive rate scale of a bend.

    The scale covers the whole physical range: r_e, hbar, m, gamma and rho
    are all positive there. The algebra uses the positive root of three.
    """
    gamma = unknown("gamma", above=100)
    radius = unknown("radius", above=0)
    coefficient = unknown("coefficient", above=0)
    root = unknown("sqrt_3", between=(exact("17/10"), exact("18/10")))
    scale = _rate_scale(gamma, radius, coefficient)
    toward, away = _rates(scale, root)
    limit, rate = two_state_relaxation(toward, away)
    return (
        show(2 * limit - 1 == 8 / (5 * root))
        and show(1 / rate == _time_from_scale(scale, root))
    )


@theorem
def the_rates_make_the_limit_and_the_time():
    """The rates give 92.4%, and 1 over their sum is the closed form. 100% or half the time fail."""
    energy, radius = _ring[:2]
    toward, away = flip_rates(energy, radius)
    limit, time = (toward - away) / (toward + away), 1 / (toward + away)
    return (
        abs(limit - exact("0.9238")) < exact("0.0001")
        and sokolov_ternov(limit, time, energy, radius)
        and not sokolov_ternov(exact(1), time, energy, radius)
        and not sokolov_ternov(limit, time / 2, energy, radius)
        and sokolov_ternov.applies(limit, time, energy, radius)
        and not sokolov_ternov.applies(limit, time, quantity("20 MeV"), radius)
        and not sokolov_ternov.applies(limit, time, energy, quantity("1 pm"))
        and sokolov_ternov.applies(limit, time, 100 * _GEV, quantity("3 m"))
        and not sokolov_ternov.applies(limit, time, 100 * _GEV, quantity("1 m"))
        and polarization_by_formula.applies(energy, radius, 4 * time)
        and not polarization_by_formula.applies(energy, radius, 6 * time)
        and not polarization_of_a_bunch.applies(energy, radius, 4 * time)
    )


@theorem
def the_coefficient_matches_the_published_one():
    """tau = 98.66 rho^3 / E^5, in seconds, metres and GeV (Mane, arXiv:1406.0561, equation 1).

    The formula gives 98.6598. A missing 8 / (5 sqrt 3) would give 91.1.
    """
    each = build_up_time(_GEV, quantity("1 m"))
    return abs(each - quantity("98.66 s")) < quantity("0.01 s") and not (
        abs(each * exact("0.924") - quantity("98.66 s")) < quantity("1 s")
    )


@theorem
def the_ring_average_gives_the_published_times_for_lep_and_fcc_ee():
    """Mane (arXiv:1406.0561, table I) gives 348 min for LEP and 16238 min for FCC-ee at the Z.

    LEP: 26.7 km round, bends of 3.1 km, 45.4 GeV. FCC-ee: 100 km, 11 km, 45.5 GeV. Mane works
    them out from this same formula (his equation 1), so this is no measurement: it shows that the
    ring average and the coefficient are copied right. The gaps are under 0.1%, which is the
    rounding of his table. Without the ring average LEP would take 4.2 h and not 5.8 h.
    (Koratzinos, arXiv:1511.01021, table 2, gives 5.8 h for LEP 'at 45 GeV': that is 348 min, so
    it too was worked out at 45.4 GeV. At 45 GeV and these inputs the formula gives 6.1 h.)
    """
    lep = ring_build_up_time(quantity("45.4 GeV"), quantity("3.1 km"), quantity("26.7 km"))
    fcc = ring_build_up_time(quantity("45.5 GeV"), quantity("11 km"), quantity("100 km"))
    flat = build_up_time(quantity("45.4 GeV"), quantity("3.1 km"))
    return (
        abs(lep / quantity("348 min") - 1) < exact("0.001")
        and abs(fcc / quantity("16238 min") - 1) < exact("0.001")
        and abs(flat / quantity("348 min") - 1) > exact("0.2")
    )


@theorem
def lep_takes_about_six_hours_with_its_exact_ring():
    """Blondel et al. (PAC 1997) give 360 min for 'a ring like LEP' at 44.74 GeV: a calculation.

    It is no measurement, and the paper does not say which bending radius it used. The circumference
    is 26659 m (Wikipedia, Large Electron-Positron Collider, infobox). With the dipole radius of
    3096 m (arXiv:1112.2518, table) the formula gives 373 min, 3.6% above. With the mean bend
    radius of 3026 m (arXiv:1504.01627, table) it gives 356 min, 1.0% below, which 360 min
    rounded to two digits can hold. So the 6% found with 27 km, 3.1 km and 45 GeV was rounding
    of the inputs, and what is left is that two radii are in use and the paper names neither.
    These are design values of the ring, not measurements.
    """
    energy, circumference = quantity("44.74 GeV"), quantity("26659 m")
    dipole = ring_build_up_time(energy, quantity("3096 m"), circumference)
    mean = ring_build_up_time(energy, quantity("3026 m"), circumference)
    blondel = quantity("360 min")
    return abs(mean / blondel - 1) < exact("0.015") and exact(
        "0.03"
    ) < dipole / blondel - 1 < exact("0.04")


@theorem
def spear3_polarizes_faster_than_the_formula_says():
    """Wootton et al. (IPAC 2012, MOPPR001, table 2) measured 840 (16) s at SPEAR3, at 3 GeV.

    Their model, 1005 s, is this formula for the ring: bends of 8.14 m and a circumference of
    234.143 m (their table 1); the formula here gives 1003 s, within 0.5% of it. The measurement is
    16% below the model, and the formula is 19% above the measurement (the bound on the
    measurement allows 12% to 27%). The paper writes: 'The 20% difference between the measured
    and model polarisation time has not yet been resolved.'
    Depolarization would shorten the time, as at HERA, but nothing here shows that it is the
    cause. SPEAR3 also has bends of 8.25 m in its matching cells, which one radius leaves out.
    """
    seen = measured("840(16) s", "Wootton et al., IPAC 2012, MOPPR001, table 2 (SPEAR3)")
    here = ring_build_up_time(3 * _GEV, quantity("8.14 m"), quantity("234.143 m"))
    gap = here / seen
    return abs(here / quantity("1005 s") - 1) < exact("0.005") and exact("1.1") < gap < exact("1.3")


@theorem
def the_spin_tune_fixes_the_energy_at_lep():
    """LEP polarized at a spin tune a gamma = 101.5, which Blondel et al. call 44.7 GeV.

    The anomaly a is (g - 2) / 2 from the measured g of the electron, in `magnetic_moments`.
    """
    anomaly = (abs(_moments.electron_g) - 2) / 2
    energy = exact("101.5") / anomaly * _electron * _c**2
    return abs(energy - quantity("44.7 GeV")) < quantity("0.1 GeV")


_HERA = "Gharibyan and Schueler, hep-ex/0310045, table 2 (1996/97 rise-time fits)"
_hera_fits = [
    "1255(55)", "1637(42)", "1328(31)", "1392(61)", "1342(47)", "1367(30)", "1396(49)",
    "1374(25)", "1136(65)", "1251(57)", "1254(90)", "873(37)", "1172(53)", "1362(49)",
    "1388(53)", "1265(49)", "1391(37)", "1463(36)",
]  # fmt: skip


@theorem
def every_measured_rise_time_at_hera_is_shorter_than_the_calculated_one():
    """At 27.5 GeV all 18 fitted rise times are 24% to 60% under the calculated 36.0 min.

    The 36.0 min is the paper's table 1, for the ring with spin rotators. Depolarization competes
    with the flips and shortens the time, as tau / tau_ST = P / P_ST says there. That is all
    this shows. It does not check the time, since HERA bends at more than one radius.
    """
    time_st = exact("36.0") * quantity("1 min")
    fits = [measured(f"{fit} s", _HERA) for fit in _hera_fits]
    return (
        len(fits) == 18
        and all(fit < time_st for fit in fits)
        and all(fit > time_st * exact("0.35") for fit in fits)
    )


@theorem
def lep_polarized_to_57_percent_which_is_well_below_the_limit():
    """Blondel et al. (PAC 1997, section 5.1) measured (57 +- 3)% at 44.7 GeV after spin matching.

    Depolarization, which these laws do not model, takes the rest of the 92.4%.
    """
    seen = measured("0.57(3)", "Blondel et al., PAC 1997, section 5.1 (CERN)")
    return seen < polarization_limit and polarization_limit - seen > exact("0.2")


@theorem
def electrons_go_against_the_field_and_positrons_along_it():
    """Derbenev et al. (hep-ph/0611201) and Barber (physics/9901038, after equation 25)."""
    return (
        against_or_along(-1, _particles.electron.charge)
        and against_or_along(1, _particles.positron.charge)
        and not against_or_along(1, _particles.electron.charge)
        and _refused(lambda: settles_along_field(0), "no polarization")
        and _refused(lambda: settles_along_field(quantity("1 C")), "whole number")
        and _refused(lambda: settles_along_field(True), "whole number")
        and _refused(lambda: settles_along_field("electron"), "whole number")
    )


@theorem
def a_spin_flips_far_less_often_than_the_beam_loses_energy():
    """Flips over fractional energy loss, per second, is (15 sqrt 3 / 16) hbar gamma^2 / (m c rho).

    The energy loss is from `radiating_charges`, which knows nothing of spin.
    """

    def ratio(energy, radius):
        turn = _dipoles.energy_lost_per_turn(
            -_constants.elementary_charge, energy, _electron, radius
        )
        toward, away = flip_rates(energy, radius)
        return (toward + away) / (turn * _c / (2 * pi * radius) / energy)

    def expected(energy, radius):
        return 15 * _root_3 / 16 * _hbar * _stretch(energy) ** 2 / (_electron * _c * radius)

    cases = [(45 * _GEV, quantity("3100 m")), (3 * _GEV, quantity("10 m"))]
    return all(abs(ratio(*case) / expected(*case) - 1) < exact("1e-6") for case in cases) and (
        ratio(*cases[0]) < exact("1e-5")
    )


@theorem
def a_ring_polarizes_what_a_laboratory_magnet_cannot():
    """At 1 T and 300 K heat gives a surplus of 0.2% (`magnetic_moments`). A ring gives 92%.

    The limit has no field, energy or temperature in it: 5 GeV in 30 m reaches it within a day.
    """
    heat = _moments.imbalance(
        _moments.electron_g, _moments.bohr_magneton, quantity("1 T"), quantity("300 K")
    )
    small = polarization_after(5 * _GEV, quantity("30 m"), quantity("1 day"))
    return heat < exact("0.003") and abs(small - polarization_limit) < exact("0.001")


@theorem
def things_that_make_no_ring_are_refused():
    """A negative radius, a bare number, an energy below rest, a ring too short, a negative time."""
    return (
        _refused(lambda: build_up_time(_GEV, quantity("-3 m")), "above zero")
        and _refused(lambda: build_up_time(_GEV, 3), "bending radius must be a quantity")
        and _refused(lambda: build_up_time(quantity("0.1 MeV"), quantity("3 m")), "0.511 MeV")
        and _refused(lambda: ring_build_up_time(_GEV, quantity("30 m"), quantity("1 m")), "short")
        and _refused(lambda: polarization_after(_GEV, quantity("30 m"), -_HOUR), "not below zero")
        and _refused(lambda: ring_build_up_time(_GEV, "30 m", quantity("1 km")), "bending radius")
        and _refused(lambda: ring_build_up_time(_GEV, None, quantity("1 km")), "bending radius")
    )
