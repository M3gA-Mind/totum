"""How much current light frees from a metal (Stoletov), and what colour has to do with it.

Light on a metal frees electrons, and a plate that collects them carries a current. Stoletov
(1888) found that this saturation current is proportional to the light that falls on the metal.
The colour sets only whether electrons leave at all (the threshold of `light`) and how many
photons make a given power. Each photon frees at most one electron, so the current is e times the
yield times the photons per second. The speed of the electrons does not depend on brightness, so
the stopping voltage does not either.

The yield is the electrons collected for each photon, and it has to be given: nothing here works it
out. For a metal in vacuum it is small, such as 1.2e-4 for lead at 266 nm (Smedley and others,
EPAC 2004, Table 1). That table prints no error, so no theorem compares with it, and the vacuum
cell is not held against a measured current. A silicon photodiode frees its electrons inside the
crystal, not into a vacuum, and its yield is near 1. Its current follows the same law, but a diode
has no vacuum gap and no cloud of electrons in front of a cathode, so only the metal cell meets
the space-charge range. The diode is held against measurements below, and the gap against
Poisson's equation.
"""

from decimal import Decimal as _Decimal
from decimal import localcontext as _localcontext
from fractions import Fraction as _Fraction

from totum.units import middle

_constants = use("constants")
_circuits = use("circuits")
_light = use("light")
_particles = use("particles")
_simulation = use("simulation")
_h, _c, _e = _constants.planck, _constants.speed_of_light, _constants.elementary_charge
_NUMBER = (int, type(exact(1)), Quantity)

_PHOTONS = 40000
"""How many photons the raw physics throws. Chance moves a current by 0.5% at a yield of 1/2."""

_SIDE = 100
"""The plates are at least ten gaps wide, so a field in the middle is a flat one."""


def _is(value, unit):
    """Whether this is a quantity of the unit given."""
    return isinstance(value, Quantity) and value.dimension == quantity(f"1 {unit}").dimension


def _need(name, value, unit):
    """Refuse anything but a quantity of this unit that is above zero."""
    if not _is(value, unit):
        raise ChemError(f"the {name} must be a quantity in {unit}: it is {value}")
    if not value > 0 * value:
        raise ChemError(f"the {name} must be above zero: it is {value}")


def _check_yield(yield_):
    """Refuse a yield that is not a share: it is at most one electron for each photon."""
    plain = isinstance(yield_, Quantity) and yield_.dimension == pi.dimension
    if isinstance(yield_, bool) or not (plain or isinstance(yield_, _NUMBER[:2])):
        raise ChemError(
            f"the quantum yield must be a plain number from above 0 to 1: it is {yield_}"
        )
    if not exact(0) < yield_ <= exact(1):
        raise ChemError(
            "the quantum yield is the share of photons that free an electron: use 0 < yield <= 1"
        )


def _plain(x, unit):
    """A quantity as a plain number of some unit, to 30 digits."""
    value = middle(x / quantity(f"1 {unit}")).value
    return _Decimal(value.numerator) / value.denominator


_START = _Decimal("1e-10")
_PER = 20
_TURNS = 20


def _by_poisson(voltage, gap, area):
    """Step Poisson's equation across the gap, to find the current that gives the anode its voltage.

    Electrons leave the cathode at rest, with no field there. At each place the potential V sets
    their speed v (by energy, with the mass that grows near the speed of light), their density
    is J / (e v), and Poisson's equation gives how fast the field changes. The gap is crossed in
    steps of a twentieth of the length over which the field changes (fourth order), and the
    current J is found by halving the range in which the voltage at the anode is the one asked
    for. The start is a ten-billionth of the voltage, because the density is endless at zero.
    """
    volts, width = _plain(voltage, "V"), _plain(gap, "m")
    with _localcontext() as context:
        context.prec = 30
        eps = _plain(_constants.vacuum_permittivity, "F/m")
        charge, mass, light = (
            _plain(_e, "C"),
            _plain(_particles.electron.mass, "kg"),
            _plain(_c, "m/s"),
        )
        rest, one = mass * light**2 / charge, _Decimal(1)

        def slowness(v):
            """One over the speed of an electron that has fallen through v volts."""
            lorentz = one + v / rest
            return one / (light * (one - one / (lorentz * lorentz)).sqrt())

        def potential_at_anode(current):
            """The potential after the gap, if each metre of it is crossed by this current."""
            k, place, v, slope = current / eps, _Decimal(0), volts * _START, _Decimal(0)

            def push(v, slope):
                return slope, k * slowness(v)

            while place < width:
                step = min((v / (k * slowness(v))).sqrt() / _PER, width - place)
                a = push(v, slope)
                b = push(v + step / 2 * a[0], slope + step / 2 * a[1])
                c = push(v + step / 2 * b[0], slope + step / 2 * b[1])
                d = push(v + step * c[0], slope + step * c[1])
                v += step / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
                slope += step / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
                place += step
            return v

        # A first guess from the dimensions alone, doubled or halved until it brackets the answer.
        low = high = eps * (2 * charge / mass).sqrt() * volts ** _Decimal("1.5") / width**2
        while potential_at_anode(low) > volts:
            low /= 2
        while potential_at_anode(high) < volts:
            high *= 2
        for _ in range(_TURNS):
            middle_ = (low + high) / 2
            if potential_at_anode(middle_) < volts:
                low = middle_
            else:
                high = middle_
        found = (low + high) / 2
    return quantity("1 A/m^2") * _Fraction(found) * area


def _slow(voltage, gap, area):
    """The voltage is above zero and at most 10 kV, so the electrons are slow enough for Newton."""
    return (
        _is(voltage, "V")
        and _is(gap, "m")
        and _is(area, "m^2")
        and quantity("0 V") < voltage <= quantity("10 kV")
        and gap > 0 * gap
        and area > 0 * area
    )


@reduction(
    of=_by_poisson,
    tried=[
        (quantity("1 V"), quantity("10 mm"), quantity("1 cm^2")),
        (quantity("10 V"), quantity("2 mm"), quantity("4 cm^2")),
        (quantity("1 kV"), quantity("1 mm"), quantity("1 cm^2")),
        (quantity("10 kV"), quantity("3 mm"), quantity("2 cm^2")),
    ],
    within=exact("0.003"),
    when=_slow,
)
def space_charge_limit(voltage, gap, area):
    """The most current that a flat vacuum gap carries before freed electrons crowd each other out.

    This is the Child and Langmuir limit, 4/9 eps0 sqrt(2 e / m) V^(3/2) / d^2 for each area, for
    electrons that start at rest. Approximate: to 0.3% at up to 10 kV, where the electrons gain 2%
    of their rest energy and Newton's speed starts to fail (0.2% off at 10 kV, 2% at 100 kV). It
    describes a flat gap of infinite width, so the plates must be wide.
    """
    return (
        4
        * _constants.vacuum_permittivity
        / 9
        * sqrt(2 * _e * voltage / _particles.electron.mass)
        * voltage
        / gap**2
        * area
    )


def saturation_current(power, wavelength, yield_):
    """The current when every freed electron is collected: e * yield * power / (h f)."""
    _need("power", power, "W")
    _need("wavelength", wavelength, "m")
    _check_yield(yield_)
    return _e * yield_ * power * wavelength / (_h * _c)


def _unchoked(current, yield_, power, frequency, voltage, gap, area):
    """The current is below the Child and Langmuir limit of a flat gap, so no cloud forms.

    The gap is at most 10 kV, and the plates are at least ten gaps wide.
    """
    return (
        _is(current, "A")
        and space_charge_limit.applies(voltage, gap, area)
        and area >= _SIDE * gap**2
        and current < space_charge_limit(voltage, gap, area)
    )


@law(when=_unchoked)
def stoletov(current, yield_, power, frequency, voltage, gap, area):
    """The saturation current is proportional to the light power, and falls with its frequency.

    It is e times the yield times the photons per second, power / (h f), when every freed
    electron reaches the plate. It
    holds while the current is below the Child and Langmuir limit of the gap, and for light weak
    enough that each electron takes one photon, as in `light.photoelectric`. The limit does not say
    how weak that is, and this program does not compute it. Electrons that start with some speed
    are ignored, so the voltage must be well above the stopping voltage.
    """
    _check_yield(yield_)
    _need("power", power, "W")
    _need("frequency", frequency, "Hz")
    return agrees(current, _e * yield_ * power / (_h * frequency))


def photocurrent(power, wavelength, hold, yield_):
    """The saturation current of light on a metal for a work function, none below its threshold."""
    _need("work function", hold, "J")
    _need("wavelength", wavelength, "m")
    if _h * _c / wavelength < hold:
        return 0 * saturation_current(power, wavelength, yield_)
    return saturation_current(power, wavelength, yield_)


def stopping_voltage(wavelength, hold):
    """The voltage that just stops the fastest freed electrons: their energy over e."""
    _need("wavelength", wavelength, "m")
    _need("work function", hold, "J")
    return _light.freed_electron_energy(wavelength, hold) / _e


def _by_dice(power, wavelength, hold, yield_):
    """Send 40000 photons, one at a time. Each frees an electron with the chance of the yield."""
    energy = _light.photon_energy(wavelength)
    time = _PHOTONS * energy / power
    dice, freed = _simulation.Dice(7), 0
    if energy >= hold:
        for _ in range(_PHOTONS):
            if dice.happens(yield_):
                freed += 1
    return _e * freed / time


def _above_threshold(power, wavelength, hold, yield_):
    """The photons carry more than the work function, and the yield is a share of 1/2 to 1."""
    return (
        _is(power, "W")
        and _is(wavelength, "m")
        and _is(hold, "J")
        and power > 0 * power
        and wavelength > 0 * wavelength
        and isinstance(yield_, _NUMBER)
        and not isinstance(yield_, bool)
        and _h * _c / wavelength > hold
        and exact("1/2") <= yield_ <= exact(1)
    )


@reduction(
    of=_by_dice,
    tried=[
        (quantity("1 uW"), quantity("400 nm"), quantity("1.95 eV"), exact("1/2")),
        (quantity("1 mW"), quantity("532 nm"), quantity("2.1 eV"), exact("0.6")),
        (quantity("30 nW"), quantity("500 nm"), quantity("1.95 eV"), exact("0.9")),
        (quantity("5 W"), quantity("640 nm"), quantity("1.9 eV"), exact("1")),
    ],
    within=exact("0.02"),
    when=_above_threshold,
)
def photocurrent_by_counting(power, wavelength, hold, yield_):
    """Photons that each free at most one electron give a current in proportion to their number."""
    return photocurrent(power, wavelength, hold, yield_)


# The responsivity of a silicon trap detector (two photodiodes and a mirror), from J. H. Lehman,
# I. Vayshenker, D. J. Livigni and J. Hadler, J. Res. NIST 109, 291 (2004), Table 1, DUT1. The
# laser-optimised cryogenic radiometer (LOCR, relative uncertainty 0.05%, k = 2) measured the
# first two, in watts, with no photon counting. The spectral comparator (SR, 10 uW, 1.24%) the
# rest. Each bound below is the table's expanded uncertainty, as a spread.
_SOURCE = "Lehman et al., J. Res. NIST 109, 291 (2004), Table 1 (DUT1)"
_at_514 = measured("0.4046(2) A/W", _SOURCE + ", LOCR, 514 nm, 0.05%")
_at_633 = measured("0.5014(3) A/W", _SOURCE + ", LOCR, 632.8 nm, 0.05%")
_at_633_weak = measured("0.5013(62) A/W", _SOURCE + ", SR at 10 uW, 632.8 nm, 1.24%")
_at_672 = measured("0.5332(66) A/W", _SOURCE + ", SR, 672.4 nm, 1.24%")
# Millikan, Phys. Rev. 7, 355 (1916), sodium: "the slope of the volt-frequency line ... 4.128 x
# 10^-15", with "the maximum uncertainty in the slope at about 1 in 200 or 0.5 per cent."
_millikan_slope = measured("4.128(21)e-15 V/Hz", "Millikan, Phys. Rev. 7, 355 (1916), sodium")


def _yield_of(responsivity, wavelength):
    """The quantum yield that a measured current per watt means: R h c / (e lambda)."""
    _need("responsivity", responsivity, "A/W")
    _need("wavelength", wavelength, "m")
    return responsivity * _h * _c / (_e * wavelength)


_gap = (quantity("10 V"), quantity("2 mm"), quantity("4 cm^2"))
_watt, _tenth = quantity("1 uW"), exact("1/10")


@theorem
def a_calibrated_silicon_detector_follows_the_photon_count():
    """A silicon photodiode (electrons freed inside the crystal) gives a current per watt that
    rises by 24% from 514 nm to 633 nm, and it is the photons that do it.

    Reading the yield off 514 nm gives 0.976. It predicts the current at 633 nm to 1%, and at
    672 nm to within that reading's own 1.24%. A current in proportion to power alone would
    miss by 24%.
    """
    eta = _yield_of(_at_514, quantity("514 nm"))
    power, there = quantity("1 mW"), quantity("632.8 nm")
    predicted = saturation_current(power, there, eta)
    near = quantity("672.4 nm")
    return (
        exact("0.97") < eta < exact("0.98")
        and abs(predicted / (_at_633 * power) - 1) < exact("0.01")
        and agrees(saturation_current(power, near, eta), _at_672 * power)
        and abs(_at_633 / _at_514 - 1) > exact("0.2")
    )


def _refused_yield():
    """Whether a yield above one is refused."""
    try:
        saturation_current(_watt, quantity("500 nm"), exact("3/2"))
    except ChemError:
        return True
    return False


@theorem
def no_detector_frees_more_than_one_electron_per_photon():
    """Both radiometer values give a yield below 1, and a yield above 1 is refused."""
    return (
        _yield_of(_at_514, quantity("514 nm")) < 1
        and _yield_of(_at_633, quantity("632.8 nm")) < 1
        and _refused_yield()
    )


@theorem
def the_current_stays_in_proportion_over_two_decades_of_power():
    """Two measurements of one detector, at 10 uW and at 1 mW, give the same amps per watt.

    They are two systems (a spectral comparator and the radiometer), and agree to the 1.24% of
    the first.
    """
    return agrees(_at_633_weak, _at_633) and not agrees(_at_633_weak, exact("1.1") * _at_633)


@theorem
def a_vacuum_cell_follows_the_law_until_the_gap_chokes():
    """A cell that frees one electron in 8000 photons: 100 times the power, 100 times the current.

    The cell is 10 V across 2 mm, plates 2 cm wide, and its yield is made up. Ten times too much
    current for the light, or a tenth of it, is not the law. The detector's responsivity is not
    used: a vacuum gap is not a diode.
    """
    eta, wavelength = exact("1/8000"), quantity("266 nm")
    low, high = quantity("10 uW"), quantity("1 mW")
    frequency = _c / wavelength
    one = saturation_current(low, wavelength, eta)
    two = saturation_current(high, wavelength, eta)
    return (
        agrees(two, 100 * one)
        and stoletov(one, eta, low, frequency, *_gap)
        and stoletov(two, eta, high, frequency, *_gap)
        and not stoletov(10 * two, eta, high, frequency, *_gap)
        and not stoletov(two / 10, eta, high, frequency, *_gap)
    )


@theorem
def a_gap_that_cannot_carry_the_current_is_outside_the_law():
    """A yield of 0.98 at 1 mW gives 0.4 mA, far below the limit of 7 mA. Little voltage chokes."""
    eta, wavelength = exact("98/100"), quantity("532 nm")
    power = quantity("1 mW")
    current = saturation_current(power, wavelength, eta)
    low_gap = (quantity("0.2 V"), _gap[1], _gap[2])
    narrow = (_gap[0], _gap[1], quantity("1 cm^2"))
    frequency = _c / wavelength
    return (
        stoletov.applies(current, eta, power, frequency, *_gap)
        and not stoletov.applies(current, eta, power, frequency, *low_gap)
        and not stoletov.applies(current, eta, power, frequency, *narrow)
        and not stoletov.applies(20 * current, eta, power, frequency, *_gap)
        and space_charge_limit(*_gap) > 10 * current
    )


@theorem
def the_space_charge_limit_follows_the_three_halves_power_law():
    """Child and Langmuir: V^(3/2) / d^2, for each area, checked against Poisson's equation.

    The reduction `space_charge_limit` steps Poisson's equation across the gap, in four cases from
    1 V to 10 kV, so the 4/9 and both powers are checked, and not taken from a formula. At 100 kV
    the formula is out of its range and 2% off, because the electrons are fast. The formula keeps
    its scaling: twice the voltage gives 2^(3/2) times the current, twice the gap a quarter.
    """
    volts, gap, area = _gap
    base = space_charge_limit(volts, gap, area)
    return (
        agrees(space_charge_limit(4 * volts, gap, area), 8 * base)
        and agrees(space_charge_limit(volts, 2 * gap, area), base / 4)
        and agrees(space_charge_limit(volts, gap, 2 * area), 2 * base)
        and not agrees(space_charge_limit(volts, 2 * gap, area), base / 2)
        and abs(space_charge_limit.gap(quantity("5 kV"), quantity("4 mm"), area)) < exact("0.003")
        and not space_charge_limit.applies(quantity("100 kV"), gap, area)
        and abs(space_charge_limit.gap(quantity("100 kV"), quantity("1 mm"), area)) > exact("0.01")
    )


@theorem
def below_the_threshold_no_brightness_frees_an_electron():
    """Caesium frees electrons below 636 nm. At 700 nm even a million times the light gives none."""
    hold, yield_ = _light.caesium_hold, exact("1/5")
    dim, bright = quantity("1 uW"), quantity("1 W")
    red, blue = quantity("700 nm"), quantity("500 nm")
    return (
        photocurrent(bright, red, hold, yield_) == quantity("0 A")
        and photocurrent(dim, blue, hold, yield_) > quantity("0 A")
        and _light.threshold(hold) < red
        and _light.threshold(hold) > blue
        and photocurrent_by_counting.applies(dim, blue, hold, exact("1/2"))
        and not photocurrent_by_counting.applies(dim, red, hold, exact("1/2"))
    )


@theorem
def brightness_changes_the_current_and_not_the_stopping_voltage():
    """Violet light on caesium: a hundred times the power is a hundred times the current.

    In this model the stopping voltage is the energy of the fastest electron over e, from `light`,
    and only colour and metal enter it. That is Lenard's finding. Millikan (Phys. Rev. 7, 355, 1916)
    found the same in sparks at one thousandth of the arcs' mean power in the same colour and a
    thousand times the instantaneous one: "exactly the same energies of emission". No number of
    his is run here for it, and the measured slope below is its check.
    """
    wavelength, hold, eta = quantity("400 nm"), _light.caesium_hold, exact("1/5")
    stop = stopping_voltage(wavelength, hold)
    weak = photocurrent(quantity("1 uW"), wavelength, hold, eta)
    strong = photocurrent(quantity("100 uW"), wavelength, hold, eta)
    return (
        agrees(strong, 100 * weak)
        and _light.photoelectric(stop * _e, wavelength, hold)
        and quantity("1.1 V") < stop < quantity("1.2 V")
    )


@theorem
def the_stopping_voltage_rises_by_h_over_e_for_each_hertz_as_millikan_measured():
    """Between 404.7 nm and 312.5 nm the slope is h / e, from `light`. Millikan found it for sodium.

    The slope does not depend on the metal, so any work function gives it. He found 4.128e-15 V/Hz
    to 0.5%; h / e is 4.1357e-15, 0.2% above. A factor of 2 would be far outside.
    """
    long, short, hold = quantity("404.7 nm"), quantity("312.5 nm"), quantity("2.3 eV")
    rise = stopping_voltage(short, hold) - stopping_voltage(long, hold)
    slope = rise / (_c / short - _c / long)
    return (
        agrees(slope, _millikan_slope)
        and not agrees(2 * slope, _millikan_slope)
        and not agrees(slope / 2, _millikan_slope)
    )


@theorem
def a_current_of_half_a_milliampere_across_a_kilohm_is_half_a_volt():
    """The trap at 633 nm and 1 mW, read through 1 kohm: the circuit law of `circuits`."""
    current, load = _at_633 * quantity("1 mW"), quantity("1 kohm")
    return _circuits.ohm(current * load, current, load) and agrees(
        current * load, quantity("0.5014 V"), within=quantity("0.001 V")
    )
