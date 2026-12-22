"""What a plasma does where it meets a wall.

Electrons are lighter and faster than ions, so they reach a wall first and leave it negative. The
charge that is left over stands in a thin layer, the sheath, which is a few Debye lengths thick and
holds the rest of the electrons back. A sheath only forms if the ions enter it fast enough, which is
the Bohm criterion, and the current a sheath can pass is limited by the charge of the carriers
already in it, which is the Child-Langmuir law.

`plasma` has the Debye length that sets the thickness of the sheath, and the plasma frequency that
sets its time. This program says what happens across it.
"""

# The charge of an electron, Boltzmann's constant, and the permittivity of empty space.
_constants = use("constants")
_e, _k = _constants.elementary_charge, _constants.boltzmann
_eps = _constants.vacuum_permittivity

# The mass of the electron, and the Debye length for the thickness of a sheath.
_particles = use("particles")
_m_e = _particles.electron.mass
_isotopes = use("isotopes")
_plasma = use("plasma")

_BOHM = (
    "G Manfredi and F Valsaque, Plasma-wall transition and sheath formation, Le Vide 306 (2002) "
    "810-835, arXiv:2108.01889, §2; after D Bohm (1949) and K-U Riemann, Journal of Physics D 24, "
    "493 (1991), doi:10.1088/0022-3727/24/4/001"
)
_CHILD_LANGMUIR = (
    "Y Y Lau, Y Li and D P Chernin, On the Child-Langmuir law in one, two, and three dimensions, "
    "Physics of Plasmas 30, 093104 (2023), doi:10.1063/5.0169276, equation (1.1); after C D Child, "
    "Physical Review (Series I) 32, 492 (1911), doi:10.1103/PhysRevSeriesI.32.492"
)


def _need(unit, **values):
    """Refuse a value that is not a quantity in this unit, or one that is not above zero."""
    for name, value in values.items():
        wanted = quantity(f"1 {unit}").dimension
        if not isinstance(value, Quantity) or value.dimension != wanted:
            raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind")
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _above_zero(*values):
    """Whether every value is above zero. It never raises, so that a range can use it."""
    return all(isinstance(x, Quantity) and x > 0 * x for x in values)


def sound_speed(temperature, mass):
    """How fast a sound wave of ions runs: the root of the electron temperature over the ion mass.

    The ions are taken as cold, so they are carried by the pressure of the electrons alone. Warm
    ions add their own pressure and make this faster.
    """
    _need("K", temperature=temperature)
    _need("kg", mass=mass)
    return sqrt(_k * temperature / mass)


def _ions_meeting_a_wall(forms: bool, speed, temperature, mass):
    """The speed, the temperature and the mass are above zero."""
    return _above_zero(speed, temperature, mass)


@law(when=_ions_meeting_a_wall, source=_BOHM)
def sheath_forms(forms: bool, speed, temperature, mass):
    """A sheath stands in front of a wall exactly when the ions reach it at the sound speed.

    Slower ions spread out as the wall pulls them in, which leaves no charge over to hold the
    electrons back, so the potential cannot fall all the way to the wall (Bohm). Stated as mass
    times the square of the speed against the temperature in energy, which needs no root.

    This is the criterion for cold ions and electrons that follow Boltzmann's law, in a sheath
    thin enough that nothing collides inside it.
    """
    _need("m/s", speed=speed)
    _need("K", temperature=temperature)
    _need("kg", mass=mass)
    return forms == (mass * speed**2 >= _k * temperature)


def _a_gap_under_voltage(current_density, gap, voltage, mass):
    """The current, the gap, the voltage and the mass are above zero."""
    return _above_zero(current_density, gap, voltage, mass)


@law(when=_a_gap_under_voltage, source=_CHILD_LANGMUIR)
def space_charge_limit(current_density, gap, voltage, mass):
    """The most current a gap can pass is set by the charge of what is already crossing it.

    Carriers that have just left the wall are slow, so they pile up and hold the next ones back:
    the current rises as the voltage to the power of three halves, and falls as the square of the
    gap (Child and Langmuir). Stated squared, as 81 J^2 d^4 m = 32 eps0^2 e V^3, so that no power
    of three halves is needed.

    For one carrier, leaving a flat wall at rest, crossing a flat gap slower than light, in a
    steady state. A warm wall, a rough one, or a gap of any other shape passes more.
    """
    _need("A/m^2", current_density=current_density)
    _need("m", gap=gap)
    _need("V", voltage=voltage)
    _need("kg", mass=mass)
    return agrees(81 * current_density**2 * gap**4 * mass, 32 * _eps**2 * _e * voltage**3)


def space_charge_current(gap, voltage, mass=None):
    """The current density of `space_charge_limit`, for a carrier of this mass."""
    _need("m", gap=gap)
    _need("V", voltage=voltage)
    mass = _m_e if mass is None else mass
    _need("kg", mass=mass)
    return 4 * _eps / 9 * voltage * sqrt(2 * _e * voltage / mass) / gap**2


def floating_potential(temperature, mass):
    """How far below the plasma a wall that draws no current sits.

    The electrons reach it at their thermal speed and the ions at the sound speed; the wall charges
    up until the two currents match, which takes the logarithm of the mass ratio. Bounded, not
    exact, because of that logarithm.
    """
    _need("K", temperature=temperature)
    _need("kg", mass=mass)
    return -_k * temperature / (2 * _e) * log(mass / (2 * pi * _m_e))


def sheath_thickness(density, temperature, voltage, mass=None):
    """How thick a sheath that passes the Bohm current at this voltage is (the Child law sheath).

    The current that the ions bring, their charge times the sound speed, is also the most the
    sheath can pass, and the two together fix its thickness. A few Debye lengths at the
    temperature of the plasma, and more as the wall is driven further below it.
    """
    _need("m^-3", density=density)
    _need("K", temperature=temperature)
    _need("V", voltage=voltage)
    mass = _m_e if mass is None else mass
    _need("kg", mass=mass)

    # Setting the Child-Langmuir current equal to e n c_s and solving for the
    # gap: d^2 = (4 eps0 V / 9) sqrt(2 e V / m) / (e n c_s).
    brought = _e * density * sound_speed(temperature, mass)
    return sqrt(4 * _eps * voltage / 9 * sqrt(2 * _e * voltage / mass) / brought)


# Argon-40, the gas of most plasma etching. The nucleus table gives the mass of the whole atom,
# which an ion of it misses by one electron in seventy thousand.
_ARGON = _isotopes.isotope(Ar, 40).mass

# Three electronvolts, a usual electron temperature in such a plasma, as a temperature.
_THREE_VOLTS = 3 * quantity("1 V") * _e / _k


@theorem
def argon_ions_enter_a_sheath_at_a_few_kilometres_a_second():
    """At an electron temperature of 3 eV the sound speed of argon is 2.7 km/s.

    Ions that slow are turned back by the sheath, and the criterion fails for them.
    """
    speed = sound_speed(_THREE_VOLTS, _ARGON)
    return (
        abs(speed - quantity("2.7 km/s")) < quantity("50 m/s")
        and sheath_forms(False, speed / 2, _THREE_VOLTS, _ARGON)
        and sheath_forms(True, 2 * speed, _THREE_VOLTS, _ARGON)
    )


@theorem
def a_vacuum_diode_passes_a_couple_of_amps_a_square_metre_at_a_volt():
    """One volt across a millimetre of vacuum passes 2.334 A per square metre of electrons.

    The quoted constant of the law is 2.334e-6 A for a volt to the power three halves; across a
    millimetre that is the same number divided by the square of a millimetre.
    """
    passed = space_charge_current(quantity("1 mm"), quantity("1 V"))
    return abs(passed - quantity("2.334 A/m^2")) < quantity("0.001 A/m^2")


@theorem
def the_law_holds_at_the_current_it_allows_and_nowhere_above_it():
    """The squared law agrees with the current the formula gives, and refuses twice that."""
    gap, volts = quantity("1 mm"), quantity("100 V")
    passed = space_charge_current(gap, volts)
    return (
        space_charge_limit(passed, gap, volts, _m_e)
        and not space_charge_limit(2 * passed, gap, volts, _m_e)
        and not space_charge_limit.applies(passed, 0 * gap, volts, _m_e)
        and not sheath_forms.applies(True, quantity("0 m/s"), _THREE_VOLTS, _ARGON)
    )


@theorem
def a_sheath_is_a_handful_of_debye_lengths_thick():
    """At 1e16 per cubic metre and 3 eV, a wall 100 V below the plasma holds a sheath of 11 lengths.

    The Debye length of that plasma is 0.13 mm and the sheath that passes the ion current is
    1.4 mm, eleven times that. Such a wall sits 14 V below the plasma if it draws no current at
    all, and is driven further below it to pass one.
    """
    density = quantity("1e16 m^-3")
    thick = sheath_thickness(density, _THREE_VOLTS, quantity("100 V"), _ARGON)
    length = _plasma.debye_length(density, _THREE_VOLTS)
    floating = floating_potential(_THREE_VOLTS, _ARGON)
    return (
        abs(thick / length - 11) < exact("1/100")
        and abs(floating - quantity("-14 V")) < quantity("0.05 V")
        and thick > 5 * length
        and thick < 20 * length
    )
