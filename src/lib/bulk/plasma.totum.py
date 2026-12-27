"""Gas so hot that its atoms are torn apart, and what the freed charges do together.

Free electrons and ions shield each other's charge, swing together at one frequency, turn back
radio waves, drag a magnetic field along, and push on it. The swing is held against sheets of
electrons pulled back from their ions. Saha's equation says how hot a gas must be to ionize, and
Lawson's condition when a fusion plasma holds its own heat.
"""

from totum.numbers.units import middle

# The charge of an electron e, Boltzmann's k, and Planck's h; then the
# permittivity and the permeability of empty space, which set how strong
# electric and magnetic forces are.
_constants = use("constants")
_e, _k, _h = _constants.elementary_charge, _constants.boltzmann, _constants.planck
_eps, _mu = _constants.vacuum_permittivity, _constants.vacuum_permeability

# The masses of the electron and the proton.
_particles = use("particles")
_m_e, _m_p = _particles.electron.mass, _particles.proton.mass
_hydrogen, _isotopes = use("hydrogen"), use("isotopes")
_expansion, _calculus = use("expansion"), use("calculus")
_electromagnetism, _statistical = use("electromagnetism"), use("statistical_mechanics")
_waves = use("plasma_waves")

# Where the measured and quoted numbers below come from.
use("sources")
# Bosch-Hale fit of D-T reactivity, coefficients in Table 5 of UWFDM-1268
# (https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fdm1268.pdf), evaluated by hand at 28 keV


# The kinds of value that may stand for a number.
_NUMBER = (int, type(exact(1)), Quantity)
_PLAIN = pi.dimension  # the dimension of a number with no unit


def _in(unit, **values):
    """Refuse a value that is not a number, or not in `unit` or one of its kind. `None` as the
    unit asks for a plain number."""
    for name, x in values.items():
        # A plain number is a whole number or a fraction, or a quantity with no
        # unit.
        number = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
        if unit is None:
            fine = number or (isinstance(x, Quantity) and x.dimension == _PLAIN)
        else:
            fine = isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension
        if not fine:
            how = (
                "a plain number" if unit is None else f"a quantity in {unit} or a unit of its kind"
            )
            raise ChemError(f"the {name} must be {how}: it is {x!r}")


def _need(unit, **values):
    """Refuse a value of the wrong kind (see `_in`), or one that is not above zero."""
    _in(unit, **values)
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _above_zero(*values):
    """Whether every value is above zero. It never raises, so that a range can use it."""
    return all(x > 0 * x for x in values)


def debye_length(density, temperature):
    """The Debye length of the electrons alone, which counts the ions as standing still.

    This is the usual measure of a plasma (the number of electrons in its sphere). The ions shield
    too, if they have time to move: `shielding_length` has both.
    """
    _need("m^-3", density=density)
    _need("K", temperature=temperature)

    # Heat spreads the electrons out and a charge draws them in: the warmer and
    # thinner they are, the further the charge is felt.
    return sqrt(_eps * _k * temperature / (density * _e**2))


def shielding_length(density, electron_temperature, ion_temperature):
    """How far a charge is felt when the electrons and the ions, once charged and as many as the
    electrons, both settle in its field: 1 / L² = 1 / L_electrons² + 1 / L_ions².

    With ions as hot as the electrons it is the electron Debye length over the root of 2.
    """
    _need("m^-3", density=density)
    _need("K", electron_temperature=electron_temperature, ion_temperature=ion_temperature)
    return sqrt(_eps * _k / (density * _e**2 * (1 / electron_temperature + 1 / ion_temperature)))


def debye_number(density, temperature):
    """How many electrons are in a sphere with the Debye length as its radius."""
    return 4 * pi / 3 * density * debye_length(density, temperature) ** 3


def _many_in_the_sphere(potential, charge_, distance, density, temperature, ion_temperature):
    """The shielding sphere holds at least ten electrons, and an electron in the potential has
    less energy than k T."""
    if not _above_zero(density, temperature, ion_temperature, distance):
        return False
    reach = shielding_length(density, temperature, ion_temperature)

    # The colder of the two kinds sets how strong the potential may be.
    cold = min(middle(temperature), middle(ion_temperature))
    return middle(4 * pi / 3 * density * reach**3) >= 10 and abs(middle(potential)) * _e < _k * cold


@law(
    when=_many_in_the_sphere,
    source=(
        "Arovas, Thermodynamics and Statistical Mechanics, §6.5, Coulomb Systems - Plasmas and "
        "the Electron Gas"
    ),
)
def debye_shielding(potential, charge_, distance, density, temperature, ion_temperature):
    """A charge has the Coulomb potential times exp(-distance / L) in a plasma, where L is the
    `shielding_length` of its electrons and its ions (Debye and Hueckel).

    Approximate: the electrons and ions are laid out by the potential with Boltzmann's factors
    cut after the first term, which holds while an electron's energy in it is below k T, and a
    correction of the order of one over the electrons in the sphere is left out.
    """
    reach = shielding_length(density, temperature, ion_temperature)
    return agrees(potential, _constants.coulomb * charge_ / distance * exp(-distance / reach))


def plasma_frequency(density):
    """How many radians a second the electrons swing, when pulled back from the ions."""
    _need("m^-3", density=density)

    # The pull back grows with the density of charge, and a light electron
    # answers it quickly.
    return sqrt(density * _e**2 / (_eps * _m_e))


def _pull_back_a_slab(density):
    """Six sheets of electrons among ions that stay still are pulled back, let go, and followed.

    A sheet feels half the charge on its left less half that on its right, over the permittivity
    (Gauss). They start 2% to 12% of their spacing out. The quarter swing ends when their mean
    place crosses zero.
    """
    # Six sheets 1 mm apart, each with the charge of the electrons in a slab 1
    # mm thick.
    sheets, gap = 6, quantity("1 mm")
    length, charge = sheets * gap, _e * density * gap

    # Each sheet rests in the middle of its slab of ions, and starts moved out
    # from there.
    rest = [(2 * i + 1) * gap / 2 for i in range(sheets)]
    place = [r + gap * (1 + i) / 50 for i, r in enumerate(rest)]

    def pushes(place):
        """How fast each sheet speeds up, with the sheets at these places."""
        # The charge on each side of a sheet: the ions there, less the other
        # sheets there.
        left = [_e * density * x - charge * i for i, x in enumerate(place)]
        right = [
            _e * density * (length - x) - charge * (sheets - 1 - i) for i, x in enumerate(place)
        ]
        return [-_e * (a - b) / (2 * _eps) / _m_e for a, b in zip(left, right, strict=True)]

    # Start at rest, with 40 steps for each fiftieth of a gap that the first
    # sheet falls.
    speed, rate = [quantity("0 m/s")] * sheets, pushes(place)
    step, passed = sqrt(gap / 50 / abs(rate[0])) / 40, 0
    while True:
        # Leapfrog: half a kick, a move, the new pushes, and the other half
        # kick.
        speed = [v + a * step / 2 for v, a in zip(speed, rate, strict=True)]
        place = [x + v * step for x, v in zip(place, speed, strict=True)]
        rate = pushes(place)
        speed = [v + a * step / 2 for v, a in zip(speed, rate, strict=True)]
        passed += 1

        # A quarter swing ends when the sheets' mean place crosses the rest. The
        # last step is cut back to that moment, at the speed the sheets have.
        away = sum(x - r for x, r in zip(place, rest, strict=True)) / sheets
        if away < 0 * away:
            return 4 * (passed * step - away / (sum(speed) / sheets))


def _a_density(density):
    """The density is above zero."""
    return _above_zero(density)


@reduction(
    of=_pull_back_a_slab,
    when=_a_density,
    tried=[quantity("1e10 m^-3"), quantity("1e12 m^-3"), quantity("3e17 m^-3")],
    within=exact("1e-4"),
)
def plasma_period(density):
    """Electrons pulled back from the ions swing at the plasma frequency, whatever the size.

    Cold electrons: warm ones also carry the swing along as a wave, which this leaves out.

    The raw sum has 40 steps for each 1/50 of a gap of fall, in units of the swing itself, so
    its error does not depend on the density. Its bounds do not cover the steps: halving them
    moves the period by 2.0e-5, a fifth of `within`.
    """
    return 2 * pi / plasma_frequency(density)


def _a_wave_and_a_layer(reflected: bool, frequency, peak_density):
    """The frequency and the peak density are above zero."""
    return frequency > 0 * frequency and peak_density > 0 * peak_density


@law(
    when=_a_wave_and_a_layer,
    source="Wikipedia, Plasma oscillation, https://en.wikipedia.org/wiki/Plasma_oscillation",
)
def radio_reflection(reflected: bool, frequency, peak_density):
    """A wave sent up is turned back exactly when its frequency is below the plasma frequency.

    Approximate: it leaves out the Earth's field and collisions, which absorb waves.
    """
    _need("Hz", frequency=frequency)
    return reflected == (2 * pi * frequency < plasma_frequency(peak_density))


def thermal_density(temperature):
    """The density at which one electron fits in the room that heat gives it (de Broglie)."""
    _need("K", temperature=temperature)
    return _statistical.places(_m_e, temperature)


ionization_energy = -_hydrogen.energy(1, _isotopes.isotope(H, 1))
"""What it takes to pull the electron off a hydrogen atom, which is 13.6 eV."""
# A free electron has 2 states, a proton 1, and the atom in its ground state 2 (the electron's).
_WEIGHT = 2 * 1 / len(_hydrogen.states(1))


def saha_share(density, temperature, weight=_WEIGHT):
    """The share of hydrogen that is ionized, for `density` atoms and ions together per volume.

    `weight` is the states of a free electron and an ion over those of the atom, which is 1.
    """
    _need("m^-3", density=density)
    _need("K", temperature=temperature)
    _need(None, weight=weight)

    # Saha asks that the share x obey x^2 / (1 - x) = ratio. This is its root
    # between 0 and 1.
    ratio = _statistical.parted(_m_e, ionization_energy, temperature, weight) / density
    return 2 / (sqrt(1 + 4 / ratio) + 1)


def _enough_free_electrons(share, density, temperature):
    """The Debye sphere of the freed electrons holds at least ten of them."""
    if not (_above_zero(share, density, temperature) and middle(share) < 1):
        return False
    return middle(debye_number(share * density, temperature)) >= 10


@law(
    when=_enough_free_electrons,
    source="Saha, Phil. Mag. 40, 472 (1920), doi:10.1080/14786441008636148",
)
def saha_equation(share, density, temperature):
    """Electrons times ions over atoms is thermal density times exp(-energy / k T) (Saha).

    Approximate: it holds in equilibrium, which a gas that cools quickly does not reach.
    """
    # Electrons and ions each number share times density, and atoms the rest.
    ratio = share * share * density / (1 - share)
    return agrees(ratio, _statistical.parted(_m_e, ionization_energy, temperature))


# The share of the gas at the surface of the Sun that is ionized.
_SUN_IONIZED = measured("3(1)e-2", "wikipedia-sun")
_BARYONS = _expansion.baryon_density_parameter  # Omega_b h^2, where h is the Hubble rate over 100.

_HELIUM_SHARE = _expansion.primordial_helium_fraction

# The density that makes space flat, for a Hubble rate of 100 km/s per
# megaparsec. Times Omega_b h^2, it gives the density of ordinary matter today.
_FLAT_AT_UNIT_H = _expansion.critical_density(quantity("100 km/s") / _expansion.megaparsec)


# The middle value of Omega_b h^2, for sums that carry no error.
_BARYONS_MIDDLE = _BARYONS.value


def early_hydrogen_density(temperature, baryons=_BARYONS_MIDDLE):
    """Hydrogen per volume when the background glow had this temperature (helium is neutral).

    Today's baryons (`baryons` is their share times h squared) thin out as the cube of the size.
    """
    _need("K", temperature=temperature)
    _need(None, baryons=baryons)

    # Hydrogen atoms per volume today: the baryons' mass, less helium's share,
    # over one atom.
    today = (1 - _HELIUM_SHARE) * baryons * _FLAT_AT_UNIT_H / (_m_p + _m_e)

    # The glow cools as space grows, so space was smaller by the ratio of the
    # temperatures.
    return today * (temperature / _expansion.background_temperature) ** 3


def half_ionized_temperature(density_at):
    """The temperature at which Saha leaves half the hydrogen ionized, found by halving 2000-6000 K.

    `density_at(T)` is the hydrogen per volume then. Shares are taken at their middle values, so
    the answer has the error of the halving only (0.008 K), and not that of the density. If the
    share is already above a half at 2000 K, or still below it at 6000 K, there is no answer
    in the bracket and it is refused.
    """
    low, high = quantity("2000 K"), quantity("6000 K")

    def ionized(t):
        """Whether hydrogen at this temperature is at least half ionized."""
        return middle(saha_share(density_at(t), t)) >= exact("1/2")

    if ionized(low):
        raise ChemError(
            f"hydrogen is already half ionized at {low}, the low end of the search (2000-6000 K): "
            "the density is too low for an answer in it"
        )
    if not ionized(high):
        raise ChemError(
            f"hydrogen is still under half ionized at {high}, the high end of the search "
            "(2000-6000 K): the density is too high for an answer in it"
        )

    # Halve the bracket 18 times: 4000 K over 2^18 is 0.015 K, so the middle is
    # within 0.008 K.
    for _ in range(18):
        half = (low + high) / 2
        if ionized(half):
            high = half
        else:
            low = half

    # The middle of the last bracket, with half its width as the bound.
    return (low + high) / 2 + (high - low) / 2 * Quantity.bounded(exact(0), (0,) * 7, exact(1))


def magnetic_pressure(field):
    """The push of a magnetic field, which is also its energy per volume. The sign is no matter."""
    _in("T", field=field)
    return field**2 / (2 * _mu)


def alfven_speed(field, mass_density):
    """How fast a kink travels along a field line that is loaded with matter (Alfven)."""
    return _waves.alfven_speed(field, mass_density)


def _field_does_not_slip(before, after, reynolds):
    """The field takes 100 times longer to seep through the matter than the matter to move."""
    # Refuse anything that is not a pair of a field and a density, before
    # judging the range.
    for name, case in (("before", before), ("after", after)):
        if not isinstance(case, tuple | list) or len(case) != 2:
            raise ChemError(f"the {name} must be a pair of the field and the density: {case!r}")
        _in("T", field=case[0])
        _in("kg m^-3", density=case[1])
    _in(None, reynolds=reynolds)
    return _above_zero(before[1], after[1]) and middle(reynolds) >= 100


@law(
    when=_field_does_not_slip,
    source="Alfven, Nature 150, 405 (1942), doi:10.1038/150405d0",
)
def frozen_in_field(before, after, reynolds):
    """Matter squeezed across a field carries it along: the field over the density stays put.

    A case is a pair of the field and the density. Approximate: the field seeps through by 1 part
    in `reynolds`, which is mu times the conductivity, speed, and length, so by 1% at the edge of
    the range.
    """
    (field_a, density_a), (field_b, density_b) = before, after
    return agrees(field_a / density_a, field_b / density_b)


def alpha_energy():
    """The energy of the helium nucleus from deuterium and tritium; it shares with the neutron."""
    deuteron, triton = _isotopes.isotope(H, 2).mass, _isotopes.isotope(H, 3).mass
    helium, neutron = _isotopes.isotope(He, 4).mass, _particles.neutron.mass

    # The mass lost when deuterium and tritium fuse, as energy: E = mc^2.
    freed = (deuteron + triton - helium - neutron) * _constants.speed_of_light**2

    # Both leave with equal and opposite momentum, so the lighter neutron takes
    # the larger share.
    return freed * neutron / (neutron + helium)


def ignition_product(temperature, reactivity):
    """The n tau that a deuterium-tritium plasma needs to ignite; `temperature` is an energy.

    Reactions come at n^2 / 4 times `reactivity`, each warming the plasma by the helium nucleus.
    The heat held, 3 n T, leaves in the confinement time.
    """
    _need("J", temperature=temperature)
    _need("m^3 s^-1", reactivity=reactivity)
    return 12 * temperature / (reactivity * alpha_energy())


# Wurzel and Hsu (arXiv 2105.10954): the power lost to bremsstrahlung is C_B n_e² sqrt(T / keV),
# with C_B = 5.34e-37 W m³ for a plasma of hydrogen isotopes. It is a constant worked out from
# theory, which they quote, and not a measurement.
_BREMSSTRAHLUNG = quantity("5.34e-37 W m^3")


def bremsstrahlung_share(temperature, reactivity):
    """The light that electrons give off, over the heat that the helium nuclei bring.

    Both come with n² (n electrons and n deuterium and tritium nuclei together): the light as
    C_B n² sqrt(T / keV), the heat as n² / 4 times the reactivity and the helium energy.
    """
    _need("J", temperature=temperature)
    _need("m^3 s^-1", reactivity=reactivity)

    # The light per n^2, against the heat per n^2, which is a quarter of
    # reactivity times energy.
    light = 4 * _BREMSSTRAHLUNG * sqrt(temperature / quantity("1 keV"))
    return light / (reactivity * alpha_energy())


def _little_light_and_a_table(ignites, density, temperature, confinement, reactivity):
    """Bremsstrahlung is under a fifth of the helium heat, and the temperature is at most 100 keV,
    where the table of reactivities ends."""
    if not _above_zero(density, temperature, confinement, reactivity):
        return False

    # Judged at the middle values, so that a wide bound cannot leave the answer
    # open.
    light = middle(bremsstrahlung_share(temperature, reactivity))
    return light <= exact("1/5") and middle(temperature) <= quantity("100 keV")


@law(
    when=_little_light_and_a_table,
    source="Lawson, Proc. Phys. Soc. B 70, 6 (1957), doi:10.1088/0370-1301/70/1/303",
)
def lawson_criterion(ignites: bool, density, temperature, confinement, reactivity):
    """A deuterium-tritium plasma ignites exactly when n T tau is at least 12 T^2 / (<sigma v> E).

    E is the energy of the helium nucleus. Approximate: light given off by the electrons is left
    out. Heat that leaves as light too makes the product needed larger by 1 / (1 - share), so in
    the range, where the share is under a fifth, the answer is at most 25% too low. Ions and
    electrons are taken to have one temperature.
    """
    # The triple product n T tau that ignition needs at this temperature.
    needed = ignition_product(temperature, reactivity) * temperature
    return ignites == (density * temperature * confinement >= needed)


# JET deuterium-tritium discharge with the most fusion power, pulse 42976 at 13.13 s (Table II).
# The toroidal field is a setting of the magnet current that the paper quotes, and not a
# measurement of the plasma, so it is a plain quantity.
_JET_FIELD = quantity("3.6 T")

# Table II gives no uncertainty for these two: one unit in the last digit.
_JET_ELECTRONS = measured("4.1(1)e19 m^-3", "keilhacker-jet-p9836")
_JET_ELECTRON_TEMPERATURE = measured("14(1) keV", "keilhacker-jet-p9836")

# The fuel at the centre, deuterium and tritium nuclei per volume, and the ions'
# temperature.
_JET_FUEL = measured("3.3(3)e19 m^-3", "keilhacker-jet-p9836")
_JET_ION_TEMPERATURE = measured("28(2) keV", "keilhacker-jet-p9836")

# The text gives the energy confinement time without an error, so one unit in its last digit.
_JET_CONFINEMENT = measured("0.94(1) s", "keilhacker-jet-p9836")

# The fuel density, times the ion temperature, times the confinement time, as
# the paper gives it.
_JET_TRIPLE_PRODUCT = measured(
    "8.7(17)e20 keV s m^-3", "keilhacker-jet-p9836"
)  # The paper says +-20%.


@theorem
def a_charge_is_shielded_within_an_eighth_of_a_millimetre_at_the_centre_of_jet():
    """4.1e19 electrons per cubic metre at 14 keV, with ions at 28 keV (JET's centre): the
    electrons alone would shield within 0.137 mm, and the ions bring it to 0.112 mm. These are the
    lengths at the middle values: the measured density and temperature, to one unit in their last
    digit, move them by about 4%.

    Poisson with Boltzmann's electrons and ions gives u'' = u (1 / L_e² + 1 / L_i²) for u = r times
    the potential, written out below without `shielding_length`: a cut-off Coulomb potential obeys
    it, a bare one not. A strong potential and 1e28 at 1000 K are refused.
    """
    # The law's range asks whether a sphere holds ten electrons, which bounds this wide cannot
    # settle: it is tried at the middle values, which are an estimate of the same size as the law.
    density, hot = middle(_JET_ELECTRONS), middle(_JET_ELECTRON_TEMPERATURE)
    temperature, ions = hot / _k, 2 * hot / _k
    each = density * _e**2 / _eps / _k  # n e² / (eps k), over a temperature
    inverse_square = each / temperature + each / ions

    # Three shielding lengths from one electron's charge, the potential is e^-3
    # of the bare one.
    reach = shielding_length(density, temperature, ions)
    far, k_e = 3 * reach, _constants.coulomb * _e
    shielded = k_e / far * exp(-3)

    def cloud(r):
        """The distance times the shielded potential.

        It dies away as exp(-r / L).
        """
        return k_e * _calculus.exponential(-r * sqrt(inverse_square))

    def bare(r):
        """The distance times the bare potential of Coulomb.

        It is the same at every distance.
        """
        return k_e * (r / r)

    return (
        quantity("0.137 mm") < debye_length(density, temperature) < quantity("0.138 mm")
        and quantity("0.112 mm") < reach < quantity("0.113 mm")
        and agrees(
            shielding_length(quantity("1e19 m^-3"), quantity("1e7 K"), quantity("1e7 K")) * sqrt(2),
            debye_length(quantity("1e19 m^-3"), quantity("1e7 K")),
        )
        # The shielded potential fits; twenty times it, or ions a million times
        # hotter, do not.
        and debye_shielding(shielded, _e, far, density, temperature, ions)
        and not debye_shielding(shielded * 20, _e, far, density, temperature, ions)
        and not debye_shielding(shielded, _e, far, density, temperature, 1000000 * ions)
        # Poisson's equation, u'' = u / L^2, holds for the shielded potential
        # and not the bare one.
        and agrees(_calculus.slope(cloud, far, 2), cloud(far) * inverse_square)
        and not agrees(_calculus.slope(bare, far, 2), bare(far) * inverse_square)
        and not debye_shielding.applies(
            quantity("1 V"),
            _e,
            quantity("1 nm"),
            quantity("1e28 m^-3"),
            quantity("1000 K"),
            quantity("1000 K"),
        )
        and not debye_shielding.applies(quantity("100 kV"), _e, far, density, temperature, ions)
    )


@theorem
def electrons_swing_56_kilorad_per_second_for_each_root_of_a_million_per_cubic_metre():
    """NRL has omega = 5.64e4 sqrt(n) per second, n in cm^-3 (Wikipedia, Plasma parameters),
    from the formula. The slab gives its period within 0.01%."""
    published, density = quantity("5.64e4 s^-1"), quantity("1e12 m^-3")

    # The frequency for one electron per cubic centimetre, then the slab against
    # the formula.
    return abs(plasma_frequency(quantity("1 cm^-3")) - published) < published / 1000 and abs(
        plasma_period.raw(density) / plasma_period(density) - 1
    ) < exact("1e-4")


@theorem
def waves_below_nine_megahertz_cannot_pass_a_layer_of_a_million_million_electrons():
    """The F2 peak has several million electrons per cubic centimetre (Wikipedia, Ionosphere):
    an edge from 9 to 28 MHz, in the 2 to 30 MHz that skywaves carry. Typical, not measured.
    Forgetting the 2 pi would put it at 56 MHz."""
    # A layer of a million and of ten million electrons per cubic centimetre,
    # and the frequencies below which each turns waves back.
    low, high = quantity("1e12 m^-3"), quantity("1e13 m^-3")
    edge, top = plasma_frequency(low) / (2 * pi), plasma_frequency(high) / (2 * pi)
    return (
        quantity("8.9 MHz") < edge < quantity("9 MHz")
        and quantity("2 MHz") < edge < top < quantity("30 MHz")
        # A 5 MHz wave comes back down, and a 15 MHz wave goes through.
        and radio_reflection(True, quantity("5 MHz"), low)
        and radio_reflection(False, quantity("15 MHz"), low)
        and not radio_reflection(True, quantity("15 MHz"), low)
    )


@theorem
def hydrogen_is_a_quarter_ionized_at_20000_kelvin_and_a_ten_thousandth_in_the_sun():
    """Wikipedia (Saha ionization equation) has 0.35 for 2.69e25 atoms per cubic metre, having set
    the atom's weight equal to the ion's "as a simple example" (g0 = g1). Its equation has a 2 for
    the electron's spin, so that doubles the right side: the atom has two ground states
    (`hydrogen`), and one electron over those two gives a factor of 1, which makes 0.26. That 0.35
    is a number worked out from their assumption, and not a measurement: it only shows that this
    program does the same sum with that weight. The 0.26 has no published number to meet. The
    Debye sphere holds 1.3 electrons: refused.

    The Sun's surface, 5777 K and about 1e23 particles per cubic metre (Wikipedia, Sun), has 1.2e-4
    from this equation, to a factor of 2 since the density is rough. Wikipedia says that about 3%
    of the photosphere is ionised: 250 times more, so that its free electrons come from elements
    that ionize more easily than hydrogen, which Saha for hydrogen alone leaves out.

    An electron at 298 K has a thermal wavelength of 4.3179 nm (Wikipedia, Thermal de Broglie
    wavelength, a number worked out from the formula): the factor of 2 pi is right. The Boltzmann
    factor is that of `statistical_mechanics`.
    """
    # Wikipedia's example, and the surface of the Sun.
    density, hot = quantity("2.69e25 m^-3"), quantity("20000 K")
    surface, sun = quantity("1e23 m^-3"), quantity("5777 K")
    share, sun_share = saha_share(density, hot), saha_share(surface, sun)
    return (
        exact("0.345") < saha_share(density, hot, 2) < exact("0.355")
        and exact("0.26") < share < exact("0.27")
        and not saha_equation.applies(share, density, hot)
        # The Sun's share, to a factor of 2, and far below the 3% that other
        # elements give.
        and exact("6e-5") < sun_share < exact("2.4e-4")
        and sun_share * 100 < middle(_SUN_IONIZED)
        and saha_equation(sun_share, surface, sun)
        and not saha_equation(sun_share * 10, surface, sun)
        # The thermal wavelength of an electron at 298 K, and the Boltzmann
        # factor.
        and abs(thermal_density(quantity("298 K")) * quantity("4.3179 nm") ** 3 - 1)
        < exact("0.001")
        and agrees(
            _statistical.boltzmann_ratio(ionization_energy, hot),
            exp(-ionization_energy / (_k * hot)),
        )
    )


@theorem
def saha_is_half_ionized_at_3700_kelvin_but_last_scattering_is_not_that_moment():
    """Saha gives hydrogen half ionized at 3734 K (redshift 1369; Planck's baryons at 3 sigma move
    it by 0.05% each way, 0.099% from end to end). A published Saha calculation has 0.321 eV, or
    3725 K (Tsallis, arXiv 2201.07922, the ordinary case): the two are worked out from the same
    equation, so this checks the sum.

    Light last scattered at a redshift of 1089.92 +- 0.25 (Planck), or 2973 K. That is when the
    chance for a photon to scatter again falls to one, which is not when the gas is half ionized,
    so the two temperatures are not set against each other. At 2973 K Saha leaves 0.4% ionized.
    The true share there is 13%, which `first_atoms` works out from how fast atoms can form: the
    gas stays ionized longer than Saha says because it cannot keep up as it cools.
    """
    # The half-ionized temperature with Planck's baryons at the middle and at
    # each end.
    middle_, spread = _BARYONS.value, _BARYONS.error
    low = half_ionized_temperature(lambda t: early_hydrogen_density(t, middle_ - spread))
    saha = half_ionized_temperature(early_hydrogen_density)
    high = half_ionized_temperature(lambda t: early_hydrogen_density(t, middle_ + spread))

    # The glow's temperature when light last scattered: today's, times 1 + the
    # redshift. Then the share that Saha leaves ionized at that temperature.
    last = _expansion.background_temperature * (1 + _expansion.last_scattering)
    there = saha_share(early_hydrogen_density(middle(last)), middle(last))
    return (
        quantity("3700 K") < saha < quantity("3770 K")
        and abs(saha / (quantity("0.321 eV") / _k) - 1) < exact("0.005")
        and low < saha < high
        and (high - low) / saha < exact("0.001")
        and quantity("2960 K") < last < quantity("2990 K")
        and exact("0.003") < there < exact("0.005")
    )


@theorem
def the_middle_of_jet_holds_a_few_percent_of_the_pressure_of_its_field():
    """3.6 T pushes like 51 atmospheres, as `electromagnetism` has for its energy. The electrons
    and fuel ions at JET's centre (impurities left out) give a beta of 4.6%."""
    push = magnetic_pressure(_JET_FIELD)

    # A gas presses with its number per volume times its temperature, here given
    # as an energy.
    pressure = _JET_ELECTRONS * _JET_ELECTRON_TEMPERATURE + _JET_FUEL * _JET_ION_TEMPERATURE
    return (
        50 * quantity("1 atm") < push < 52 * quantity("1 atm")
        and agrees(push, _electromagnetism.energy_density(quantity("0 V/m"), _JET_FIELD))
        and exact("0.02") < pressure / push < exact("0.08")
    )


@theorem
def a_kink_in_galinstan_at_13_tesla_runs_at_145_metres_a_second():
    """Alboussiere and others (arXiv 1106.4727): galinstan, 6370 kg/m^3, 3.35e6 per ohm metre.

    They give 144.5 m/s and a Lundquist number of 61.2 (which fits 145.3), and saw signals at
    the time of flight, with no number: not a measurement. At 61 the waves died away: refused.
    """
    field, density = quantity("13 T"), quantity("6370 kg m^-3")
    speed = alfven_speed(field, density)

    # The magnetic Reynolds number, mu times conductivity, speed, and length,
    # over 10 cm.
    reynolds = _mu * quantity("3.35e6 ohm^-1 m^-1") * speed * quantity("10 cm")

    # A field that doubles with the density stays frozen in, and one that stays
    # put does not.
    before, after = (quantity("1 T"), quantity("1 g/cm^3")), (quantity("2 T"), quantity("2 g/cm^3"))
    return (
        abs(speed - quantity("145 m/s")) < quantity("1 m/s")
        and abs(speed / quantity("144.5 m/s") - 1) < exact("0.01")
        and abs(reynolds - exact("61.2")) < exact("0.2")
        and agrees(speed**2, 2 * magnetic_pressure(field) / density)
        and frozen_in_field(before, after, exact("1e8"))
        and not frozen_in_field(before, (before[0], after[1]), exact("1e8"))
        and not frozen_in_field.applies(before, after, reynolds)
    )


@theorem
def jet_made_less_than_a_third_of_what_ignition_needs():
    """NRL Plasma Formulary (in UWFDM-1268, evaluated data and not our measurement, with no
    uncertainty given): 1.1e-16 and 4.2e-16 cm^3/s at 10 and 20 keV give 3.08e21 and 3.23e21
    keV s/m^3. Wikipedia (Lawson criterion) has 3e21 at 14 keV, worked out from the same formula
    with a fit of the reactivity: that checks the sum, and not nature.

    Wurzel and Hsu (arXiv 2105.10954) work out that below 4.3 keV bremsstrahlung outweighs the
    helium heat in D-T whatever the density: the table has a share above 1 at 2 keV and below 1
    at 5 keV, as it must. At 10 keV the share is 0.11, and at 5 keV 0.65, outside the range.

    JET's pulse 42976 had 8.7e20 (the paper, with a confinement time of 0.94 s that allows for
    the plasma still heating up; Wurzel and Hsu's Table VI gives 4.7e20 for it, with 0.51 s). At
    28 keV the NRL table has no row: its 20 keV row is 4.2e-22 m^3/s and its 50 keV row 8.7e-22,
    the larger being generous to JET. The Bosch and Hale fit (the coefficients of Table 5 in the
    same report, with three digits) gives 6.3e-22 at 28 keV, which is used; at 20 keV it gives
    4.3e-22 against NRL's 4.2e-22. The need is then 4.2e21 and JET reached a fifth of it; with the
    generous 8.7e-22 it is 3.0e21 and JET reached under a third. Its electrons
    were at half the ion temperature, which the one-temperature sum does not allow for.
    """
    unit = quantity("1 keV s m^-3")
    generous = quantity("8.7e-22 m^3/s")

    # The fit evaluated at 28 keV is 6.28e-22. The coefficients have 3 digits and the report gives
    # no error, so one unit in the last digit of the result is assumed.
    reactivity = middle(measured("6.3(1)e-22 m^3/s", "bosch-hale"))

    # JET's pulse, at its middle values.
    density, temperature = middle(_JET_FUEL), middle(_JET_ION_TEMPERATURE)
    time = middle(_JET_CONFINEMENT)

    def table(text):  # one unit in the last digit, which the table does not give
        """A reactivity read from the NRL table, at its middle value."""
        return middle(measured(text, "nrl-plasma-formulary"))

    # What ignition needs at 10 and at 20 keV, by the table.
    needs = [
        ignition_product(quantity(t), table(r)) * quantity(t)
        for t, r in (("10 keV", "1.1(1)e-16 cm^3/s"), ("20 keV", "4.2(1)e-16 cm^3/s"))
    ]

    # What it needs at JET's 28 keV, by the fit, and by the generous 50 keV row.
    needed = ignition_product(temperature, reactivity) * temperature
    least = ignition_product(temperature, generous) * temperature

    # The light lost, as a share of the helium heat, at 2, 5, and 10 keV.
    shares = [
        bremsstrahlung_share(quantity(t), table(r))
        for t, r in (
            ("2 keV", "2.6(1)e-19 cm^3/s"),
            ("5 keV", "1.3(1)e-17 cm^3/s"),
            ("10 keV", "1.1(1)e-16 cm^3/s"),
        )
    ]
    five, ten = quantity("5 keV"), quantity("10 keV")
    return (
        all(abs(x / (exact("3e21") * unit) - 1) < exact("0.1") for x in needs)
        and quantity("3.53 MeV") < alpha_energy() < quantity("3.55 MeV")
        and shares[0] > 1 > shares[1]
        and exact("0.10") < shares[2] < exact("0.12")
        and exact("3e21") * unit < least < needed
        # JET reached under half even of the least, and under a quarter by the
        # fit.
        and least / 2 > _JET_TRIPLE_PRODUCT
        and middle(_JET_TRIPLE_PRODUCT) / needed < exact("1/4")
        and needed / 3 > quantity("4.7e20") * unit
        # JET did not ignite; a plasma of 1e20 at 10 keV held for 5 s would.
        and lawson_criterion(False, density, temperature, time, reactivity)
        and not lawson_criterion(True, density, temperature, time, reactivity)
        and lawson_criterion(
            True, quantity("1e20 m^-3"), ten, quantity("5 s"), table("1.1(1)e-16 cm^3/s")
        )
        and not lawson_criterion.applies(
            True, quantity("1e20 m^-3"), five, quantity("5 s"), table("1.3(1)e-17 cm^3/s")
        )
        and not lawson_criterion.applies(
            True, density, quantity("150 keV"), time, quantity("8.5e-22 m^3/s")
        )
    )


@theorem
def a_density_or_temperature_that_is_not_above_zero_is_outside_every_range():
    """The ranges are False, and do not raise, for a density or a temperature of zero or below, a
    reactivity of zero, and a share of the atoms that is not between 0 and 1."""
    density, hot, ions = quantity("1e19 m^-3"), quantity("1e8 K"), quantity("2e8 K")

    # One electron's charge, 1 mm away.
    first = (_e, quantity("1 mm"))
    return (
        plasma_period.applies(density)
        and not plasma_period.applies(-density)
        and not plasma_period.applies(0 * density)
        and not debye_shielding.applies(quantity("1 V"), first[0], first[1], 0 * density, hot, ions)
        and not debye_shielding.applies(quantity("1 V"), first[0], -first[1], density, hot, ions)
        and not saha_equation.applies(exact("1/2"), -density, hot)
        and not saha_equation.applies(exact(1), density, hot)
        and not saha_equation.applies(0, density, hot)
        and not frozen_in_field.applies(
            (quantity("1 T"), quantity("1 g/cm^3")),
            (quantity("2 T"), 0 * quantity("1 g/cm^3")),
            1000,
        )
        and not lawson_criterion.applies(
            True, density, hot * 0, quantity("1 s"), quantity("1e-22 m^3/s")
        )
        and not lawson_criterion.applies(
            True, density, quantity("10 keV"), quantity("1 s"), 0 * quantity("1 m^3/s")
        )
    )


@theorem
def a_radio_wave_has_a_frequency_and_a_layer_has_electrons():
    """A wave of no frequency and a layer with no electrons are refused, not found to reflect."""
    layer = quantity("1e11 m^-3")
    return radio_reflection.applies(True, quantity("5 MHz"), layer) and not any(
        (
            radio_reflection.applies(True, quantity("0 Hz"), layer),
            radio_reflection.applies(True, quantity("5 MHz"), 0 * layer),
        )
    )


# Three numbers that say where a plasma stops behaving as one expects: which of
# the gas and the field is in charge, when the field pulls electrons clean out
# of the thermal crowd, and how dense a plasma may be before light of a given
# colour can no longer get in.
_FORMULARY = (
    "J. D. Huba, NRL Plasma Formulary (2013), Fundamental Plasma Parameters and Lasers, "
    "https://library.psfc.mit.edu/catalog/online_pubs/NRL_FORMULARY_13.pdf"
)
_CONNOR = (
    "Connor and Hastie, Nucl. Fusion 15, 415 (1975), doi:10.1088/0029-5515/15/3/007, the critical "
    "field for runaway electrons, as written in Hoppe et al., arXiv:2101.02740, equation (1)"
)


def plasma_beta(pressure, field):
    """The thermal push over the magnetic one, p/(B^2/2 mu_0).

    Below 1 the field is in charge and the gas moves along the field lines it is given; above 1 the
    gas carries the field about with it instead.
    """
    _in("Pa", pressure=pressure)
    _in("T", field=field)
    return pressure / magnetic_pressure(field)


def _a_gas_in_a_field(led, pressure, field):
    """The pressure is above zero and the field is not zero, so the ratio means something."""
    return pressure > 0 * pressure and field != 0 * field


@law(when=_a_gas_in_a_field, source=_FORMULARY)
def the_field_leads_below_a_beta_of_one(led: bool, pressure, field):
    """A magnetized plasma is led by its field exactly while its thermal pressure is under the
    magnetic one, that is while beta is below 1.

    A field of zero leads nothing, and a gas of no pressure is not a gas, so both are refused. The
    ratio is the formulary's thermal-to-magnetic energy ratio; in a tokamak it is a few per cent,
    in the solar wind about 1, and in a laser-driven plasma far above.
    """
    return led == (plasma_beta(pressure, field) < 1)


def connor_hastie_field(density, coulomb_log):
    """The field above which a relativistic electron can never be caught by friction:
    n e^3 ln(Lambda)/(4 pi eps_0^2 m c^2).

    Runaways appear well below the Dreicer field, at this one, because an electron that is already
    fast feels a friction that falls with its speed.
    """
    _in("m^-3", density=density)
    _in(None, coulomb_log=coulomb_log)
    return density * _e**3 * coulomb_log / (4 * pi * _eps**2 * _m_e * _constants.speed_of_light**2)


def dreicer_field(density, coulomb_log, temperature):
    """The field at which even a thermal electron runs away: n e^3 ln(Lambda)/(4 pi eps_0^2 k T).

    It is the critical field times m c^2/(k T), so in a hot plasma it is the larger by the ratio of
    the electron's rest energy to its thermal energy: tens to thousands of times.
    """
    _in("K", temperature=temperature)
    return (
        connor_hastie_field(density, coulomb_log)
        * _m_e
        * _constants.speed_of_light**2
        / (_k * temperature)
    )


def _a_field_in_a_plasma(running, field, density, coulomb_log):
    """The field, the density and the Coulomb logarithm are above zero."""
    return field > 0 * field and density > 0 * density and middle(coulomb_log) > 0


@law(when=_a_field_in_a_plasma, source=_CONNOR)
def electrons_run_away_above_the_critical_field(running: bool, field, density, coulomb_log):
    """Electrons run away exactly when the field along them is above n e^3 ln(Lambda)/(4 pi eps_0^2
    m c^2), the field at which friction can no longer catch an electron going at nearly light.

    A field, a density or a Coulomb logarithm of zero is refused: with no field nothing accelerates,
    with no electrons there is nothing to run, and the logarithm counts the collisions that do the
    catching.
    """
    return running == (field > connor_hastie_field(density, coulomb_log))


def critical_density(wavelength):
    """eps_0 m omega^2/e^2 for light of that wavelength: the density at which the plasma swings as
    fast as the light does, and above which the light cannot get in.

    This is `plasma_frequency` read backwards. Laser-plasma work quotes densities as fractions of
    it: under it the plasma is underdense and the light goes through, over it overdense and the
    light turns back at the surface.
    """
    _in("m", wavelength=wavelength)
    angular = 2 * pi * _constants.speed_of_light / wavelength
    return _eps * _m_e * angular**2 / _e**2


def _light_meeting_a_plasma(stopped, density, wavelength):
    """The density and the wavelength are above zero."""
    return density > 0 * density and wavelength > 0 * wavelength


@law(when=_light_meeting_a_plasma, source=_FORMULARY)
def light_stops_above_the_critical_density(stopped: bool, density, wavelength):
    """Light of a given wavelength gets into a plasma exactly while the electron density is below
    eps_0 m omega^2/e^2, and is turned back above it.

    The same statement as `radio_reflection`, read as a density rather than a frequency, which is
    the form laser-plasma work uses. Light of no wavelength and a plasma of no electrons are
    refused.
    """
    return stopped == (density > critical_density(wavelength))


@theorem
def the_formularys_beta_coefficient_follows_from_the_constants():
    """The formulary writes beta as 4.03e-11 n T/B^2 for electrons a cubic centimetre, electronvolts
    and gauss. One electron a cubic centimetre at one electronvolt in one gauss gives just that.

    A tokamak at 1e20 electrons a cubic metre and 10 keV in 5 tesla has a beta of 1.6%, so the field
    is firmly in charge; the same gas in a hundredth of a tesla would carry the field with it.
    """
    one = plasma_beta(quantity("1 cm^-3") * _k * quantity("1 eV") / _k, quantity("1e-4 T"))
    tokamak = plasma_beta(quantity("1e20 m^-3") * _k * quantity("10 keV") / _k, quantity("5 T"))
    weak = plasma_beta(quantity("1e20 m^-3") * _k * quantity("10 keV") / _k, quantity("0.01 T"))
    return (
        abs(one - exact("4.03e-11")) < exact("0.02e-11")
        and abs(tokamak - exact("0.016")) < exact("0.001")
        and the_field_leads_below_a_beta_of_one(
            True, quantity("1e20 m^-3") * _k * quantity("10 keV") / _k, quantity("5 T")
        )
        and the_field_leads_below_a_beta_of_one(
            False, quantity("1e20 m^-3") * _k * quantity("10 keV") / _k, quantity("0.01 T")
        )
        and weak > 1
    )


@theorem
def a_micron_laser_is_stopped_by_a_thousand_million_million_million_electrons():
    """The formulary's critical density, 1.1e21 per cubic centimetre for light of a micron, comes
    out of eps_0 m omega^2/e^2, and it follows the inverse square of the wavelength: ten times the
    wavelength, a hundredth of the density.

    So a solid-density plasma, some 1e23 electrons a cubic centimetre, is overdense to any laser,
    and a gas jet at a tenth of the critical density lets the light through, which is why wakefield
    accelerators run in gas and not in foil.
    """
    micron = critical_density(quantity("1 um"))
    far = critical_density(quantity("10 um"))
    return (
        abs(micron - quantity("1.1e21 cm^-3")) < quantity("0.02e21 cm^-3")
        and abs(far * 100 - micron) < micron / 1000
        and light_stops_above_the_critical_density(True, quantity("1e23 cm^-3"), quantity("1 um"))
        and light_stops_above_the_critical_density(False, micron / 10, quantity("1 um"))
    )


@theorem
def the_four_tokamak_discharges_all_sit_above_the_critical_field():
    """The four discharges tabulated for the runaway study - a low-density discharge, a start-up,
    and the start and end of a disruption - have critical fields of 0.51, 0.42, 70 and 88 millivolts
    a metre, each within a part in fifty of the published value, and every one of their fields is
    above its own critical field, which is why all four make runaways.

    The ratios the paper quotes, 5.55, 71, 52.5 and 5, come back the same way.
    """
    cases = (
        (quantity("5e17 m^-3"), exact("19.9"), quantity("2.81e-3 V/m"), quantity("5.06e-4 V/m")),
        (quantity("5e17 m^-3"), exact("16.3"), quantity("2.96e-2 V/m"), quantity("4.16e-4 V/m")),
        (quantity("1e20 m^-3"), exact("13.7"), quantity("3.66 V/m"), quantity("6.98e-2 V/m")),
        (quantity("1e20 m^-3"), exact("17.2"), quantity("4.38e-1 V/m"), quantity("8.77e-2 V/m")),
    )
    for density, coulomb_log, applied, published in cases:
        ours = connor_hastie_field(density, coulomb_log)
        if not abs(ours - published) < published / 50:
            return False
        if not electrons_run_away_above_the_critical_field(True, applied, density, coulomb_log):
            return False
    return True


@theorem
def the_dreicer_field_is_the_critical_one_by_the_rest_energy_over_the_heat():
    """A thermal electron needs far more field than a fast one: at 10 keV the Dreicer field is 51
    times the critical field, the ratio of the electron's 511 keV of rest energy to its heat, and at
    300 eV it is 1700 times.
    """
    density, coulomb_log = quantity("1e20 m^-3"), exact("17.2")
    critical = connor_hastie_field(density, coulomb_log)
    hot = dreicer_field(density, coulomb_log, quantity("10 keV") / _k)
    cool = dreicer_field(density, coulomb_log, quantity("300 eV") / _k)
    return (
        abs(hot / critical - exact(51)) < exact(1)
        and abs(cool / critical - exact(1700)) < exact(20)
        and hot > critical
    )


@theorem
def a_plasma_with_no_field_no_electrons_or_no_colour_is_refused():
    """Every one of the three limits needs something to measure: a field to lead with, electrons to
    run, and a wavelength to be stopped at.
    """
    pressure, field = quantity("1 Pa"), quantity("1 T")
    density, coulomb_log = quantity("1e20 m^-3"), exact("17.2")
    applied = quantity("1 V/m")
    return (
        the_field_leads_below_a_beta_of_one.applies(True, pressure, field)
        and not the_field_leads_below_a_beta_of_one.applies(True, pressure, 0 * field)
        and not the_field_leads_below_a_beta_of_one.applies(True, 0 * pressure, field)
        and electrons_run_away_above_the_critical_field.applies(True, applied, density, coulomb_log)
        and not electrons_run_away_above_the_critical_field.applies(
            True, 0 * applied, density, coulomb_log
        )
        and not electrons_run_away_above_the_critical_field.applies(
            True, applied, density, exact(0)
        )
        and light_stops_above_the_critical_density.applies(True, density, quantity("1 um"))
        and not light_stops_above_the_critical_density.applies(True, density, 0 * quantity("1 um"))
    )


# How a fully ionized gas resists a current: Spitzer's resistivity and the Coulomb logarithm.
_SPITZER = (
    "Spitzer and Harm, Transport phenomena in a completely ionized gas, Phys. Rev. 89, 977"
    " (1953), doi:10.1103/PhysRev.89.977, in the SI form of Wikipedia, Spitzer resistivity,"
    " https://en.wikipedia.org/wiki/Spitzer_resistivity, read on 2026-12-28, with the Coulomb"
    " logarithm of Vorberger and Gericke, arXiv:1307.6664, eq. 3"
)
_hbar = _constants.reduced_planck
_SPITZER_FACTOR = 4 * sqrt(2 * pi) / 3


def coulomb_logarithm(density, temperature, charge_number=1):
    """ln Lambda = ln(1 + L^2 / (r^2 + l^2)) / 2, the log of how far over how near collisions count.

    L is the electrons' Debye length, the farthest an ion's pull is felt; r = Z e^2 / (4 pi
    eps0 k T) is how near a thermal electron comes to the ion, and l = hbar / sqrt(m k T) the
    electron's wavelength, which takes over when it is the larger. When L is far the larger,
    this is ln(4 pi n L^3), the log of the plasma parameter, for Z = 1.
    """
    _need("m^-3", density=density)
    _need("K", temperature=temperature)
    _need(None, charge_number=charge_number)
    far = debye_length(density, temperature)
    near = charge_number * _constants.coulomb * _e**2 / (_k * temperature)
    wave = _hbar / sqrt(_m_e * _k * temperature)
    return log(1 + far**2 / (near**2 + wave**2)) / 2


def spitzer_resistivity(temperature, coulomb_log, charge_number=1):
    """eta = 4 sqrt(2 pi) / 3 Z e^2 sqrt(m) ln Lambda / ((4 pi eps0)^2 (k T)^(3/2)), in ohm m.

    It is the resistivity across a magnetic field; along a field, or with none, the page gives
    about half as much for Z = 1 (a factor near 1 / 1.976).
    """
    _need("K", temperature=temperature)
    _need(None, coulomb_log=coulomb_log, charge_number=charge_number)
    # The square has a unit that is a square, (ohm m)^2, so its root can be taken.
    rest = sqrt(_e**4 * _m_e / ((4 * pi * _eps) ** 4 * (_k * temperature) ** 3))
    return _SPITZER_FACTOR * charge_number * coulomb_log * rest


def _a_weakly_coupled_plasma(resistivity, temperature, coulomb_log, charge_number):
    """The resistivity and the temperature are above zero, the charge is a whole number from 1
    up, and the Coulomb logarithm is at least 5, so that far collisions outweigh near ones."""
    try:
        _need("ohm m", resistivity=resistivity)
        _need("K", temperature=temperature)
        _in(None, coulomb_log=coulomb_log)
    except ChemError:
        return False
    whole = isinstance(charge_number, int) and not isinstance(charge_number, bool)
    return whole and charge_number >= 1 and coulomb_log >= 5


@law(when=_a_weakly_coupled_plasma, source=_SPITZER)
def spitzer(resistivity, temperature, coulomb_log, charge_number):
    """A fully ionized gas resists a current as Z ln Lambda / T^(3/2), whatever its density.

    The resistivity and the temperature are above zero, the charge is a whole number from 1
    up, and the Coulomb logarithm is at least 5, so that far collisions outweigh near ones.
    Each electron is slowed by many small deflections from ions, summed from the nearest
    approach out to the Debye length: that sum is the Coulomb logarithm, and the only place
    the density enters. A hotter electron is deflected less, so a hot plasma conducts better.
    This is the resistivity across a field (Spitzer's transverse value). The page gives values
    of 5 to 15 for the logarithm in most plasmas; below 5 the plasma is too dense or cold for
    many small deflections.
    """
    return agrees(resistivity, spitzer_resistivity(temperature, coulomb_log, charge_number))


_EV = quantity("1 eV") / _k


@theorem
def a_plasma_at_one_electronvolt_resists_like_1_03e_4_ohm_metres_per_unit_logarithm():
    """At 1 eV, Z = 1 and ln Lambda = 1 the formula gives 1.031e-4 ohm m, and it falls as T^(-3/2).

    So 100 eV is a thousand times better a conductor, and Z = 2 doubles the resistivity.
    """
    one = spitzer_resistivity(_EV, 1)
    return (
        quantity("1.030e-4 ohm m") < one < quantity("1.032e-4 ohm m")
        and agrees(spitzer_resistivity(100 * _EV, 1), one / 1000)
        and agrees(spitzer_resistivity(_EV, 1, 2), 2 * one)
    )


@theorem
def a_kiloelectronvolt_plasma_has_a_log_of_15_set_by_the_electron_wave():
    """At 1e20 electrons per cubic metre and 1 keV, ln Lambda is 14.8 and eta is 4.8e-8 ohm m.

    There the electron's wavelength, 8.7e-12 m, is longer than its nearest approach, 1.4e-12 m,
    and sets the near end, so ln Lambda is 1.8 below ln(4 pi n L^3) = 16.6.
    """
    density, hot = quantity("1e20 m^-3"), 1000 * _EV
    log_ = coulomb_logarithm(density, hot)
    eta = spitzer_resistivity(hot, log_)
    plain = log(3 * debye_number(density, hot))
    return (
        exact("14.7") < log_ < exact("14.9")
        and exact("16.5") < plain < exact("16.7")
        and quantity("4.7e-8 ohm m") < eta < quantity("4.9e-8 ohm m")
        and spitzer(eta, hot, log_, 1)
    )


@theorem
def far_collisions_give_the_log_of_the_plasma_parameter():
    """At 1 eV and 1e18 per cubic metre, ln Lambda = 8.53, within 1% of ln(4 pi n L^3) = 8.55.

    There the nearest approach, 1.4e-9 m, is five times the electron's wavelength, and the
    Debye length over it is 4 pi n L^3, the plasma parameter, which is 3 times `debye_number`.
    """
    density = quantity("1e18 m^-3")
    full = coulomb_logarithm(density, _EV)
    plain = log(3 * debye_number(density, _EV))
    return abs(full / plain - 1) < exact("0.01") and exact("8.4") < full < exact("8.7")


@theorem
def a_dense_cold_plasma_and_odd_charges_are_outside_spitzer():
    """A logarithm below 5, a charge of 1/2 or True, and a resistivity with no unit are refused."""
    warm, eta = 10 * _EV, quantity("1e-5 ohm m")
    return (
        not spitzer.applies(eta, warm, 4, 1)
        and not spitzer.applies(eta, warm, 10, exact("0.5"))
        and not spitzer.applies(eta, warm, 10, True)
        and not spitzer.applies(exact("1e-5"), warm, 10, 1)
    )
