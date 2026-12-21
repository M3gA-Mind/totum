"""Stars lighter than the Sun: red dwarfs that boil all through, and the mass where fusion stops.

A star of 0.35 suns or less has no calm middle. Light cannot carry its heat out through gas that
thick and cool, so the whole star boils, hot gas up and cool gas down, and it keeps one entropy
throughout. That is a star whose pressure grows as density to the power 5/3: the ball of index 3/2
that `star_interiors` builds. Everything else follows from its mass and size.

Burning supplies the heat that the star gives away. Fusion of protons grows steeply with heat, so
a star that shrinks warms up and burns more, and that holds its size. The program finds the size at
which the proton chain, summed over every shell of the ball, gives the power that the surface
sheds at its measured temperature. It is held against the stars of eclipsing binaries.

Below about 0.08 suns the middle never gets hot enough. Squeezing the star makes its electrons
degenerate, and they push back by themselves, however cold. So the heat of the middle has a peak
as the star shrinks, and it is lower for lighter stars. Where that peak cannot pay for what the
surface radiates, the star is a brown dwarf. This is the argument of Stevenson (1991) and of Burrows
and Liebert (1993), with the pieces of the library: the ball of index 3/2, the pressure of cold
electrons from `compact_stars`, and the fusion of protons from `star_fusion`.

What it leaves out, and where it misses. The boundary of 0.35 suns where a radiative core appears
is quoted and not derived: it needs opacities of cool gas and molecules, which `star_opacity` does
not have (its tables start at 0.63 million kelvin, and the gas of a red dwarf's skin is cooler).
That gap is why `ageing_stars` stops at 0.9 suns. The surface power at the edge of the stars is
taken from measurement and not from an atmosphere. Screening by electrons is left out where the weak
formula of `star_fusion` refuses (the middle of the lightest stars), which only lowers the power,
and ions and electrons are taken as ideal gases, though in the middle of a red dwarf the
electrons are at the edge of degeneracy. The measured stars are bigger or smaller than this
model by a few percent to several, and that is not hidden: see the theorems.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_c, _hbar, _boltzmann = _constants.speed_of_light, _constants.reduced_planck, _constants.boltzmann
_binding = use("binding")
_compact = use("compact_stars")
_expansion = use("expansion")
_fusion = use("star_fusion")
_interiors = use("star_interiors")
_isotopes = use("isotopes")
_orbits = use("orbits")
_particles = use("particles")
_stars = use("stars")

_sun, _solar = _orbits.sun, _stars.solar_mass
_electron = _particles.electron
_proton = _isotopes.isotope(H, 1)

# The ball of index 3/2: the pressure of gas that boils all through grows as density^(5/3).
_BOILING = exact("3/2")

# The mix of the gas, by mass: hydrogen, helium, and 2% of heavier atoms, as `star_fusion` has it.
# CM Draconis is thought to be poorer in metals (Morales and others, 2009, table 9, say between
# -1 and -0.6 dex), which the program does not follow.
_HYDROGEN, _HELIUM = exact("0.70"), exact("0.28")

# Where the measured numbers come from.
# Torres, Andersen, and Gimenez, A&ARv 18, 67 (2010), table 2
_MORALES = "Morales and others, ApJ 691, 1400 (2009), table 9"
_DIETERICH = "Dieterich and others, AJ 147, 94 (2014), abstract and table 8"

_edge = exact("7/20")
"""Below 0.35 suns a star is boiling all through (Morales and others, 2009, section 6)."""

# Eclipsing binaries of low mass: mass, radius, and temperature at the surface, each with its error.
# CM Draconis is the only one below 0.35 suns.
_RED_DWARFS = (
    ("CM Draconis A", "0.23102(89)", "0.2534(19)", "3130(70) K"),
    ("CM Draconis B", "0.21409(83)", "0.2398(18)", "3120(70) K"),
    ("CU Cancri A", "0.4349(12)", "0.4323(55)", "3160(150) K"),
    ("CU Cancri B", "0.39922(89)", "0.3916(94)", "3125(150) K"),
    ("YY Geminorum A and B", "0.5992(47)", "0.6194(57)", "3820(100) K"),
    ("GU Bootis A", "0.6101(64)", "0.627(16)", "3920(130) K"),
    ("GU Bootis B", "0.5995(64)", "0.624(16)", "3810(130) K"),
)


def _star(row):
    """A measured star of one of the rows above."""
    name, mass_, radius, heat = row
    return thing(
        name,
        mass=measured(mass_, "torres-andersen-gimenez-2010") * _solar,
        radius=measured(radius, "torres-andersen-gimenez-2010") * _sun.radius,
        temperature=measured(heat, "torres-andersen-gimenez-2010"),
    )


cm_draconis_a, cm_draconis_b, cu_cancri_a, cu_cancri_b, yy_geminorum, gu_bootis_a, gu_bootis_b = (
    _star(row) for row in _RED_DWARFS
)
"""Eclipsing binaries of low mass. Only the two stars of CM Draconis are under 0.35 suns."""


def nominal(star):
    """The same star with the middle of each number and no bound, for the models to work on.

    The measured errors would swell through a model that is itself only a few percent right.
    They are kept in `shines`, and in `size_range`, where they are carried over by hand.
    """
    return thing(
        star.name,
        mass=middle(star.mass),
        radius=middle(star.radius),
        temperature=middle(star.temperature),
    )


def shines(star):
    """The power that the surface of a measured star gives off, from its size and temperature."""
    return _stars.brightness(star.radius, star.temperature)


def boiling_middle(mass_, radius):
    """The middle of a star that boils all through: its density, pressure, and heat."""
    if not (mass_ > 0 * mass_ and radius > 0 * radius):
        raise ChemError("a star needs a mass and a radius above zero")
    return thing(
        "the middle of a boiling star",
        density=_interiors.central_density(_BOILING, mass_, radius),
        pressure=_interiors.central_pressure(_BOILING, mass_, radius),
        temperature=_interiors.central_temperature(
            _BOILING, mass_, radius, _interiors.particle_mass(_HYDROGEN, _HELIUM)
        ),
    )


def electron_speed(density):
    """The momentum of the fastest electron in units of m c, if the gas is cold and ionized."""
    # One electron for each proton of hydrogen, and two for each four nucleons of helium. The rest
    # is taken as having one for every two nucleons.
    per_mass = (_HYDROGEN + _HELIUM / 2 + (1 - _HYDROGEN - _HELIUM) / 2) / _constants.dalton
    crowd = 3 * pi**2 * density * per_mass * (_hbar / (_electron.mass * _c)) ** 3

    # The cube root of the number of electrons per cube of their wavelength.
    return exp(log(crowd) / 3)


def _cold_electron_push(speed):
    """The pressure that `compact_stars` finds for cold electrons that move at this speed."""
    return _compact.pressure(speed, _electron.mass)


def _slow(speed):
    """The electrons move at under a fifth of m c."""
    return speed <= exact("1/5")


@reduction(
    of=_cold_electron_push,
    tried=[(exact(s),) for s in ("1/10", "1/5")],
    within=exact("0.02"),
    when=_slow,
)
def slow_electron_push(speed):
    """The pressure of slow cold electrons is two fifths of their number times their highest energy.

    That is n m c^2 v^2 / 5, with v the momentum in units of m c. It leaves out how energy grows
    faster than the square of the momentum, and the full formula is in `compact_stars`.
    """
    number = _compact.crowding(speed, _electron.mass)
    return number * _electron.mass * _c**2 * speed**2 / 5


def _ions_per_mass():
    """The number of nuclei per mass of gas, with the heavier atoms as oxygen."""
    return (_HYDROGEN + _HELIUM / 4 + (1 - _HYDROGEN - _HELIUM) / 16) / _constants.dalton


def hottest_middle(mass_):
    """The radius, heat, and density in the middle when a star of this mass has its hottest middle.

    A star that has no fusion and loses power shrinks. The nuclei push back as an ideal gas, which
    is cooler as it is squeezed less, and the electrons push back as cold electrons, which grows
    faster as the star shrinks (density to the power 5/3, against 4/3 for the weight of the nuclei
    in the middle). So the heat of the middle rises, peaks, and falls (Stevenson, 1991). The
    pressure of the weight is `a / R^4`, that of the electrons is `b / R^5`, the density is
    `c / R^3`, and the nuclei hold up the difference, so the heat is
    (a / R - b / R^2) / (c k per ion). It peaks at R = 2 b / a,
    where cold electrons hold up half of the weight, and is a^2 / (4 b c) per ion.
    """
    if not mass_ > 0 * mass_:
        raise ChemError("a star needs a mass above zero")
    # `a`, `b`, and `c` taken at any size, here a tenth of the Sun.
    r0 = _sun.radius / 10
    density = _interiors.central_density(_BOILING, mass_, r0)
    a = _interiors.central_pressure(_BOILING, mass_, r0) * r0**4
    b = slow_electron_push(electron_speed(density)) * r0**5
    c = density * r0**3
    radius = 2 * b / a
    # Per kilogram: the pressure over density, divided by the number of ions per kilogram and k.
    heat = a**2 / (4 * b * c) / (_ions_per_mass() * _boltzmann)
    middle_density = _interiors.central_density(_BOILING, mass_, radius)
    speed = electron_speed(middle_density)
    if not _slow(speed):
        raise ChemError(
            f"electrons move at {speed} m c here, too fast for this: the star is too heavy"
        )
    return thing(
        "the hottest middle", radius=radius, temperature=heat, density=middle_density, speed=speed
    )


def degeneracy(mass_, radius, temperature):
    """How far the electrons in the middle are from being an ideal gas: Fermi energy over kT."""
    density = _interiors.central_density(_BOILING, mass_, radius)
    speed = electron_speed(density)
    return _electron.mass * _c**2 * speed**2 / 2 / (_boltzmann * temperature)


def _share_of_the_chain():
    """The share of the energy of the chain that the first two steps give: p + p, then D + p.

    The third step, helium-3 and helium-3, is far slower in the cool middle of a light star. The
    neutrino of the first step takes what `star_fusion` says it does.
    """
    deuterium = _isotopes.isotope(H, 2)
    helium_three = _isotopes.isotope(He, 3)
    whole = 2 * _proton.mass * _fusion.kept_by_protons()
    neutrino = _stars.fusion_energy() / 2 - whole
    first = _binding.energy_released([_proton, _proton], [deuterium]) - neutrino
    second = _binding.energy_released([deuterium, _proton], [helium_three])
    return (first + second) / whole


first_steps_share = _share_of_the_chain()
"""The share of the energy of a whole chain of protons that the first two steps free."""


def fusion_power(mass_, radius, temperature, screened=True):
    """The power of a star of index 3/2 that burns by the proton chain to its very end.

    `temperature` is that of the middle. Each shell burns with the density and the heat that the
    ball gives it, down to a third of the heat of the middle, as in `star_fusion.whole_star`. With
    `screened` False the nuclei are bare, which gives less power, and which is the only choice
    where the electrons gather too closely for the formula of `star_fusion` to say how much.
    """
    shape = _interiors.ball(_BOILING)
    centre = _interiors.central_density(_BOILING, mass_, radius)
    total, before, inside = quantity("0 W"), quantity("0 W/m"), 0 * radius
    for depth, square, _ in shape.layers:
        if depth < exact("0.3"):
            break
        # In a ball of index 3/2 the heat goes as the depth, and the density as its 3/2 power.
        away = radius * sqrt(square) / shape.radius
        density, heat = middle(centre * depth * sqrt(depth)), middle(temperature * depth)
        if screened:
            burns = _fusion.power_of_protons(density, heat, _HYDROGEN)
        else:
            pairs = density * (_HYDROGEN / _proton.mass) ** 2 / 2
            burns = (
                pairs
                * _fusion.fusion_rate(_fusion.protons, heat)
                * 2
                * _proton.mass
                * (_fusion.kept_by_protons())
            )
        shell = middle(4 * pi * away**2 * density) * burns
        total += (shell + before) / 2 * (away - inside)
        before, inside = shell, away
    return total


def _has_a_boiling_middle_and_not_degenerate(power, mass_, radius):
    """The star has 0.35 suns or less, and the electrons in its middle are not far above ideal."""
    if not (mass_ <= _edge * _solar):
        return False
    heat = boiling_middle(mass_, radius).temperature
    return degeneracy(mass_, radius, heat) < 2


@law(
    when=_has_a_boiling_middle_and_not_degenerate,
    source=(
        "Chabrier and Baraffe (2000), doi:10.1146/annurev.astro.38.1.337, "
        "a fully convective star is an n = 3/2 polytrope"
    ),
)
def a_boiling_star_is_lit_by_protons(power, mass_, radius):
    """A star that boils all through shines as much as its protons give, for its mass and size.

    That is between the power of the first two steps of the chain and that of the whole chain, with
    the middle taken from the ball of index 3/2. A measured power agrees if its bounds meet that
    range.
    """
    heat = boiling_middle(mass_, radius).temperature
    whole = fusion_power(mass_, radius, heat)
    least, most = (first_steps_share * whole).value, whole.value
    return power.most >= least and power.least <= most


def _gives_off(radius, temperature):
    """The power of a surface at this temperature."""
    return _stars.brightness(radius, temperature)


def size_that_balances(mass_, temperature, share, screened=True):
    """The radius at which burning gives off what the surface sheds, found by halving.

    `share` of the energy of the whole chain is kept. It returns two radii that were each checked,
    the smaller one burns more than it sheds, the larger one burns less, and the star is between
    them. A star shrinks until it burns what it sheds, and then holds.
    """
    # The heat of the middle goes as M / R. Start where it is 20 million kelvin, as `star_fusion`
    # checked its formula up to 25 million. Stars lighter than the Sun hold to that.
    reference = _sun.radius / 10
    hot = boiling_middle(mass_, reference).temperature
    low, high = middle(reference * hot / quantity("20 MK")), _sun.radius

    def surplus(radius):
        """Burning minus shedding, for a star of this size."""
        heat = boiling_middle(mass_, radius).temperature
        return share * fusion_power(mass_, radius, heat, screened) - _gives_off(radius, temperature)

    if not (surplus(low).value > 0 > surplus(high).value):
        raise ChemError("the surface sheds more than burning gives, or less, at every size here")
    for _ in range(12):
        half = (low + high) / 2
        if surplus(half).value > 0:
            low = half
        else:
            high = half
    return low, high


def size_range(star):
    """The sizes that a measured star could have, if burning gives what its surface sheds.

    The lower end keeps only the first two steps of the chain and takes the hottest surface that the
    measured error allows, since that sheds the most. The upper end has the whole chain and the
    coolest surface. The star is between them as well when the chain is partly finished.
    """
    mass_ = middle(star.mass)
    lowest = size_that_balances(mass_, star.temperature.most * quantity("1 K"), first_steps_share)[
        0
    ]
    highest = size_that_balances(mass_, star.temperature.least * quantity("1 K"), exact(1))[1]
    return lowest, highest


def fewest_heavy_enough(share, temperature, screened=False):
    """The mass above which a star at its hottest middle burns enough, found by halving.

    The star is taken at the size of its hottest middle. `share` of the chain is kept, and the
    surface has this temperature. It gives two masses that were each checked, below the first the
    burning is less than the surface sheds, and above the second it is more.
    """

    def surplus(mass_):
        """Burning minus shedding at the hottest middle."""
        made = hottest_middle(mass_)
        burning = share * fusion_power(mass_, made.radius, made.temperature, screened)
        return burning - _gives_off(made.radius, temperature)

    low, high = exact("0.05") * _solar, exact("0.12") * _solar
    if not (surplus(low).value < 0 < surplus(high).value):
        raise ChemError("the burning is more than the surface sheds, or less, over all masses here")
    for _ in range(12):
        half = (low + high) / 2
        if surplus(half).value < 0:
            low = half
        else:
            high = half
    return low, high


def thermostat_exponent(temperature):
    """The power of its mass to which the size of a red dwarf grows, from the proton chain alone.

    Burning is a mass times a density times heat to the power `nu`, and the density in the middle
    is M / R^3 and the heat M / R. The surface sheds R^2, as its temperature changes little. Burning
    equal to shedding gives R^(5 + nu) = M^(2 + nu), so the exponent is (2 + nu) / (5 + nu). It is 1
    if the heat were fixed, as nu grows without end. `temperature` is that of the middle.
    """
    nu = _fusion.steepness(_fusion.protons, temperature)
    return (2 + nu) / (5 + nu)


def growth(small, big):
    """The power of the mass to which the radius grows from one measured star to another."""
    return log(big.radius / small.radius) / log(big.mass / small.mass)


def lifetime(star, burned_share):
    """How long a star could shine as it does now, if `burned_share` of its mass were burned."""
    return _stars.lifetime(star.mass, shines(star), burned_share)


@theorem
def a_ball_of_index_3_over_2_has_the_published_size():
    """Its edge is at 3.65375 and its mass is 2.71406, in the units of Lane and Emden.

    Those are the numbers that Chandrasekhar's tables give. The bound is the one that
    `star_interiors` states for its shells, a part in 100,000, with the last digit of the tables.
    """
    made = _interiors.ball(_BOILING)
    return abs(made.radius / exact("3.65375") - 1) < exact("2e-5") and (
        abs(made.mass / exact("2.71406") - 1) < exact("2e-5")
    )


@theorem
def a_boiling_star_is_six_times_denser_in_the_middle_than_on_average():
    """The ratio is xi^3 / (3 m) for the ball of index 3/2, 5.9907."""
    # Any size will do. One kilogram in one metre keeps G's error out of the ratio.
    kilogram, metre = quantity("1 kg"), quantity("1 m")
    ratio = _interiors.central_density(_BOILING, kilogram, metre) / (
        kilogram / (4 * pi / 3 * metre**3)
    )
    return abs(ratio / exact("5.9907") - 1) < exact("2e-5")


@theorem
def the_middle_of_cm_draconis_is_at_7_million_kelvin_and_nearly_degenerate():
    """Its middle is at 6.95 million kelvin and 120 g/cm^3, where protons burn with heat^5.2.

    The Sun is at 15.7 million. The Fermi energy of its electrons is 0.95 times kT, so they are not
    an ideal gas. That makes the heat of the model a little too low, by a share that this program
    does not work out.
    """
    star = nominal(cm_draconis_a)
    made = boiling_middle(star.mass, star.radius)
    nu = _fusion.steepness(_fusion.protons, made.temperature)
    return (
        quantity("6.8 MK") < made.temperature < quantity("7.1 MK")
        and quantity("115 g/cm^3") < made.density < quantity("125 g/cm^3")
        and exact("5.1") < nu < exact("5.4")
        and exact("0.9") < degeneracy(star.mass, star.radius, made.temperature) < exact("1.0")
    )


@theorem
def the_two_stars_of_cm_draconis_are_under_the_edge_and_the_others_over_it():
    """They have 0.231 and 0.214 suns, under 0.35, and every other binary here is above."""
    below = all(star.mass < _edge * _solar for star in (cm_draconis_a, cm_draconis_b))
    above = all(
        star.mass > _edge * _solar
        for star in (cu_cancri_a, cu_cancri_b, yy_geminorum, gu_bootis_a, gu_bootis_b)
    )
    return below and above


@theorem
def cm_draconis_shines_as_much_as_protons_give():
    """The measured power of each star is inside what its proton chain gives.

    The first two steps free 50.9% of the energy of the whole chain, which is what is left where the
    helium-3 has not piled up to burn. The measured power carries three times the quoted error, as
    `measured` keeps it, which is 36% for CM Draconis A. The model has no error bound: its
    mass, size, and the shells it is cut into are not carried through it.
    """
    stars = cm_draconis_a, cm_draconis_b
    return exact("0.50") < first_steps_share < exact("0.52") and all(
        a_boiling_star_is_lit_by_protons(shines(star), middle(star.mass), middle(star.radius))
        for star in stars
    )


@theorem
def a_star_of_0_6_suns_is_outside_the_range_of_the_law():
    """The law keeps to 0.35 suns or less. YY Geminorum, with 0.60, has a calm radiative middle."""
    law = a_boiling_star_is_lit_by_protons
    cm, yy = cm_draconis_a, yy_geminorum
    return law.applies(shines(cm), middle(cm.mass), middle(cm.radius)) and not (
        law.applies(shines(yy), middle(yy.mass), middle(yy.radius))
    )


@theorem
def burning_gives_cm_draconis_a_a_radius_of_0_25_to_0_28_suns_and_it_has_0_2534():
    """The model size runs from 0.248 to 0.278 suns, and from 0.2547 to 0.2713 at 3130 K exactly.

    The measured radius is 0.2534 +- 0.0019 (Torres and others, 2010, which agrees with Morales and
    others, 2009). It is 0.5% under the first number of the second range and 7% under its last. The
    first range allows for the temperature of the surface to be 3 times its quoted error off, in
    either direction, and for the chain to be unfinished. Detailed models give a radius smaller than
    this, by 4.7% (Morales and others, 2009, section 6). This one is larger. Spots and magnetic
    fields, which Morales and others hold to be the cause of that, are left out here too, and so is
    the real surface of the star, so this size is not a prediction, but a check that burning and the
    surface can balance at about the right size.
    """
    star = nominal(cm_draconis_a)
    centre = size_that_balances(star.mass, star.temperature, first_steps_share)
    whole = size_that_balances(star.mass, star.temperature, exact(1))
    low, high = size_range(cm_draconis_a)
    seen = cm_draconis_a.radius
    return (
        exact("0.248") < low / _sun.radius < exact("0.249")
        and exact("0.278") < high / _sun.radius < exact("0.279")
        and low < seen.value * quantity("1 m") < high
        and seen.value * quantity("1 m") < centre[0]
        and (whole[1] - seen.value * quantity("1 m")) / (seen.value * quantity("1 m"))
        < exact("0.08")
    )


@theorem
def burning_gives_the_other_red_dwarfs_a_size_up_to_0_4_suns_and_not_beyond():
    """The size from burning holds the radius of CM Draconis B and of CU Cancri.

    CU Cancri has 0.435 and 0.399 suns, just over the edge, where a radiative core barely forms.
    For YY Geminorum and GU Bootis, near 0.6 suns, the model is 18% to 28% too small, at the top
    of its range. That is the edge showing: above it, the middle is calm and the polytrope is wrong.
    """

    def seen_in(star):
        """Whether the radius measured lies inside the model range, and under it by how much."""
        low, high = size_range(star)
        radius = star.radius.value * quantity("1 m")
        return low < radius < high, high / radius

    inside = all(seen_in(star)[0] for star in (cm_draconis_b, cu_cancri_a, cu_cancri_b))
    outside = all(
        seen_in(star)[1] < exact("0.85") for star in (yy_geminorum, gu_bootis_a, gu_bootis_b)
    )
    return inside and outside


@theorem
def burning_is_a_thermostat_that_gives_radius_as_mass_to_the_power_0_7_and_it_is_0_85():
    """From CM Draconis A to CU Cancri A the measured radius grows as the 0.84th power of the mass.

    The proton chain alone gives (2 + nu) / (5 + nu) = 0.71 with nu = 5.24 in the middle of CM
    Draconis, and 1 for a middle that is held at one heat. The measured number is above the model's
    by 0.14, with an error of 0.14 from the three errors that `measured` allows for. It is not
    explained by this model: the surface temperature, which it fixes, is not the same in both
    stars, and CU Cancri has begun to have a radiative middle. The model gets the power only in
    the weak sense that the measured one lies between it and 1.
    """
    star = nominal(cm_draconis_a)
    heat = boiling_middle(star.mass, star.radius).temperature
    model = thermostat_exponent(heat)
    seen = growth(cm_draconis_a, cu_cancri_a)
    return (
        exact("0.70") < model < exact("0.72")
        and model < seen.value < 1
        and seen.value > exact("0.8")
    )


@theorem
def the_heat_in_the_middle_of_a_star_with_cold_electrons_peaks_and_then_falls():
    """At 0.08 suns it peaks at 4.47 million kelvin with a radius of 0.143 suns.

    The size follows the mass to the power -1/3, as for a white dwarf, and the peak heat to the
    power 4/3. In every star at its peak the Fermi energy of the electrons is 2.27 times kT, however
    heavy it is: they are only just degenerate, and the nuclei alone hold the heat. That is where
    the model is weakest. A cold electron gas would hold up the star with no help from nuclei.
    """
    one, two = (hottest_middle(m * _solar) for m in (exact("0.08"), exact("0.16")))
    ratio = degeneracy(exact("0.08") * _solar, one.radius, one.temperature)
    return (
        quantity("4.4 MK") < one.temperature < quantity("4.5 MK")
        and exact("0.14") < one.radius / _sun.radius < exact("0.145")
        and abs(middle(log(two.temperature / one.temperature) / log(2)) - exact("4/3"))
        < exact("0.001")
        and abs(middle(log(two.radius / one.radius) / log(2)) + exact("1/3")) < exact("0.001")
        and exact("2.2") < ratio < exact("2.3")
    )


@theorem
def burning_by_protons_cannot_supply_the_surface_below_about_0_07_to_0_083_suns():
    """For the hottest middle, the edge is 0.0716 to 0.0829 suns, over four ways to take the rest.

    The surface of an object at the edge is at 1550 K in the model of Chabrier and others (2000),
    and at 2075 K in what Dieterich and others measured at the smallest radius of the sequence
    (2014, abstract and table 8). Burning keeps 50.9% of the chain if it stops at helium-3, or
    all of it.
    Those four corners give 0.0716, 0.0755, 0.0785, and 0.0829 suns.

    The detailed models in the same table give 0.070 to 0.077 suns (Burrows, Baraffe, Chabrier). The
    corners run from just above the lowest of those to 0.006 above the highest. The gas here has
    bare nuclei, as the weak screening of `star_fusion` refuses these densities, so the real edge
    is lower than found. The size at the hottest middle is 0.143 suns, where measured stars at the
    edge have 0.086, so this model cannot say it knows the edge: the agreement is of a
    rough argument with a rough answer.
    """
    corners = [
        fewest_heavy_enough(share, quantity(heat))
        for share in (exact(1), first_steps_share)
        for heat in ("1550 K", "2075 K")
    ]
    low = min(x[0] for x in corners) / _solar
    high = max(x[1] for x in corners) / _solar
    return exact("0.070") < low < exact("0.072") and exact("0.082") < high < exact("0.084")


@theorem
def a_cold_brown_dwarf_is_smaller_than_any_measured_star_at_the_edge():
    """With nothing to burn it shrinks to half of the size of its hottest middle: 0.072 suns across.

    Dieterich and others find 0.086 suns, to 3% or 10%, at the minimum of radius. Their objects are
    warm, so they are larger. The electrons also are not ideal, and the nuclei attract them, which
    this program leaves out.
    """
    made = hottest_middle(exact("0.08") * _solar)
    cold = made.radius / 2
    return (
        exact("0.07") < cold / _sun.radius < exact("0.075") and cold < exact("0.086") * _sun.radius
    )


@theorem
def red_dwarfs_outlive_the_universe_many_times_over():
    """At its power now, CM Draconis A could shine 440 billion years on a tenth of its mass.

    That is 30 times the age of the universe, 13.8 billion years from `expansion`. A star that boils
    all through mixes its hydrogen into the middle, so nearly all of it burns, which gives seven
    times more. The power is taken as steady, which it is not over so long a time.
    """
    age = _expansion.age()
    star = nominal(cm_draconis_a)
    power = shines(cm_draconis_a)
    return (
        _stars.lifetime(star.mass, power.value * quantity("1 W"), exact("0.1")) > 20 * age
        and _stars.lifetime(star.mass, power.value * quantity("1 W"), exact("0.7")) > 150 * age
    )


@theorem
def a_star_with_no_mass_or_size_is_refused():
    """Without a mass or a radius there is no middle, and the program says so."""
    try:
        boiling_middle(0 * _solar, _sun.radius)
    except ChemError as error:
        return "above zero" in str(error)
    return False


@theorem
def fast_electrons_are_left_to_compact_stars():
    """Slow cold electrons push with n m c^2 v^2 / 5, which at v = 1 is 1.30 times too much.

    So the formula keeps to a fifth of m c, where it is 1.4% high, and the program refuses a star
    whose electrons go faster. `compact_stars` has the pressure at any speed.
    """
    slow, fast = exact("1/5"), exact(1)
    ratio = slow_electron_push(slow) / _cold_electron_push(slow)
    return (
        slow_electron_push.applies(slow)
        and not slow_electron_push.applies(fast)
        and exact("1.01") < ratio < exact("1.02")
    )
