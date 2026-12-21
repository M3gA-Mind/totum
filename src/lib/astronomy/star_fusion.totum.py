"""How stars burn: nuclei that meet in a hot gas, tunnel through what keeps them apart, and fuse.

Two protons in the middle of the Sun push each other away long before they touch. Some are faster
than most, and waves leak through walls, so now and then a pair fuses. Here the fast ones and the
leaks are added up. That tells how much power a gas gives off, why stars do not blow up, and how
many neutrinos the Sun sends us.

Two ways lead from hydrogen to helium. In the first, protons meet protons. In the second, protons
meet carbon and nitrogen, which come back unharmed.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_counting = use("counting")
_errors = use("errors")
_k = _constants.boltzmann
_interiors = use("star_interiors")
_isotopes = use("isotopes")
_nuclear = use("nuclear_reactions")
_orbits = use("orbits")
_oscillation = use("neutrino_oscillation")
_stars = use("stars")
_statistical = use("statistical_mechanics")

# The nuclei that fuse here: protons, helium-3, and nitrogen-14.
_proton = _isotopes.isotope(H, 1)
_helium = _isotopes.isotope(He, 3)
_nitrogen = _isotopes.isotope(N, 14)

# A barn, 1e-28 m^2, is the usual unit for how large one nucleus looks to
# another.
_barn = quantity("1e-28 m^2")
_keV = quantity("1 keV")

# Where the strengths of fusion come from.
# Adelberger et al., Rev. Mod. Phys. 83, 195 (2011), table I


def _pair(name, a, b, at_rest, slope, spread):
    """Two nuclei that can fuse, and how readily they do once they touch (the S-factor).

    That is an energy times an area, and nearly steady. It is known at rest, with its slope. The
    published error is the one for the energies in the Sun, so it covers both.
    """
    return thing(
        name,
        a=a,
        b=b,
        strength=measured(spread, "adelberger-2011") * exact(at_rest) * _keV * _barn,
        slope=exact(slope) / exact(at_rest) / _keV,
    )


# Each pair: its strength at rest in keV barn, its slope in barn, and 1 with its
# error as a share.
protons = _pair("two protons", _proton, _proton, "4.01e-22", "4.49e-24", "1.000(7)")
"""p + p gives deuterium, a positron, and a neutrino. It needs the weak force, so it is rare."""
heliums = _pair("two nuclei of helium-3", _helium, _helium, "5.21e3", "-4.9", "1.000(43)")
"""He-3 + He-3 gives helium-4 and two protons. This ends the chain."""
nitrogen = _pair("nitrogen and a proton", _nitrogen, _proton, "1.66", "-3.3e-3", "1.000(72)")
"""N-14 + p gives oxygen-15. It is the slowest step of the carbon cycle, so it sets the pace."""


def target_size(pair, energy):
    """How large each nucleus looks to the other, as an area, for a strength of 1.

    A slow particle is a long wave, which makes it 1 / energy. Getting through the wall makes it
    far smaller.
    """
    # The chance to leak through the wall that their charges build:
    # exp(-sqrt(E_G / E)).
    leak = exp(-sqrt(_nuclear.gamow_energy(pair.a, pair.b) / energy))

    # The strength grows along its slope, and a slow pair is a long wave, which
    # gives 1 / energy.
    return (1 + pair.slope * energy) / energy * leak


def _add_up_all_speeds(pair, temperature):
    """Let pairs of nuclei in a hot gas meet at every speed, and add up how often they fuse."""
    # Steps of a sixteenth of the likeliest speed, up to nine times that speed.
    weight = middle(_nuclear.reduced_mass(pair.a, pair.b))
    usual = middle(_statistical.likeliest_speed(weight, temperature))
    step = usual / 16
    total = 0
    for i in range(1, 16 * 9):
        # The share of pairs at this speed, times the speed, times how large the
        # target looks.
        speed = i * step
        energy = weight * speed**2 / 2
        share = _statistical.speed_density(speed, weight, temperature) * step
        total += middle(share * speed * target_size(pair, energy))
    return total


def _hard_to_meet(pair, temperature):
    """Most pairs fuse at 3.5 to 40 times kT, where the strength is within a tenth of that at rest.

    The strength is taken as a straight line, which is good only for low energies.
    """
    if not temperature > 0 * temperature:
        return False

    # The energy at which most pairs fuse, the peak of Gamow.
    best = middle(_nuclear.burning_energy(pair.a, pair.b, temperature))
    return exact("3.5") < best / (_k * temperature) < 40 and abs(pair.slope * best) < exact("0.1")


@reduction(
    of=_add_up_all_speeds,
    tried=[
        (protons, quantity("15.7e6 K")),
        (heliums, quantity("15.7e6 K")),
        (nitrogen, quantity("15.7e6 K")),
        (protons, quantity("25e6 K")),
    ],
    within=exact("0.005"),
    when=_hard_to_meet,
)
def tunnelling_rate(pair, temperature):
    """The size of the target times the speed, averaged over the gas, for a strength of 1.

    Nearly all of it happens close to one energy, where there are still enough fast nuclei and the
    wall is already thin (Gamow, 1928).
    """
    # Most pairs fuse within `width` of the energy `best`. `shape` allows for
    # the peak being a little lopsided.
    heat = _k * temperature
    best = _nuclear.burning_energy(pair.a, pair.b, temperature)
    width = 4 * sqrt(best * heat / 3)
    weight = _nuclear.reduced_mass(pair.a, pair.b)
    shape = 1 + 5 * heat / (36 * best)

    # The peak leans to higher energies, so the strength is taken a little above it.
    size = 1 + pair.slope * (best + exact("35/36") * heat)

    # exp(-3 best / kT) is how rarely a pair is both fast enough and leaks
    # through.
    return sqrt(2 * heat / weight) * width / heat**2 * size * shape * exp(-3 * best / heat)


def fusion_rate(pair, temperature):
    """How often two nuclei fuse, as a volume per time.

    Multiply by the number of each per volume, and by a half if both are of one kind.
    """
    return pair.strength * tunnelling_rate(pair, temperature)


def steepness(pair, temperature):
    """The power of the temperature with which the rate grows, if it is nearly steady.

    It holds where `tunnelling_rate` does.
    """
    if not tunnelling_rate.applies(pair, temperature):
        raise ChemError(
            f"this does not cover {temperature}; it holds when: {_hard_to_meet.__doc__}"
        )
    return _nuclear.burning_energy(pair.a, pair.b, temperature) / (_k * temperature) - exact("2/3")


def helped_by_electrons(pair, density, temperature, hydrogen):
    """How much more often nuclei fuse because electrons gather around them (Salpeter, 1954).

    The electrons hide a part of the charge. For a gas of hydrogen and helium, if the help is weak.
    """
    _check(density, temperature, hydrogen)

    # Each charge counts as Z^2 + Z per nucleon: hydrogen gives 2, helium 6 for
    # every 4.
    helium = 1 - hydrogen
    charges = density / _constants.dalton * (2 * hydrogen + helium * exact("3/2"))
    push = _constants.elementary_charge**2 / _constants.vacuum_permittivity

    # How far the cloud of electrons around a nucleus reaches, the length of
    # Debye.
    reach = sqrt(_k * temperature / (push * charges))

    # The energy that the hidden charge gives back, in units of kT.
    gained = pair.a.protons * pair.b.protons * push / (4 * pi * reach * _k * temperature)
    if gained > exact("1/2"):
        raise ChemError("the electrons change too much here: the gas is too dense or too cool")
    return exp(gained)


_lost_per_neutrino = quantity("0.2668 MeV")
"""What a neutrino of the first step carries off on average (Bahcall, PRC 65, 025801, table I)."""
_lost_with_carbon = quantity("0.706 MeV") + quantity("0.996 MeV")
"""What both neutrinos of the carbon cycle carry off on average, from the same table."""


def kept_by_protons():
    """The energy that stays in the gas for each mass of hydrogen that protons burn on their own.

    Each first step takes two hydrogen atoms in the end, and its neutrino gets away.
    """
    return (_stars.fusion_energy() / 2 - _lost_per_neutrino) / (2 * _proton.mass)


def kept_by_carbon():
    """The same for hydrogen that burns with the help of carbon. Its two neutrinos take more."""
    return (_stars.fusion_energy() - _lost_with_carbon) / (4 * _proton.mass)


def power_of_protons(density, temperature, hydrogen):
    """The power per mass when protons meet protons. `hydrogen` is its share of the mass.

    Each time, half a helium follows in the end, as two must each give a helium-3. So this holds
    after the gas has burned for a while.
    """
    _check(density, temperature, hydrogen)

    # Pairs of protons per volume are n^2 / 2, as both are of one kind. Each
    # pair frees what two hydrogen atoms give.
    per_mass = hydrogen / _proton.mass
    freed = 2 * _proton.mass * kept_by_protons()
    help_ = helped_by_electrons(protons, density, temperature, hydrogen)
    return density * per_mass**2 / 2 * fusion_rate(protons, temperature) * help_ * freed


def power_of_carbon(density, temperature, hydrogen, helpers):
    """The power per mass when hydrogen burns with the help of carbon and nitrogen.

    `helpers` is how many nuclei of both there are, for each dalton of the gas. Nearly all are
    nitrogen-14 once the cycle runs, since that takes longest to catch a proton.
    """
    _check(density, temperature, hydrogen)
    if helpers < 0:
        raise ChemError("helpers cannot be fewer than none")
    if helpers == 0:
        return quantity("0 W/kg")  # Nothing is there to fuse, however cool or dense the gas is.

    # Pairs of a proton and a helper, per volume.
    pairs = density * hydrogen / _proton.mass * helpers / _constants.dalton
    help_ = helped_by_electrons(nitrogen, density, temperature, hydrogen)
    return pairs * fusion_rate(nitrogen, temperature) * help_ * 4 * _proton.mass * kept_by_carbon()


def _check(density, temperature, hydrogen):
    """Refuse gas without a density, a heat, and hydrogen of at most 1."""
    if not (density > 0 * density and temperature > 0 * temperature and 0 < hydrogen <= 1):
        raise ChemError("a star needs a density, a temperature, and a share of hydrogen up to 1")


def neutrinos_at(power, distance):
    """How many neutrinos arrive per area and time from a star that burns hydrogen.

    Each helium takes two. What they carry off themselves is left out, about 2%.
    """
    if not power > quantity("0 W"):
        raise ChemError(f"a star that burns has a power above zero, not {power}")

    # Two neutrinos for each 26.7 MeV that reaches us as light.
    return 2 * _stars.brightness_at(power, distance) / _stars.fusion_energy()


# The middle of the Sun, from a model that its trembling confirms.
_BP = "Bahcall, Pinsonneault, and Basu, ApJ 555, 990 (2001), table 5"
sun_middle = thing(
    "the middle of the Sun",
    temperature=quantity("15.696e6 K"),
    density=quantity("152.7e3 kg/m^3"),
    hydrogen=1 - exact("0.6405") - exact("0.0198"),
    # Grevesse and Sauval (1998): log(C/H) + 12 = 8.52 and log(N/H) + 12 = 7.92, at 71% hydrogen.
    helpers=exact("0.71") * (exact("3.31e-4") + exact("0.83e-4")),
)


def whole_star(mass_, radius, hydrogen, helium, helpers, every=4):
    """The power of a star that is built from its weight alone, layer by layer.

    Its layers come from `star_interiors`, with index 3, and one mix of gas throughout. Only every
    fourth of them is used here. Half as many change the power by 2%, and all of them by 0.4%.
    Beyond the layer with 0.3 of the heat of the middle, hardly anything burns.
    """
    _counting.no_truth_values(every=every)
    if not (mass_ > 0 * mass_ and radius > 0 * radius):
        raise ChemError("a star needs a mass and a radius above zero")
    if helium < 0:
        raise ChemError("helium cannot be less than none")
    if hydrogen + helium > 1:
        raise ChemError("hydrogen and helium add up to more than all of the gas")
    if every not in range(1, 9):
        raise ChemError(f"the star can be built from every layer to every 8th, not {every}")

    # The star is a ball of index 3, with this density and heat in the middle.
    shape = _interiors.ball(3)
    middle_ = _interiors.central_density(3, mass_, radius)
    hot = _interiors.central_temperature(
        3, mass_, radius, _interiors.particle_mass(hydrogen, helium)
    )

    # Add up the power of each shell outwards, by trapezoids, until it is too
    # cool to burn.
    total, before, inside = quantity("0 W"), quantity("0 W/m"), 0 * radius
    for depth, square, _ in shape.layers[::every]:
        if depth < exact("0.3"):
            break

        # In a star of index 3 the heat goes as the depth, and the density as
        # its cube.
        away = middle(radius * sqrt(square) / shape.radius)
        gas = middle(middle_ * depth**3), middle(hot * depth)
        burns = power_of_protons(*gas, hydrogen) + power_of_carbon(*gas, hydrogen, helpers)
        shell = middle(4 * pi * away**2 * gas[0]) * burns
        total += (shell + before) / 2 * (away - inside)
        before, inside = shell, away
    return total


def _at_the_middle(power, *more):
    """This kind of power, in the gas of the middle of the Sun."""
    return power(sun_middle.density, sun_middle.temperature, sun_middle.hydrogen, *more)


@theorem
def a_star_built_from_its_weight_shines_with_half_the_power_of_the_sun():
    """Only the mass and size of the Sun go in, and the mix of gas that it was born with.

    Half means between a third and two thirds here, and it comes to 46%. The next theorem says what
    is different in the middle of the real Sun. `ageing_stars` lets the heat find its own way out,
    and gets 94%.
    """
    # The mix that the Sun was born with: hydrogen, helium, and the helpers.
    mix = exact("0.71"), exact("0.27"), sun_middle.helpers
    share = whole_star(_stars.solar_mass, _orbits.sun.radius, *mix) / _orbits.sun.brightness
    return exact("1/3") < share < exact("2/3")


@theorem
def that_star_is_too_cool_and_too_thin_but_has_more_to_burn():
    """Its middle is at 12.0 million kelvin and 76 g/cm^3, and that of the Sun at 15.7 and 153.

    With the real heat, a kilogram there would give 2.9 times as much, and with the real density 2.0
    times. But the Sun has burned half of its hydrogen there, which takes it down to 0.23. So these
    three partly cancel, and together a kilogram in the real middle gives 1.4 times as much. The
    rest of what is missing comes from how the layers are spread. The power is that of protons.
    """
    star = _stars.solar_mass, _orbits.sun.radius

    # The middle of a star built from its weight, with fresh gas.
    fresh = exact("0.71")
    particle = _interiors.particle_mass(fresh, exact("0.27"))
    dense = middle(_interiors.central_density(3, *star))
    hot = middle(_interiors.central_temperature(3, *star, particle))
    here = power_of_protons(dense, hot, fresh)

    # One change at a time: the real heat, the real density, and the hydrogen
    # that is left there.
    hotter = power_of_protons(dense, sun_middle.temperature, fresh) / here
    denser = power_of_protons(sun_middle.density, hot, fresh) / here
    burned = power_of_protons(dense, hot, sun_middle.hydrogen) / here
    return (
        hotter > denser > 1 > burned
        and 1 < hotter * denser * burned < hotter
        and 1 < _at_the_middle(power_of_protons) / here < hotter
    )


@theorem
def a_kilogram_of_the_sun_gives_less_heat_than_one_of_you():
    """Its middle gives about a thousandth of a watt per kilogram, and you give over one.

    You turn about 2,000 kcal of food a day into heat, with 70 kg. The Sun wins by its size.
    """
    sun_ = _at_the_middle(power_of_protons) + _at_the_middle(power_of_carbon, sun_middle.helpers)
    you = quantity("2000 kcal") / quantity("1 day") / quantity("70 kg")
    return quantity("0.001 W/kg") < sun_ < quantity("0.0014 W/kg") and you > 1000 * sun_


@theorem
def a_proton_in_the_sun_waits_for_billions_of_years():
    """That is why the Sun lasts. Helium-3 needs no weak force, and fuses far more readily."""
    # Protons per volume in the middle of the Sun, and how long one waits to
    # fuse with any of them.
    others = sun_middle.density * sun_middle.hydrogen / _proton.mass
    wait = 1 / (others * fusion_rate(protons, sun_middle.temperature))
    faster = fusion_rate(heliums, sun_middle.temperature) / fusion_rate(
        protons, sun_middle.temperature
    )
    return quantity("5e9 yr") < wait < quantity("2e10 yr") and faster > 10**9


@theorem
def protons_win_in_the_sun_and_carbon_in_hotter_stars():
    """With the gas of the Sun's middle they are equal at a little under 19 million kelvin."""

    def ratio(temperature):
        """Carbon's power over that of protons, at this heat."""
        gas = sun_middle.density, quantity(temperature), sun_middle.hydrogen
        return power_of_carbon(*gas, sun_middle.helpers) / power_of_protons(*gas)

    return ratio("15.7e6 K") < exact("0.1") and ratio("18e6 K") < 1 < ratio("19.5e6 K")


@theorem
def carbon_burning_grows_with_the_18th_power_of_the_heat():
    """For protons it is the 4th power. Both are compared with the rate itself, 0.1% hotter."""

    def grows(pair, temperature):
        """The power of the heat that the rate grows with, from two heats."""
        hotter = temperature * exact("1.001")
        rates = [middle(fusion_rate(pair, t)) for t in (temperature, hotter)]
        return middle(log(rates[1] / rates[0]) / log(exact("1.001")))

    found = []

    # Each pair at a heat where it matters, with the power of the heat that it
    # should have.
    for pair, heat, power in ((protons, "15.7e6 K", 4), (nitrogen, "20e6 K", 18)):
        temperature = quantity(heat)
        found.append(abs(grows(pair, temperature) - steepness(pair, temperature)) < exact("0.2"))
        found.append(abs(steepness(pair, temperature) - power) < exact("0.2"))
    return all(found)


@theorem
def the_sun_does_not_blow_up():
    """If it burned too fast it would swell, and the same weight then needs less heat.

    Twice as large, its middle is half as hot and an eighth as dense. It then burns over 100 times
    slower per kilogram, so it shrinks back.
    """
    # Twice as large: an eighth as dense, and half as hot.
    half = sun_middle.density / 8, sun_middle.temperature / 2, sun_middle.hydrogen
    return 100 * power_of_protons(*half) < _at_the_middle(power_of_protons)


@theorem
def sixty_five_billion_neutrinos_cross_each_square_centimetre_every_second():
    """The power of sunlight says 64 billion. Borexino counted 61(7) of one kind, and 5 of another.

    They are those of protons and of beryllium-7, from Phys. Rev. D 100, 082004 (2019), table II.
    The larger side of each error is used, and as chance and method err on their own, the squares of
    both are added. They agree if they differ by under two standard errors.
    """
    # Neutrinos from protons, and from beryllium-7, in units of 10^10 per cm^2
    # each second.
    per_area = quantity("1e10 cm^-2 s^-1")
    seen = measured("6.1(7)", "borexino-2019") + measured("0.499(14)", "borexino-2019")
    expected = neutrinos_at(_orbits.sun.brightness, quantity("1 au")) / per_area
    spread = _errors.together(exact("0.7"), exact("0.014"))
    return abs(middle(expected) - middle(seen)) < 2 * spread


@theorem
def two_of_three_fast_neutrinos_change_on_the_way():
    """Of the fastest, 5.09 million arrive, but only 1.76 million as electron neutrinos (SNO, 2002).

    The Sun makes only that kind. Nobody found the rest for over thirty years. Dense matter in the
    Sun turns them into one of the three sorts with a definite mass, which is an electron neutrino
    for 0.30 of the time. From Phys. Rev. Lett. 89, 011301, adding the squares of both sorts of
    error. That gives 0.35(5), and they agree if they differ by under two standard errors.
    """
    # Electron neutrinos, and all kinds, as SNO counted them.
    some, all_ = measured("1.76(10)", "sno-2002"), measured("5.09(64)", "sno-2002")
    arrived = middle(some) / middle(all_)
    spread = arrived * _errors.together(
        exact("0.10") / exact("1.76"), exact("0.64") / exact("5.09")
    )

    # The share of the time that the sort with a definite mass is an electron
    # neutrino.
    expected = middle(_oscillation.share_12 * (1 - _oscillation.share_13))

    # A bound is three standard errors. That of the other share hardly counts.
    unsure = middle(_oscillation.share_12.error / 3)
    return abs(arrived - expected) < 2 * _errors.together(spread, unsure)


@theorem
def where_the_formula_for_tunnelling_stops():
    """Far hotter, protons hardly need to tunnel. Dense and cool gas changes what electrons do."""
    return tunnelling_rate.applies(protons, quantity("15.7e6 K")) and not (
        tunnelling_rate.applies(protons, quantity("100e6 K"))
    )
