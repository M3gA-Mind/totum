"""What happens when a heavy nucleus catches a neutron and splits.

It breaks into two lighter nuclei and throws out a few neutrons. The two parts have too many
neutrons to be stable, so each then turns neutrons into protons, step by step, for seconds to
years. A few of them throw out a neutron late, and these few make a reactor easy to steer.

A slow neutron that meets a nucleus may also just stay in it. How often each happens is measured,
as an area: a nucleus of 100 barns is hit as often as a disc of that size would be. All areas here
are for slow neutrons, at 2200 m/s.
"""

use("sources")

# Other programs of the library that this one builds on.
_binding = use("binding")
_decay = use("decay")
_isotopes = use("isotopes")
_particles = use("particles")
_probability = use("probability")
_reactions = use("nuclear_reactions")

# The barn, the unit of area for nuclei, and the speed of a slow neutron.
barn = quantity("1e-28 m^2")
slow_speed = quantity("2200 m/s")

# Where the measured areas come from.
# IAEA, Handbook of Nuclear Data for Safeguards, table A-5

# The heavy nuclei of reactors: uranium-235 splits, uranium-238 mostly keeps the
# neutron, and plutonium-239 is made from uranium-238 and splits too.
uranium_235, uranium_238 = _isotopes.isotope(U, 235), _isotopes.isotope(U, 238)
plutonium_239 = _isotopes.isotope(Pu, 239)

# How well each nucleus makes a slow neutron split it, or keeps it.
split_area = {uranium_235: measured("582.6(11)", "iaea-nuclear-data-safeguards") * barn}
capture_area = {
    uranium_235: measured("98.8(8)", "iaea-nuclear-data-safeguards") * barn,
    uranium_238: measured("2.683(12)", "iaea-nuclear-data-safeguards") * barn,
    C: measured("0.00350(7)", "neutron-news-1992") * barn,
    O: measured("0.00019(2)", "neutron-news-1992") * barn,
}

# How well it only bounces one off.
bounce_area = {
    U: measured("8.908(11)", "neutron-news-1992") * barn,
    C: measured("5.551(3)", "neutron-news-1992") * barn,
    O: measured("4.232(6)", "neutron-news-1992") * barn,
}

# How often uranium-235 throws out 0, 1, 2, ... neutrons at once: Holden and Zucker, report
# BNL-NCS-35513 (1984), table XXI. Rounding makes the table add up to 1.0000003.
_counted = [exact("0.0317223"), exact("0.1717071"), exact("0.3361991"), exact("0.3039695")]
_counted += [exact("0.1269459"), exact("0.0266793"), exact("0.0026322"), exact("0.0001449")]

# Each chance over their sum, so that the chances add up to exactly one.
neutrons_at_once = {number: chance / sum(_counted) for number, chance in enumerate(_counted)}

# The late neutrons of uranium-235: the half-life of each group, and its share of all neutrons
# (Keepin 1965). They come from parts such as bromine-87.
late_neutrons = [
    (quantity(half_life), exact(share))
    for half_life, share in (
        ("55.7 s", "0.00021"),
        ("22.7 s", "0.00142"),
        ("6.22 s", "0.00127"),
        ("2.30 s", "0.00257"),
        ("0.610 s", "0.00075"),
        ("0.230 s", "0.00027"),
    )
]


def _ways(heavy, rows):
    """Read the two parts, and work out how many neutrons are left over."""
    found = []

    # The nucleus took in one neutron, so its mass number is one more than
    # before.
    for (big, a), (small, b) in rows:
        parts = _isotopes.isotope(big, a), _isotopes.isotope(small, b)
        found.append((*parts, heavy.mass_number + 1 - a - b))
    return found


# A few of the hundreds of ways to split, all among the common ones. One part is nearly always
# heavier than the other.
ways_to_split = {
    uranium_235: _ways(
        uranium_235,
        [
            ((Ba, 141), (Kr, 92)),
            ((Xe, 140), (Sr, 94)),
            ((Cs, 140), (Rb, 93)),
            ((I, 137), (Y, 96)),
            ((Te, 134), (Zr, 99)),
            ((Ba, 144), (Kr, 90)),
        ],
    ),
    plutonium_239: _ways(
        plutonium_239,
        [
            ((Ba, 144), (Sr, 94)),
            ((Cs, 141), (Y, 96)),
            ((Xe, 138), (Zr, 99)),
            ((I, 135), (Nb, 102)),
            ((Te, 134), (Mo, 103)),
        ],
    ),
}


def energy_of(heavy, way):
    """The energy set free at once, from the mass that is gone."""
    # The nucleus and the neutron it caught, against the two parts and the loose
    # neutrons.
    first, second, neutrons = way
    before = [heavy, _particles.neutron]
    return _binding.energy_released(before, [first, second, *[_particles.neutron] * neutrons])


def steps_to_rest(part):
    """The nuclei that a part turns into, one neutron at a time, until one is stable."""
    # Each beta decay turns one neutron into a proton, until the nucleus no
    # longer decays.
    chain = [part]
    while not chain[-1].stable:
        chain.append(_decay.beta_decay(chain[-1]))
    return chain


def energy_later(way):
    """The energy that both parts set free on their way to rest. Neutrinos take some of it away."""
    # Every nucleus in each chain decays, except the stable one at the end.
    return sum(
        _decay.beta_energy(nucleus) for part in way[:2] for nucleus in steps_to_rest(part)[:-1]
    )


# The spread of the bell curve, in neutrons, that `likely_neutrons` uses for
# every nucleus.
_BELL = exact("1.08")


def likely_neutrons(mean):
    """The chances of 0, 1, 2, ... neutrons, from their mean alone.

    Terrell (Phys. Rev. 108, 783, 1957) found that they follow a bell curve of the same spread for
    every nucleus. Approximate: each chance is right to about 0.02.
    """
    # The height of the bell at 0 to 8 neutrons, scaled so that the chances add
    # up to one.
    heights = {n: exp(-((n - mean) ** 2) / (2 * _BELL**2)) for n in range(9)}
    total = sum(heights.values())
    return {n: height / total for n, height in heights.items()}


def dies_out(chances):
    """The chance that a chain started by one neutron ends by itself.

    `chances` says how many neutrons each neutron gives rise to. A chain dies if all of the chains
    that its first neutrons start do, so the chance is its own average power. Starting from 0,
    repeating this climbs to the answer.
    """
    # Repeat 200 times. Each round is cut to 15 decimal places, so the fractions
    # stay short.
    ended = exact(0)
    for _ in range(200):
        ended = sum(chance * ended**n for n, chance in chances.items())
        ended = round(getattr(ended, "value", ended) * 10**15) / 10**15
    return ended


@law
def split_is_complete(heavy, way):
    """The parts and loose neutrons add up to the nucleus and the neutron it caught."""
    first, second, neutrons = way

    # Protons are counted on both sides, and so are protons and neutrons
    # together.
    return (
        first.protons + second.protons == heavy.protons
        and first.mass_number + second.mass_number + neutrons == heavy.mass_number + 1
    )


@theorem
def nothing_is_lost_in_any_split():
    """Every way to split listed here keeps every proton and neutron, for both
    nuclei."""
    return all(
        split_is_complete(heavy, way) for heavy, ways in ways_to_split.items() for way in ways
    )


@theorem
def barium_141_is_four_steps_from_rest():
    """Hahn and Strassmann found barium in irradiated uranium in 1938, and could not believe it."""
    names = [nucleus.name for nucleus in steps_to_rest(_isotopes.isotope(Ba, 141))]
    return names == ["Ba-141", "La-141", "Ce-141", "Pr-141"]


@theorem
def a_split_frees_about_200_megaelectronvolts_in_all():
    """About 180 come at once and about 20 later, for these ways, averaged."""

    def mean(amounts):
        """The average of a list of amounts."""
        return sum(amounts) / len(amounts)

    def holds(heavy, ways):
        """The average energy, at once and later, falls in the claimed ranges
        for this nucleus."""
        at_once = mean([energy_of(heavy, way) for way in ways])
        later = mean([energy_later(way) for way in ways])
        return quantity("170 MeV") < at_once < quantity("200 MeV") and quantity(
            "15 MeV"
        ) < later < quantity("30 MeV")

    return all(holds(*case) for case in ways_to_split.items())


@theorem
def uranium_throws_out_2_4_neutrons_on_average():
    """Each split of uranium-235 frees 2.414 neutrons on average.

    That is more than one, so each split can cause more than one more: a chain
    reaction.
    """
    return _probability.chances_add_to_one(neutrons_at_once) and abs(
        _probability.mean(neutrons_at_once) - exact("2.414")
    ) < exact("0.001")


@theorem
def a_bell_curve_fits_the_number_of_neutrons():
    """Given only the mean, Terrell's bell curve gets each chance right to
    within 0.02."""
    curve = likely_neutrons(_probability.mean(neutrons_at_once))
    return all(abs(curve[n] - chance) < exact("0.02") for n, chance in neutrons_at_once.items())


@theorem
def a_chain_can_die_of_bad_luck():
    """If each neutron gives 0 or 2 with equal chance, every chain ends. At 2 in 3, half do."""
    # Each neutron gives rise to 0 or 2 others: equally often, or 2 twice as
    # often as 0.
    even, good = {0: exact("1/2"), 2: exact("1/2")}, {0: exact("1/3"), 2: exact("2/3")}
    return dies_out(even) > exact("0.98") and abs(dies_out(good) - exact("1/2")) < exact("1e-9")


@theorem
def late_neutrons_are_one_in_150():
    """They make the average neutron wait 0.08 s, a hundred times longer than its slowing takes."""
    # The share of all neutrons that come late, and their average wait, weighted
    # by share.
    shares = sum(share for _, share in late_neutrons)
    wait = sum(_decay.mean_life(half_life) * share for half_life, share in late_neutrons)
    return exact("1/160") < shares < exact("1/150") and (
        quantity("0.08 s") < wait < quantity("0.09 s")
    )


@theorem
def slowing_down_helps_uranium_235_win():
    """Only 1 atom in 139 is uranium-235, yet 55% of the slow neutrons caught make one split."""
    # In natural uranium, how often a slow neutron is caught by uranium-235 and
    # splits it, against how often it is kept by either isotope.
    share = uranium_235.abundance
    split = share * split_area[uranium_235]
    kept = share * capture_area[uranium_235] + (1 - share) * capture_area[uranium_238]

    # A fission neutron of 2 MeV needs over 100 hits with carbon-12 to slow to
    # 0.025 eV.
    return (
        exact("0.5") < split / (split + kept) < exact("0.6")
        and _reactions.hits_to_slow(12, quantity("2 MeV"), quantity("0.025 eV")) > 100
    )
