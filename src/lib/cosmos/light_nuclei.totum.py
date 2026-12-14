"""How the first light nuclei were made, one reaction at a time.

When the universe was a few minutes old, it was cool enough for a neutron and a proton to stay
together, and still dense enough for what they made to meet again. `first_minutes` says how many
neutrons were left by then, and guesses that helium starts at one moment. Here nothing is guessed:
eleven reactions run forwards and backwards at once, at rates measured in laboratories, while space
grows and cools.

What comes out is the share of helium, and the traces of deuterium, helium-3, and lithium that were
left when everything was too thin to burn. The only number taken from the sky is how many nucleons
there are for each photon. It comes from the spots of the oldest light, 380,000 years later, so the
light nuclei that telescopes see are a test. Helium and deuterium pass it, and lithium does not. The
test is not quite free of nuclei, as the fit to those spots takes its helium from such reactions.

The rates are those of Serpico and others (2004). Their fit for deuterium with a proton has a plus
where a minus must be, in exp(-1.29043 / T^(1/3)). With a plus the two would fuse more often the
cooler it gets, though they push each other away. The older fit of Caughlan and Fowler (1988) tells
the two apart: from 0.1 to 1 billion kelvin a minus gives 11% to 21% less than it, and a plus gives
12 to 207 times as much. So a minus is used. That older fit was not read in its own paper.

Steps in time have no bound on their error. Steps half as long move helium by 2 parts in 10,000, and
the traces by 1%.
"""

from totum.units import middle

_constants = use("constants")
_k = _constants.boltzmann
_expansion = use("expansion")
_isotopes = use("isotopes")
_minutes = use("first_minutes")
_reactions = use("nuclear_reactions")
_statistical = use("statistical_mechanics")

# Units: an MeV, a second, and a cubic centimetre.
_MEV, _SECOND, _CC = quantity("1 MeV"), quantity("1 s"), quantity("1 cm^3")

# Where the rates come from. They are fits to measured cross sections, for a gas of a given heat.
_SERPICO = "Serpico et al., JCAP 12 (2004) 010, arXiv:astro-ph/0408076, appendix C"
_COOKE = "Cooke, Pettini, and Steidel, ApJ 855, 102 (2018)"
_PLANCK = "Planck 2018 results VI (arXiv:1807.06209), eq. 24"

# Deuterium for each hydrogen atom, in clouds of gas that stars have hardly touched.
deuterium_seen = measured("2.527(30)e-5", _COOKE)

# The weight of ordinary matter, next to what would make space flat at 100 km/s for each Mpc. It
# comes from the spots in the oldest light. `first_minutes.baryons_per_photon` would not do here, as
# it was chosen to explain the light nuclei.
matter_seen = measured("0.02237(15)", _PLANCK)

# Each nucleus with the number of states that its spin gives it, from the spins in `nuclides`.
_neutron, _proton = _isotopes.nucleus(0, 1), _isotopes.isotope(H, 1)
_deuteron, _triton = _isotopes.isotope(H, 2), _isotopes.isotope(H, 3)
_helion, _alpha = _isotopes.isotope(He, 3), _isotopes.isotope(He, 4)
_lithium, _beryllium = _isotopes.isotope(Li, 7), _isotopes.isotope(Be, 7)
nuclei = (_neutron, _proton, _deuteron, _triton, _helion, _alpha, _lithium, _beryllium)
_STATES = (2, 2, 3, 2, 2, 1, 4, 4)


def _sum(x, factors):
    """Add up powers of x, each with its factor, from x^0 on."""
    total = exact(0)
    for factor in reversed(factors.split()):
        total = total * x + exact(factor)
    return total


def _charged(slope, factors):
    """Two charges that tunnel together: T^(-2/3) exp(-slope / T^(1/3)) times a sum of thirds."""

    def rate(t, third, half):
        """The rate at t billion kelvin, with the third and half powers of t."""
        return exp(-exact(slope) / third) / third**2 * _sum(third, factors)

    return rate


def _hydrogen_burns(t, third, half):
    """Tritium and deuterium give a neutron and helium-4."""
    wide = exp(-exact("1.34274") / third - exact("0.233098") * t**2) / third**2
    peak = exact("6.22657e8") * exp(-exact("0.567854") * log(t) - exact("0.497116") / t)
    return peak + wide * _sum(
        t,
        "-8.11449e7 2.23153e9 -2.94397e9 1.87645e9 -6.05116e8 9.51966e7 -5.29011e6",
    )


def _helion_burns(t, third, half):
    """Helium-3 and deuterium give a proton and helium-4."""
    wide = exp(-exact("1.45406") / third - exact("0.00623408") * t**2) / third**2
    peak = exact("3.10384e8") * exp(-exact("0.121595") * log(t) - exact("1.6191") / t)
    return peak + wide * _sum(
        third,
        "-3.13359e7 1.14185e8 1.75002e8 -6.20511e8 -1.75134e9 5.27922e9 "
        "-1.87822e9 -3.32382e9 2.03463e9 6.56428e8 -4.95421e8 "
        "-1.77029e8 1.53089e8 -2.51653e7",
    )


def _beryllium_catches(t, third, half):
    """Beryllium-7 catches a neutron and gives a proton and lithium-7."""
    low = exact("2.28294e7") * exp(-exact("0.0503518") / t) / half**3
    return -low + _sum(
        half,
        "6.8423e9 -1.4988e10 1.76749e10 -1.05769e10 2.6622e9 2.74476e8 "
        "-3.35616e8 7.64252e7 -5.93091e6",
    )


def _helium_meets(fall, width, factors):
    """Helium-4 that catches a light nucleus and sheds light."""

    def rate(t, third, half):
        """The rate at t billion kelvin."""
        return exp(-exact(fall) * t) / half / (1 + exact(width) * t) ** 3 * _sum(t, factors)

    return rate


# What meets, what comes out, and how often, as N_A <cross section * speed> in cm^3/s. All are from
# the same paper, as functions of the temperature in billions of kelvin, and of its third and half
# power. The second has a minus where the paper has a plus, as the top of this program explains.
_REACTIONS = (
    # A neutron and a proton make deuterium.
    (
        (_neutron, _proton),
        (_deuteron,),
        lambda t, third, half: (
            44060
            * _sum(
                half,
                "1 0.106597 -2.75037 4.62949 -3.52204 1.34596 -0.209351",
            )
        ),
    ),
    # Deuterium and a proton make helium-3.
    (
        (_deuteron, _proton),
        (_helion,),
        _charged(
            "1.29043",
            "-15.7097 126.821 -206.509 -721.914 2120.73 -369.613 173.239 127.838 100.688 -77.3717",
        ),
    ),
    # Two deuterons make a neutron and helium-3.
    (
        (_deuteron, _deuteron),
        (_neutron, _helion),
        _charged(
            "1",
            "-1.84664e6 1.22986e7 -1.3761e7 -6.11628e7 1.3329e8 "
            "-1.24333e7 -2.72404e7 8.52947e6 2.2519e6 -2.31204e6 -294342 "
            "911550 -252211",
        ),
    ),
    # Two deuterons make a proton and tritium.
    (
        (_deuteron, _deuteron),
        (_proton, _triton),
        _charged(
            "1.06765",
            "-5.85032e6 5.23171e7 -1.70199e8 2.32242e8 -1.18812e8 5.28874e7 -9.85542e6",
        ),
    ),
    # Tritium and deuterium make a neutron and helium-4.
    ((_triton, _deuteron), (_neutron, _alpha), _hydrogen_burns),
    # Helium-3 and deuterium make a proton and helium-4.
    ((_helion, _deuteron), (_proton, _alpha), _helion_burns),
    # Helium-3 and a neutron make a proton and tritium.
    (
        (_helion, _neutron),
        (_proton, _triton),
        lambda t, third, half: (
            10**8
            * _sum(
                half,
                "7.06494 -4.92737 6.73321 -13.6597 17.1812 -6.62993 -4.53677 4.83495 -1.22167",
            )
        ),
    ),
    # Beryllium-7 and a neutron make a proton and lithium-7.
    ((_beryllium, _neutron), (_proton, _lithium), _beryllium_catches),
    # Helium-3 and helium-4 make beryllium-7.
    (
        (_helion, _alpha),
        (_beryllium,),
        _helium_meets(
            "0.481029",
            "1.17918",
            "0.0000461656 -0.000460361 -0.0216009 "
            "0.0696278 7.34661 -95.1232 391.131 -187.237 86.1115 -21.6302 "
            "3.60069 -0.343228 0.0181067 -0.000356815",
        ),
    ),
    # Tritium and helium-4 make lithium-7.
    (
        (_triton, _alpha),
        (_lithium,),
        _helium_meets(
            "8.4e-7",
            "1.78617",
            "0.0946142 -4.92731 99.359 -989.812 4368.45 "
            "931.936 -391.079 159.231 -34.4076 3.3919 0.0175562 -0.0362534 "
            "0.00311188 -0.0000871447",
        ),
    ),
    # Lithium-7 and a proton make two helium-4.
    (
        (_lithium, _proton),
        (_alpha, _alpha),
        _charged(
            "7.7339",
            "-8.96541e7 3.86917e8 4.97213e8 -2.58516e8 2.64448e7 "
            "-1.29464e6 -2.68313e7 -1.09411e8 9.98996e7",
        ),
    ),
)


def _prepared(before, after, rate):
    """What a reaction needs at every temperature: its energy, and how the states compare."""
    # Where each nucleus is in `nuclei`, and the energy freed, in MeV.
    places = [tuple(nuclei.index(x) for x in side) for side in (before, after)]
    freed = middle(_reactions.energy_freed(before, after) / _MEV)

    # The states after, over those before.
    states = exact(1)
    for side, way in zip(places, (1, -1), strict=True):
        for x in side:
            states *= exact(_STATES[x]) ** way

        # Two that are alike can be swapped without any change, so half as many pairs count.
        if len(side) == 2 and side[0] == side[1]:
            states /= exact(2) ** way

    # One nucleus made: light carries the energy off, and light splits it again.
    # Two made: the reverse goes by their masses to the power 3/2.
    if len(after) == 1:
        light = middle(before[0].mass * before[1].mass / after[0].mass)
        weight = None
    else:
        light = None
        ratio = before[0].mass * before[1].mass / (after[0].mass * after[1].mass)
        weight = middle(ratio * sqrt(ratio))
    return (*places, rate, freed, states, light, weight)


# Every reaction, prepared once.
_prepared_reactions = [_prepared(*reaction) for reaction in _REACTIONS]

# Avogadro's number, to turn rates per mole into rates per pair.
_avogadro = _constants.avogadro * quantity("1 mol")

# From 200 keV down to 10 keV in 36 rows, and the tables once they are made.
_HOT, _COLD = exact("1/5"), exact("1/100")
_ROWS = 36
_STEP = log(_HOT / _COLD) / _ROWS
_tables = {}


def _table(families):
    """The plasma from 200 keV to 10 keV, in rows that are 9% apart, as logarithms."""
    if families not in _tables:
        rows = []
        for i in range(_ROWS + 1):
            # The temperature of this row, in MeV, and the plasma there.
            t = middle(_HOT * exp(-_STEP * i)) if i < _ROWS else _COLD
            now = _minutes.conditions(t * _MEV, families)
            rows.append(
                tuple(
                    middle(log(x))
                    for x in (
                        now.neutrinos / _MEV,
                        now.growth * _SECOND,
                        now.into_protons * _SECOND,
                        # Without its steep part, which a line between two rows would miss.
                        now.into_neutrons * _SECOND * exp(_gap / t),
                    )
                )
            )
        _tables[families] = rows
    return _tables[families]


def _between(rows, cooled):
    """The plasma after the logarithm of the temperature fell by this, between two rows."""
    # Which row, and how far towards the next.
    at = middle(cooled / _STEP).value
    i = min(int(at), _ROWS - 1)
    part = at - i
    here, there = rows[i], rows[i + 1]

    # A straight line between the logarithms of the two rows.
    neutrinos, *rates = (exp(a + part * (b - a)) for a, b in zip(here, there, strict=True))

    # Space grows as the neutrinos cool. The light is warmed a little by the last electron pairs.
    return neutrinos, *rates, middle((here[0] - there[0]) / _STEP)


def _speeds(rows, cooled, ratio):
    """Every rate at one moment, in events for each unit of the logarithm of the temperature.

    For each reaction it gives what meets, what comes out, and the rates forwards and backwards.
    Backwards follows from the balance that both would reach: more energy freed makes it rarer.
    """
    t = _HOT * exp(-cooled)
    neutrinos, growth, out, back, cooling = _between(rows, cooled)

    # The time it takes to cool by one unit of the logarithm.
    time = cooling / growth

    # The nucleons thin out with space, as the neutrinos do, and end at `ratio` for each photon. The
    # neutrinos then are cooler than the light by (4/11)^(1/3).
    photons = _photons_at_one_mev * neutrinos**3 * 11 / 4
    crowd = ratio * photons

    # The heat in kelvin, and in billions of kelvin with its third and half
    # powers.
    heat = t * _MEV / _k
    billions = heat / quantity("1e9 K")
    third, half = exp(log(billions) / 3), sqrt(billions)
    powers = []
    for before, after, rate, freed, states, light, weight in _prepared_reactions:
        # Pairs that meet per second, then per unit of cooling.
        meet = rate(billions, third, half) / _avogadro
        forwards = meet * crowd * time
        if light is None:
            backwards = forwards * states * weight * exp(-freed / t)
        else:
            parted = _statistical.parted(light, freed * _MEV, heat, states)
            backwards = meet * parted * _CC * time
        powers.append((before, after, forwards, backwards))

    # Neutrons decay, and protons turn back, as in `first_minutes`.
    return powers, out * time, back * exp(-_gap / t) * time


# Photons per cm^3 at 1 MeV, and how much heavier a neutron is, in MeV.
_photons_at_one_mev = middle(_minutes.photon_crowd(_MEV) * _CC)
_gap = middle(_minutes.mass_difference / _MEV)


def _changes(amounts, speeds):
    """How fast each amount changes, and how that depends on each of the others."""
    powers, decays, returns = speeds
    count = len(amounts)
    change = [exact(0)] * count
    slopes = [[exact(0)] * count for _ in range(count)]

    def flow(sources, targets, rate):
        """Move amounts from `sources` to `targets` at this rate."""
        # Two that are alike meet half as often as two that differ.
        if len(sources) == 2 and sources[0] == sources[1]:
            rate = rate / 2

        # How fast they meet, and how that changes with each of them.
        whole = rate
        for x in sources:
            whole = whole * amounts[x]
        by = {}
        for i, x in enumerate(sources):
            rest = rate
            for other in sources[:i] + sources[i + 1 :]:
                rest = rest * amounts[other]
            by[x] = by.get(x, 0) + rest

        # The sources lose what the targets gain.
        for side, sign in ((sources, -1), (targets, 1)):
            for x in side:
                change[x] += sign * whole
                for y, slope in by.items():
                    slopes[x][y] += sign * slope

    # Each reaction both ways, then the decay of neutrons and its reverse.
    for before, after, forwards, backwards in powers:
        flow(before, after, forwards)
        flow(after, before, backwards)
    flow((0,), (1,), decays)
    flow((1,), (0,), returns)
    return change, slopes


def _solved(rows):
    """Solve linear equations, each a list of factors and then the right side, by elimination.

    No rows are swapped. What leaves one nucleus arrives at others, so the largest number in each
    column is on the diagonal, or close to it, and the division is safe.
    """
    count = len(rows)

    # Clear each column below the diagonal.
    for i in range(count):
        pivot = rows[i]
        for row in rows[i + 1 :]:
            if row[i] == 0:
                continue
            part = row[i] / pivot[i]
            for j in range(i + 1, count + 1):
                if pivot[j] != 0:
                    row[j] -= part * pivot[j]

    # Then work back up from the last row.
    found = [exact(0)] * count
    for i in reversed(range(count)):
        rest = rows[i][count] - sum(rows[i][j] * found[j] for j in range(i + 1, count))
        found[i] = rest / rows[i][i]
    return found


# Reactions that race back and forth would upset a plain step in time. So each step asks for amounts
# that are right at its end, in two stages (Alexander, 1977), which is good to second order.
_EARLY = 1 - 1 / sqrt(2)


def _stage(start, guess, speeds, step):
    """One stage: the amounts at its end, by Newton's way on the changes."""
    change, slopes = _changes(guess, speeds)
    count = len(start)
    rows = [
        [(1 if i == j else 0) - step * slopes[i][j] for j in range(count)]
        + [start[i] + step * change[i] - guess[i]]
        for i in range(count)
    ]
    return [middle(x + dx) for x, dx in zip(guess, _solved(rows), strict=True)]


def _count_nucleons(matter):
    """How many nucleons there are for each photon, from their weight today."""
    # The weight that would make space flat at 100 km/s per Mpc.
    flat = _expansion.critical_density(quantity("100 km/s") / _expansion.megaparsec)

    # A quarter of the mass is helium, which weighs 0.7% less than the hydrogen it was made of.
    each = 1 / (exact("0.75") / _proton.mass + 4 * exact("0.25") / _alpha.mass)

    # Photons per volume today.
    light = _minutes.photon_crowd(_k * _expansion.background_temperature)
    return matter * flat / each / light


# Nucleons per photon, from the weight of ordinary matter that Planck saw.
nucleons_per_photon = _count_nucleons(matter_seen)


def _number(name, given):
    """The number that was given, which may be written as text."""
    try:
        return given if isinstance(given, Quantity) else exact(given)
    except ChemError:
        raise ChemError(f"`{name}` must be a number, not {given!r}") from None


def burn(families=3, ratio=None, until=None, careful="0.4"):
    """Follow the nuclei from 200 keV down to a temperature, and say how many of each are left.

    `ratio` is how many nucleons there are for each photon today, from Planck if not given, and
    `until` is 10 keV if not given, when nearly all burning is over. A step ends before any of the
    four most common nuclei changes by about the share `careful`.

    The ratio may go from 1e-11 to 1e-9. With steps a quarter as long, no nucleus moves by more than
    2% at either end. At 1e-8 hardly any deuterium is left, less than the error of the steps.

    Gives the amounts for each nucleon, by name, and the share of the mass that is helium-4. Each is
    the middle value and has no bound. The doubt about the rates moves deuterium by 1.6%, helium-3
    by 3%, and lithium by 8%, as the paper with the rates says, and the steps in time add 1%.
    """
    ratio = middle(_number("ratio", nucleons_per_photon if ratio is None else ratio))
    careful = exact(_number("careful", careful))
    if not exact("0.01") <= careful <= 1:
        raise ChemError(f"`careful` is a share from 0.01 to 1, not {careful}")
    if not exact("1e-11") <= ratio <= exact("1e-9"):
        raise ChemError(
            f"the nucleons for each photon must be from 1e-11 to 1e-9, as about 6e-10 are seen, "
            f"and not {ratio}"
        )
    until = _COLD * _MEV if until is None else until
    if not _COLD * _MEV <= until < _HOT * _MEV:
        raise ChemError(
            f"the nuclei are followed from 200 keV down to 10 keV, not to {until.show('keV')}"
        )
    rows = _table(families)

    # It starts with the neutrons and protons of `first_minutes` at 200 keV, and
    # nothing else.
    neutrons = _minutes.neutron_share(_HOT * _MEV, families)
    amounts = [neutrons, 1 - neutrons] + [exact(0)] * 6

    # How far the logarithm of the temperature falls, and the first and longest
    # steps.
    end = middle(log(_HOT * _MEV / until))
    cooled, step, longest = exact(0), exact("1/100"), exact("1/10")
    steps = 0
    while cooled < end:
        step = min(step, end - cooled)

        # Two stages: the first ends early in the step, the second at its end.
        early = middle(_EARLY * step)
        first = _stage(amounts, amounts, _speeds(rows, cooled + early, ratio), early)
        ahead = [
            middle(x + (y - x) * (1 - _EARLY) / _EARLY) for x, y in zip(amounts, first, strict=True)
        ]
        last = _stage(ahead, first, _speeds(rows, cooled + step, ratio), early)

        # The largest change of neutrons, deuterium, tritium, or helium-3.
        jump = max(abs(last[i] - amounts[i]) / (amounts[i] + exact("1e-5")) for i in (0, 2, 3, 4))

        # Too large: try again with a shorter step.
        if jump > 2 * careful:
            step = middle(step * max(exact("0.3"), careful / jump))
            continue

        # Keep it, and let the next step grow if this one changed little.
        amounts, cooled, steps = last, middle(cooled + step), steps + 1
        wanted = 2 if jump * 2 < careful else careful / jump
        step = middle(min(longest, step * min(exact(2), exact("0.9") * wanted)))
    return thing(
        "first nuclei",
        neutrons=amounts[0],
        protons=amounts[1],
        deuterium=amounts[2],
        tritium=amounts[3],
        helium_3=amounts[4],
        helium_4=amounts[5],
        lithium=amounts[6],
        beryllium=amounts[7],
        helium_share=4 * amounts[5],
        steps=steps,
    )


# The nuclei with three neutrino families and Planck's nucleons per photon.
_usual = burn()


def _for_each_proton(made):
    """Deuterium, helium-3, and lithium next to hydrogen, once all that decays has decayed.

    Tritium turns into helium-3, and beryllium-7 into lithium-7.
    """
    return (
        made.deuterium / made.protons,
        (made.tritium + made.helium_3) / made.protons,
        (made.lithium + made.beryllium) / made.protons,
    )


@theorem
def every_reaction_keeps_its_nucleons_and_charge():
    """Every reaction keeps the number of nucleons and the charge."""

    def held(side):
        """The nucleons and the charge of one side of a reaction."""
        return sum(x.mass_number for x in side), sum(x.protons for x in side)

    return all(held(before) == held(after) for before, after, _ in _REACTIONS)


@theorem
def no_nucleon_is_lost_on_the_way():
    """The eight amounts still add up to one nucleon for each that there was at the start."""
    made = _usual
    held = (
        made.neutrons
        + made.protons
        + 2 * made.deuterium
        + 3 * (made.tritium + made.helium_3)
        + 4 * made.helium_4
        + 7 * (made.lithium + made.beryllium)
    )
    return abs(held - 1) < exact("1e-12")


@theorem
def shorter_steps_hardly_change_anything():
    """Steps half as long move helium by under 1 part in 1000, and the traces by under 2%."""
    fine = burn(careful="0.2")
    gaps = [
        abs(one / other - 1)
        for one, other in zip(_for_each_proton(_usual), _for_each_proton(fine), strict=True)
    ]
    return (
        fine.steps > exact("1.5") * _usual.steps
        and abs(_usual.helium_share / fine.helium_share - 1) < exact("0.001")
        and all(gap < exact("0.02") for gap in gaps)
    )


@theorem
def hot_deuterium_is_in_balance():
    """At 100 keV it is as rare as `first_minutes` says from that balance alone, to 1%.

    Photons split it as fast as it forms, and the two programs work that out on their own. The last
    electron pairs had not yet given all their heat to the light. So there were fewer photons than
    later, and 1.22 times as many nucleons for each as today.
    """
    t = quantity("100 keV")
    made = burn(until=t)

    # Nucleons per photon at 100 keV, before the last pairs warmed the light.
    then = nucleons_per_photon * (_minutes.conditions(t, 3).neutrinos / t) ** 3 * 11 / 4
    expected = _minutes.deuterium_per_neutron(t, then, made.protons)
    return abs(made.deuterium / made.neutrons / middle(expected) - 1) < exact("0.01") and (
        exact("1.2") < middle(then / nucleons_per_photon) < exact("1.25")
    )


@theorem
def a_quarter_of_the_mass_became_helium():
    """It is 0.2424, and 0.245(3) is seen in gas that stars have hardly touched.

    Small effects are left out: charges that act on the decay, heavy protons that recoil, and
    neutrinos that are still warmed a little. Others found that they add 1.84% (Pitrou and others,
    arXiv:1909.12046, table 2), which gives 0.2468. With them it has to be within one error.
    """
    seen, found = _minutes.observed_helium, _usual.helium_share
    return agrees(found, seen) and abs(found * exact("1.0184") - middle(seen)) < exact("0.003")


@theorem
def the_deuterium_left_over_is_what_is_seen():
    """It is 2.5 for every 100,000 hydrogen atoms, and 2.527(30) is seen.

    The rates are known to a few percent, and so is this: newer ones give 2.45 (Pitrou and others).
    """
    return agrees(_for_each_proton(_usual)[0], deuterium_seen)


@theorem
def deuterium_weighs_ordinary_matter():
    """The more nucleons there were, the more of it burned. A tenth more leaves 15% less.

    The paper with the rates goes from 2.63 to 2.44 when the weight goes from 0.022 to 0.023 (its
    tables 3 and 4), so deuterium falls by 1.69% for each 1% more nucleons, and by 15% for a tenth.
    The last digit of those two numbers leaves 14% to 16%.

    So it tells how much ordinary matter there is, and agrees with the oldest light, which shows
    it in another way. It is about a sixth of all the matter that pulls, so most of that is
    something else.
    """
    more = burn(ratio=nucleons_per_photon * exact("1.1"))
    left = _for_each_proton(more)[0] / _for_each_proton(_usual)[0]
    return exact("0.84") < left < exact("0.86")


@theorem
def three_times_too_much_lithium_is_made():
    """It should be 4.5 for every 10^10 hydrogen atoms, and old stars have 1.6(3). Nobody knows why.

    Nearly all of it is made as beryllium-7, which catches an electron much later.
    """
    found = _for_each_proton(_usual)[2]
    return (
        found > _minutes.lithium_seen
        and found > exact("2.5") * middle(_minutes.lithium_seen)
        and _usual.beryllium > 10 * _usual.lithium
    )


@theorem
def another_program_found_the_same_traces():
    """The paper with the rates gives 2.44(4), 1.01(3), and 4.9(4), at a weight of 0.023 (table 3).

    That is deuterium and helium-3 for each 100,000 hydrogen atoms, and lithium for each 10^10. The
    errors are what the doubt about the rates does. It follows many more reactions, and the eleven
    here come within one such error.
    """
    # At a weight of 0.023, as in the paper.
    found = _for_each_proton(burn(ratio=_count_nucleons(exact("0.023"))))
    given = ("2.44e-5", "0.04e-5"), ("1.01e-5", "0.03e-5"), ("4.9e-10", "0.4e-10")
    return all(abs(x - exact(y)) < exact(error) for x, (y, error) in zip(found, given, strict=True))


@theorem
def a_fourth_kind_of_neutrino_would_show():
    """Each kind makes space grow faster, so more neutrons are left. A fourth gives 0.255.

    The review says 0.013 more helium for each kind, which is over four errors of what is seen.
    """
    more = burn(4).helium_share - _usual.helium_share
    return abs(more - exact("0.013")) < exact("0.001")


@theorem
def temperatures_out_of_reach_are_refused():
    """Following the nuclei below 10 keV, to 5 keV, is refused."""
    try:
        burn(until=quantity("5 keV"))
    except ChemError:
        return True
    return False
