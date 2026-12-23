"""Long chains of units: how big a coil is, how stiff rubber is, and how long chains grow.

A chain of N bonds, each of length b, bends and turns as heat shakes it, so its two ends are
never a fixed distance apart. Only the average of the squared distance, <R^2>, is fixed, and
the rest follows from it: a chain with nothing but its own turning has <R^2> = N b^2 (the
freely-jointed chain); a chain whose bonds keep their angle is stiffer; a chain that cannot
cross itself swells; a chain pulled straight pulls back, because a stretched chain has fewer
shapes (entropy), and a net of such chains is rubber; and chains built by joining units grow
to a length that depends on how far the joining has gone.

Every count here is exact. The random walks are followed step by step through all of their
places at once, with whole-number counts, so none is a sample. Measured numbers say where they
come from.
"""

from fractions import Fraction
from functools import cache as _cache
from math import comb as _choose

use("sources")

_constants = use("constants")
_k, _avogadro = _constants.boltzmann, _constants.avogadro
_calculus = use("calculus")
_counting = use("counting")
_probability = use("probability")
_statistical = use("statistical_mechanics")
_diffusion = use("diffusion")

# Where the measured numbers below come from.
# P. J. Flory, Pure Appl. Chem. 26, 309 (1971), table 3, polymethylene at 140 C

# The ways a walk can step on a line, a square sheet, and a cubic lattice.
_LINE = ((1,), (-1,))
_SQUARE = ((1, 0), (-1, 0), (0, 1), (0, -1))
_CUBE = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))


def _printed(text):
    """A number as it is printed in a docstring here, with its unit if it has one.

    Its last digit is rounded, so it stands for half a unit of that digit either way.
    """
    number, _, unit = text.partition(" ")
    half = exact("0.5") / 10 ** len(number.partition(".")[2])
    if not unit:
        return Quantity(exact(number), error=half, measured=True)
    one = quantity(f"1 {unit}")
    return Quantity(exact(number) * one.value, one.dimension, half * one.value, measured=True)


def _reads(value, text):
    """The value is the number printed in `text`, to the error of its sources and the rounding.

    The two together are what `agrees` is told to allow, so that a value with a wide error is
    held to the digits, and is not turned away for being wide. Nothing else is allowed.
    """
    printed = _printed(text)
    return agrees(value, printed, within=Quantity(value.error + printed.error, value.dimension))


def _positive_steps(steps):
    """Refuse a number of steps that is not a whole number of 1 or more."""
    if steps != int(steps) or steps < 1:
        raise ChemError(f"the number of steps must be a whole number of 1 or more: it is {steps}")


def _square_length(place):
    """The squared distance of a place from the start, in lattice steps."""
    return sum(x * x for x in place)


# ----------------------------------------------------------------------------------------------
# The chain with nothing but its own turning


def ideal_size_squared(steps, bond):
    """The average squared distance between the ends of a freely-jointed chain: N b^2.

    Each bond points anywhere, whatever the last one did. So any two different bonds point
    the same way as often as the opposite way, and their product averages to zero. Only each
    bond with itself is left, b^2 each, N times.
    """
    _counting.no_truth_values(steps=steps)
    _positive_steps(steps)
    return steps * bond**2


def ideal_size(steps, bond):
    """The root of the average squared distance between the ends: b times the root of N."""
    _counting.no_truth_values(steps=steps)
    return sqrt(ideal_size_squared(steps, bond))


@_cache
def _lattice_walks(steps, directions, dimension, /):
    """Follow every walk of `steps` steps along `directions` at once, with whole-number counts.

    Each place holds how many walks end there, and each step moves every one of them. The result
    is the average squared distance, as an exact fraction, in lattice steps.
    """
    here = {(0,) * dimension: 1}
    for _ in range(steps):
        after = {}
        for place, count in here.items():
            for step in directions:
                to = tuple(a + b for a, b in zip(place, step, strict=True))
                after[to] = after.get(to, 0) + count
        here = after
    return Fraction(sum(c * _square_length(p) for p, c in here.items()), sum(here.values()))


def _followed_walks(steps, bond):
    """Take every walk of N steps of length b on a cubic lattice, and average its squared length."""
    _positive_steps(steps)
    return _lattice_walks(steps, _CUBE, 3) * bond**2


# Held against all 6^N walks on a cubic lattice, up to N = 12, which is over two billion of them.
@reduction(
    of=_followed_walks,
    tried=[(1, quantity("1 nm")), (5, quantity("0.154 nm")), (12, quantity("2 nm"))],
    within=0,
)
def ideal_chain_squared(steps, bond):
    """A chain whose bonds turn freely has an average squared end-to-end distance of N b^2."""
    _counting.no_truth_values(steps=steps)
    return ideal_size_squared(steps, bond)


# ----------------------------------------------------------------------------------------------
# A chain with a fixed angle between bonds


def _turn_is_a_turn(size_squared, steps, bond, cosine):
    """The cosine of the angle between one bond and the next is above -1 and below 1."""
    return -1 < cosine < 1


def characteristic_ratio(cosine):
    """The ratio <R^2> / (N b^2) of a long freely-rotating chain: (1 + c) / (1 - c).

    `cosine` is c, the average cosine of the angle between a bond and the next one. It is 1/3 for
    bonds at the tetrahedral angle, which turn 70.5 degrees from one to the next. A real chain is
    stiffer than this; see `real_ratio`.
    """
    if not -1 < cosine < 1:
        raise ChemError(f"the cosine must be above -1 and below 1: it is {cosine}")
    return (1 + cosine) / (1 - cosine)


@law(when=_turn_is_a_turn)
def freely_rotating_chain(size_squared, steps, bond, cosine):
    """A bond remembers the one before it as c per bond, so <R^2> grows with a cut-off.

    With c = <u_i . u_j> for neighbours, two bonds k apart are correlated by c^k, and adding
    those up gives <R^2> = N b^2 [(1 + c) / (1 - c) - 2 c (1 - c^N) / (N (1 - c)^2)].
    """
    _counting.no_truth_values(steps=steps)
    _positive_steps(steps)
    ratio = characteristic_ratio(cosine) - 2 * cosine * (1 - cosine**steps) / (
        steps * (1 - cosine) ** 2
    )
    return agrees(size_squared, steps * bond**2 * ratio)


@_cache
def _persistent_walk(steps, stay, /):
    """Follow every walk on a cubic lattice that goes on in its direction with chance `stay`.

    It never turns back. Otherwise it picks one of the four sideways directions, each with the
    same chance. The next step then has an average of `stay` times the last in the direction of
    the last, and nothing sideways. The result is the exact average squared distance, in steps.
    """
    here = {((0, 0, 0), None): Fraction(1)}
    for _ in range(steps):
        after = {}
        for (place, last), chance in here.items():
            for step in _CUBE:
                if last is None:
                    odds = Fraction(1, 6)
                elif step == last:
                    odds = stay
                elif step == tuple(-x for x in last):
                    continue
                else:
                    odds = (1 - stay) / 4
                to = tuple(a + b for a, b in zip(place, step, strict=True))
                after[to, step] = after.get((to, step), 0) + chance * odds
        here = after
    return sum(chance * _square_length(place) for (place, _), chance in here.items())


def real_ratio(size_squared, steps, bond):
    """The ratio <R^2> / (N b^2) of a measured chain, which is 1 for the freely-jointed chain."""
    return size_squared / ideal_size_squared(steps, bond)


# ----------------------------------------------------------------------------------------------
# A chain that cannot cross itself


def self_avoiding_walks(steps):
    """Count the walks of N steps on a square sheet that never visit a place twice.

    Returns how many there are, and the sum of the squared distances of their ends. Each walk is
    followed to the end, one by one. The counts are the numbers of OEIS A001411.
    """
    _counting.no_truth_values(steps=steps)
    _positive_steps(steps)
    return _count_self_avoiding(steps)


@_cache
def _count_self_avoiding(steps):
    """The count and the sum of squared distances, as `self_avoiding_walks` says."""
    count, total = 0, 0
    visited = {(0, 0)}

    def extend(place, left):
        """Add every walk that goes on from `place` for `left` more steps."""
        nonlocal count, total
        if left == 0:
            count += 1
            total += _square_length(place)
            return
        for dx, dy in _SQUARE:
            to = (place[0] + dx, place[1] + dy)
            if to not in visited:
                visited.add(to)
                extend(to, left - 1)
                visited.remove(to)

    extend((0, 0), steps)
    return count, total


def avoiding_size_squared(steps):
    """The average squared distance, in steps, of the N-step walks that never cross themselves."""
    _counting.no_truth_values(steps=steps)
    count, total = self_avoiding_walks(steps)
    return Fraction(total, count)


def size_exponent(small, large, size_squared):
    """The exponent nu with which a size grows, read from two numbers of steps: R ~ N^nu.

    `size_squared` takes a number of steps, and gives <R^2> at it. Then
    nu = ln(<R^2>(large) / <R^2>(small)) / (2 ln(large / small)).
    """
    return log(size_squared(large) / size_squared(small)) / (2 * log(exact(large) / small))


def flory_exponent(dimension):
    """The exponent nu = 3 / (d + 2) that Flory found, from where a swollen chain rests."""
    _counting.no_truth_values(dimension=dimension)
    _flory_dimension(dimension)
    return Fraction(3, dimension + 2)


def _flory_dimension(dimension):
    """Refuse a dimension that is not a whole number of 1 or more."""
    if dimension != int(dimension) or dimension < 1:
        raise ChemError(f"the dimension must be a whole number of 1 or more: it is {dimension}")


def swelling_energy(size, steps, bond, excluded_volume, dimension):
    """The free energy of a swollen chain in units of kT, in the form that Flory used.

    The first term is the cost of stretching a chain to a size R: R^2 / (N b^2). The second is the
    cost of squeezing: N^2 v / R^d, which is how often two of the N units meet in the volume R^d,
    when each excludes a volume v from the others. Factors of order one are left out of both, as
    Flory did, so only the exponent that follows has a meaning, and not the number in front.
    """
    _counting.no_truth_values(steps=steps, dimension=dimension)
    return size**2 / (steps * bond**2) + steps**2 * excluded_volume / size**dimension


def _swollen(size_squared, steps, bond, excluded_volume, dimension):
    """The dimension is a whole number from 1 to 4, and the chain is swollen beyond N^(1/2) b."""
    _counting.no_truth_values(steps=steps, dimension=dimension)
    if dimension != int(dimension) or not 1 <= dimension <= 4:
        return False
    (_, swollen) = _flory_numbers(steps, bond, excluded_volume, dimension)
    return swollen


def _flory_numbers(steps, bond, excluded_volume, dimension):
    """R^(d+2) at rest, and whether that is above the ideal one, (N b^2)^((d+2)/2)."""
    at_rest = exact(dimension) / 2 * excluded_volume * bond**2 * steps**3
    return at_rest, at_rest**2 >= (steps * bond**2) ** (dimension + 2)


@law(
    when=_swollen,
    source=(
        "Flory, J. Chem. Phys. 17, 303 (1949), doi:10.1063/1.1747243; Arovas, Thermodynamics "
        "and Statistical Mechanics, §6.6, Polymers"
    ),
)
def flory_size(size, steps, bond, excluded_volume, dimension):
    """The size R of a swollen chain rests where its energy is lowest: R^(d+2) = (d/2) v b^2 N^3.

    So R grows as N^(3 / (d + 2)). It needs a dimension from 1 to 4, where the chain does not
    cross itself, and an excluded volume large enough that the chain is swollen beyond its ideal
    size. Above 4 dimensions chains seldom meet and the ideal size is right.
    """
    at_rest, _ = _flory_numbers(steps, bond, excluded_volume, dimension)
    return agrees(size ** (dimension + 2), at_rest)


# ----------------------------------------------------------------------------------------------
# A chain that is pulled: rubber


def spring_force(extension, steps, bond, temperature, dimension):
    """The pull of a chain stretched to an end-to-end distance R: d k T R / (N b^2).

    It comes from the entropy only. The number of shapes falls as exp(-d R^2 / (2 N b^2)), so the
    free energy is d k T R^2 / (2 N b^2) and its slope is this force. Nothing here resists
    through the bonds, so the force rises in proportion to the temperature: a hot chain pulls back
    harder.
    """
    _counting.no_truth_values(steps=steps, dimension=dimension)
    _positive_steps(steps)
    return dimension * _k * temperature * extension / (steps * bond**2)


def _count_chains_pulled(extension, steps, bond, temperature, dimension):
    """Count the shapes of a chain on a line at two lengths, and read the pull from the loss."""
    _positive_steps(steps)
    if dimension != 1:
        raise ChemError(f"the shapes can be counted on a line only: the dimension is {dimension}")

    # Ends at a distance R = (2 k - N) b can be reached in C(N, k) ways. For R between two such
    # ends, the pull is T times the fall of the entropy, k ln C, from one end to the next, over
    # the 2 b between them.
    up = (steps + (extension / bond).value - 1) / 2
    if up != int(up) or not 0 <= up < steps:
        raise ChemError(f"{extension} is not between two ends that {steps} steps can reach")
    more = _statistical.entropy_of_count(_choose(steps, int(up)))
    fewer = _statistical.entropy_of_count(_choose(steps, int(up) + 1))
    return temperature * (more - fewer) / (2 * bond)


def _not_taut(extension, steps, bond, temperature, dimension):
    """The chain is stretched to less than a quarter of its full length, N b."""
    _counting.no_truth_values(steps=steps, dimension=dimension)
    return 4 * abs(extension) < steps * bond


# Held against the counted shapes of a chain on a line, for 50 and 100 steps.
@reduction(
    of=_count_chains_pulled,
    tried=[
        (quantity("5 nm"), 50, quantity("1 nm"), quantity("300 K"), 1),
        (quantity("-11 nm"), 100, quantity("1 nm"), quantity("300 K"), 1),
        (quantity("21 nm"), 100, quantity("1 nm"), quantity("400 K"), 1),
    ],
    within=exact("0.02"),
    when=_not_taut,
)
def entropic_pull(extension, steps, bond, temperature, dimension):
    """A chain pulled to a length R, short of taut, pulls back with d k T R / (N b^2)."""
    return spring_force(extension, steps, bond, temperature, dimension)


def shear_modulus(chains, temperature):
    """The stiffness of rubber against shear, G = n k T, for n chains in each volume."""
    return chains * _k * temperature


def youngs_modulus(chains, temperature):
    """The stiffness of rubber against pulling, E = 3 G, since rubber keeps its volume."""
    return 3 * shear_modulus(chains, temperature)


def pulled_energy(stretch, chains, temperature):
    """The free energy in each volume of a rubber stretched to `stretch` times its length.

    Its chains follow the stretch, so each chain's ends move by that factor along the pull and
    by its inverse root across it, in a way that keeps the volume: n k T (s^2 + 2 / s - 3) / 2.
    """
    return chains * _k * temperature * (stretch**2 + 2 / stretch - 3) / 2


def _well_below_taut(stress, stretch, chains, temperature, steps):
    """The strands are not taut: 16 times the stretch squared is below their number of steps."""
    return 16 * stretch**2 < steps


@law(
    when=_well_below_taut,
    source="Treloar, Trans. Faraday Soc. 39, 36 (1943), doi:10.1039/TF9433900036",
)
def rubber_stress(stress, stretch, chains, temperature, steps):
    """A stretched rubber pulls back with n k T (s - 1 / s^2), for each area of its section.

    This is the slope of the energy in `pulled_energy`. It holds while the chains between joins
    stay short of taut, which is when a strand of `steps` steps is stretched to under a quarter
    of its full length, its ideal size being N^(1/2) b times the stretch.
    """
    return agrees(stress, chains * _k * temperature * (stretch - stretch**-2))


def strand_density(parts, joiner_mass, specific_volume):
    """The moles of strands in each volume of rubber joined by `parts` per hundred of a joiner.

    The joiner is a mass of `parts` for each 100 of rubber, and each molecule of it makes one
    join, which gives two strands. `specific_volume` is the volume of rubber for each mass.
    """
    return 2 * parts / (100 * joiner_mass * specific_volume)


# ----------------------------------------------------------------------------------------------
# Chains that grow by joining


def _extent(extent):
    """Refuse an extent of reaction that is not from 0 up to, but not including, 1."""
    if not 0 <= extent < 1:
        raise ChemError(
            f"the extent of reaction must be from 0 up to but not including 1: it is {extent}"
        )


def _short_of_all(length, extent):
    """The extent of reaction is at least 0 and below 1, so every chain is still of a size."""
    return 0 <= extent < 1


def mean_length(extent):
    """The average number of units in a chain after a share p of the groups has joined: 1 / (1 - p).

    Each joining takes two chains and makes one. With N units at first, N p joinings leave
    N (1 - p) chains (Carothers, 1936).
    """
    _extent(extent)
    return 1 / (1 - exact(extent))


@law(
    when=_short_of_all,
    source="Carothers, Trans. Faraday Soc. 32, 39 (1936), doi:10.1039/TF9363200039",
)
def carothers(length, extent):
    """The average length is 1 / (1 - p), for units with two ends that join without making rings."""
    return length == mean_length(extent)


def extent_needed(length):
    """The share of groups that must have joined to reach an average length: 1 - 1 / X."""
    if length < 1:
        raise ChemError(f"a chain has at least 1 unit: the length is {length}")
    return 1 - 1 / exact(length)


def chance_of_length(units, extent):
    """The share of the chains that have exactly this many units, in Flory's most probable form.

    A chain has `units - 1` joins, each with chance p, and then an end, with chance 1 - p.
    """
    _counting.no_truth_values(units=units)
    _extent(extent)
    return exact(extent) ** (units - 1) * (1 - exact(extent))


def weight_of_length(units, extent):
    """The share of the mass in chains of exactly this many units: x p^(x-1) (1 - p)^2."""
    _counting.no_truth_values(units=units)
    _extent(extent)
    return units * exact(extent) ** (units - 1) * (1 - exact(extent)) ** 2


def spread_of_lengths(extent):
    """The mass-average length over the number-average length, which is 1 + p.

    It is 1 if every chain has one length, and 2 when nearly everything has joined.
    """
    _extent(extent)
    return 1 + exact(extent)


def _joined_up(units, links):
    """Follow the links, each from one unit to the next, and return the chains as lengths.

    A link says that the end of one unit joins the start of another. A set of links with a closed
    loop has no start to count from, and is refused, because it makes a ring.
    """
    after = dict(links)
    starts = set(range(units)) - set(after.values())
    lengths = []
    for first in starts:
        length, at = 1, first
        while at in after:
            at = after[at]
            length += 1
        lengths.append(length)
    return lengths if sum(lengths) == units else None


def joined_chains(units, joins):
    """Make every set of `joins` links among `units` units, and keep the ones that make no ring.

    A link takes the end of one unit to the start of a different one, and each end and each start
    is used once. Returns a list of the lengths of the chains of each set.
    """
    _counting.no_truth_values(units=units, joins=joins)
    if joins >= units:
        raise ChemError(f"{units} units cannot make {joins} joins without a ring")
    found = []

    def grow(links, done_ends, done_starts, first):
        """Add a link after the last one, keeping ends in order so that no set is counted twice."""
        if len(links) == joins:
            chains = _joined_up(units, links)
            if chains is not None:
                found.append(chains)
            return
        for end in range(first, units):
            if end in done_ends:
                continue
            for start in range(units):
                if start != end and start not in done_starts:
                    grow(
                        [*links, (end, start)],
                        done_ends | {end},
                        done_starts | {start},
                        end + 1,
                    )

    grow([], frozenset(), frozenset(), 0)
    return found


def _line_of_joins(units, extent):
    """The exact number of chains of each length, on average, for units in a row.

    Go through all 2^(units - 1) ways in which the gaps between neighbours are joined or not, and
    give each the chance of p for each joined gap and 1 - p for each left open.
    """
    average = {}
    for pattern in range(2 ** (units - 1)):
        chance, length = Fraction(1), 1
        lengths = []
        for gap in range(units - 1):
            if pattern >> gap & 1:
                chance *= extent
                length += 1
            else:
                chance *= 1 - extent
                lengths.append(length)
                length = 1
        lengths.append(length)
        for one in lengths:
            average[one] = average.get(one, 0) + chance
    return average


# ----------------------------------------------------------------------------------------------
# What is known and measured


# The characteristic ratio of polyethylene (polymethylene) at 140 C, measured in two ways. Flory
# worked out the first from the thickness of dilute solutions in a solvent that does not swell
# it (the viscosity of a theta solvent); the second is neutron scattering from a melt of chains
# with all one length.
polyethylene_ratio_by_viscosity = measured("6.7(3)", "flory-1971")
polyethylene_ratio_by_scattering = measured("7.8(4)", "han-jaffe-yoon-1997")

# The exponent of self-avoiding walks in three dimensions, which comes from walks of up to 33
# million steps, and is not from an experiment. Flory's 3/5 is above it.
three_dimensional_exponent = measured("0.587597(7)", "clisby-2010")


@theorem
def a_freely_jointed_chain_has_ends_a_root_of_its_length_apart():
    """Every walk of N steps on a cubic lattice is followed, for each N up to 12.

    The average squared distance is N for each. The same counting on a line and a square sheet
    gives N too, so it does not depend on the lattice.
    """
    return all(
        _lattice_walks(n, _CUBE, 3) == n
        and _lattice_walks(n, _SQUARE, 2) == n
        and _lattice_walks(n, _LINE, 1) == n
        for n in range(1, 13)
    ) and ideal_chain_squared(7, quantity("1 nm")) == 7 * quantity("1 nm^2")


@theorem
def a_walk_blind_to_its_past_agrees_with_diffusion():
    """The walk on a line of `diffusion` has the same squared distance, N, as the chain."""
    steps = 20
    chances = _diffusion.walk(steps)
    return _probability.chances_add_to_one(chances) and sum(
        p * x**2 for x, p in chances.items()
    ) == _lattice_walks(steps, _LINE, 1)


@theorem
def the_formula_for_a_freely_rotating_chain_is_exact_at_each_length():
    """Walks that go on in their direction with chance 1/3 and never turn back are all followed.

    The average squared distance of each, up to 7 steps, is the formula, written out to the
    last digit. It is the chain with bonds at the tetrahedral angle, whose neighbours have a
    cosine of 1/3. The cosine of a lattice walk is its chance of going on.
    """
    bond = quantity("1 nm")
    return all(
        freely_rotating_chain(_persistent_walk(n, exact("1/3")) * bond**2, n, bond, exact("1/3"))
        and freely_rotating_chain(
            _persistent_walk(n, exact("1/10")) * bond**2, n, bond, exact("1/10")
        )
        for n in range(1, 8)
    ) and not freely_rotating_chain.applies(bond**2, 3, bond, 1)


@theorem
def a_chain_at_the_tetrahedral_angle_is_twice_the_ideal_size():
    """A long chain whose bonds keep an angle of 109.5 degrees and turn freely has C = 2."""
    return characteristic_ratio(exact("1/3")) == 2 and characteristic_ratio(0) == 1


@theorem
def real_polyethylene_is_far_stiffer_than_a_freely_rotating_chain():
    """It measures near 7, about three times as big, since a bond prefers to lie trans to the last.

    With the error, it is over two and a half times as big.

    The two ways of measuring agree with each other, and neither is near 2. The ratio is for
    the longest chains, which is why it carries no number of steps.
    """
    free = characteristic_ratio(exact("1/3"))
    # The two may differ by what their errors add up to, and by no more.
    errors = polyethylene_ratio_by_viscosity.error + polyethylene_ratio_by_scattering.error
    return (
        agrees(polyethylene_ratio_by_viscosity, polyethylene_ratio_by_scattering, within=errors)
        and polyethylene_ratio_by_viscosity > exact("5/2") * free
        and polyethylene_ratio_by_scattering > exact("5/2") * free
    )


@theorem
def a_polyethylene_chain_of_10000_bonds_is_about_40_nanometres_across():
    """A chain of 10000 bonds of 0.154 nm and a ratio near 7 has ends about 40 nm apart.

    With the error of the ratio, as the library bounds it (three standard uncertainties, and the
    bound of a root is not halved), that is 40 nm to 5 nm, against 15 nm for the freely-jointed
    chain. The claim is that the size reads 40 nm to the error of its source and the rounding of
    the digits printed here.
    """
    size = sqrt(polyethylene_ratio_by_viscosity * ideal_size_squared(10000, quantity("0.154 nm")))
    return _reads(size, "40 nm") and ideal_size(10000, quantity("0.154 nm")) == 100 * quantity(
        "0.154 nm"
    )


@theorem
def squares_counted_walk_by_walk_are_the_known_counts():
    """Every self-avoiding walk of up to 10 steps on a square sheet is followed, one by one.

    The numbers are those of OEIS A001411: 4, 12, 36, 100, 284, 780, 2172, 5916, 16268, 44100.
    """
    known = (4, 12, 36, 100, 284, 780, 2172, 5916, 16268, 44100)
    return all(self_avoiding_walks(n)[0] == c for n, c in enumerate(known, start=1))


@theorem
def a_chain_that_cannot_cross_itself_grows_faster_than_a_root():
    """Its size grows as N^nu with nu near 3/4, and an ideal chain has exactly 1/2.

    From 6 to 10 steps, and 7 to 11, the counted walks give an exponent of 0.72 and 0.72, and 0.5
    for the ideal chain. Walks this short still show a wobble between even and odd lengths, and
    their exponent is still creeping up, so this does not fix it to 3/4. It shows the exponent is
    well above 1/2, as Flory said, and below the 3/4 that is exact on a sheet (Nienhuis, 1982, as
    `flory_is_exact_in_one_two_and_four_dimensions_and_off_in_three` says). Both ends come from
    theory: they were not chosen from the counts. The counts show no more than that, and no error
    of the finite walks is budgeted: there is no source for it here.
    """
    ideal = size_exponent(6, 10, lambda n: exact(n))
    avoiding = (
        size_exponent(6, 10, avoiding_size_squared),
        size_exponent(7, 11, avoiding_size_squared),
    )
    return agrees(ideal, exact("1/2")) and all(
        flory_exponent(4) < nu < flory_exponent(2) for nu in avoiding
    )


@theorem
def a_swollen_chain_rests_where_flory_says():
    """The slope of the free energy is 0 at the size of `flory_size`, in 2 and in 3 dimensions.

    In 2 dimensions with N = 4 units, b = 1 nm, and v = 4 nm^2, R^4 = 4^3 * 4 nm^4, and R = 4 nm.
    In 3 dimensions with v = 1/3 nm^3, R^5 = 1.5 * 4^3 / 3 nm^5, and R = 2 nm.
    """
    nm = quantity("1 nm")

    def rests(size, volume, dimension):
        """Whether the slope of the energy is 0 at `size`, against the slope of one term."""
        slope = _calculus.slope(lambda r: swelling_energy(r, 4, nm, volume, dimension), size)
        pull = 2 * size / (4 * nm**2)
        return agrees(slope, 0 * pull, within=pull / 10**9) and flory_size(
            size, 4, nm, volume, dimension
        )

    return rests(4 * nm, 4 * nm**2, 2) and rests(2 * nm, exact("1/3") * nm**3, 3)


@theorem
def a_swollen_chain_in_a_range_has_a_size_that_grows_as_flory_says():
    """In a plane, 16 times more steps gives 16^(3/4) = 8 times the size."""
    nm = quantity("1 nm")

    def size_at(steps):
        """R at `steps` in a plane, from R^4 = v b^2 N^3, and v = 4 nm^2 (so N = 4 gives 4 nm)."""
        return sqrt(sqrt(4 * nm**2 * nm**2 * steps**3))

    return (
        size_at(4) == 4 * nm
        and size_at(64) == 32 * nm
        and agrees(size_at(16 * 4) / size_at(4), exact(8))
        and flory_exponent(2) == Fraction(3, 4)
    )


@theorem
def flory_is_exact_in_one_two_and_four_dimensions_and_off_in_three():
    """His exponent 3/(d+2) is 1 on a line, 3/4 on a sheet, and 1/2 in four dimensions.

    These are the exact values, the second proved by Nienhuis in 1982 and the last the ideal one.
    In 3 dimensions it gives 3/5, and the best estimate is 0.5876, so Flory's is 2% too high, and
    the match in 2 dimensions is generally put down to two errors that cancel (his squeezing
    term is too crude, and so is his stretching term).
    """
    flory = flory_exponent(3)
    return (
        flory_exponent(1) == 1
        and flory_exponent(2) == Fraction(3, 4)
        and flory_exponent(4) == Fraction(1, 2)
        and not agrees(flory, three_dimensional_exponent)
        and flory > three_dimensional_exponent
        and _reads(flory / three_dimensional_exponent - 1, "0.02")
    )


@theorem
def flory_size_needs_a_swollen_chain_and_a_dimension_to_four():
    """In 5 dimensions, or where the chain is not swollen, `flory_size` is refused, not false."""
    nm = quantity("1 nm")
    return (
        flory_size.applies(4 * nm, 4, nm, 4 * nm**2, 2)
        and not flory_size.applies(4 * nm, 4, nm, 4 * nm**5, 5)
        and not flory_size.applies(nm, 4, nm, quantity("0.01 nm^2"), 2)
    )


@theorem
def a_stretched_chain_pulls_back_harder_when_hot():
    """Its force is proportional to the temperature and to the stretch: 3 k T R / (N b^2).

    A chain of 100 bonds of 0.5 nm that is stretched to 2 nm at 300 K pulls with 1 pN or so.
    """
    nm = quantity("1 nm")
    pull = spring_force(2 * nm, 100, nm / 2, quantity("300 K"), 3)
    hot = spring_force(2 * nm, 100, nm / 2, quantity("600 K"), 3)
    return (
        agrees(hot, 2 * pull)
        and agrees(spring_force(4 * nm, 100, nm / 2, quantity("300 K"), 3), 2 * pull)
        and _reads(pull, "1.0 pN")
        and entropic_pull.applies(5 * nm, 50, nm, quantity("300 K"), 1)
        and not entropic_pull.applies(40 * nm, 50, nm, quantity("300 K"), 1)
    )


@theorem
def the_force_is_the_slope_of_the_entropy_cost():
    """The free energy d k T R^2 / (2 N b^2) has the slope of `spring_force`, at 3 extensions."""
    nm, temperature = quantity("1 nm"), quantity("300 K")

    def energy(r):
        """The free energy of a chain of 100 bonds of 0.5 nm in 3 dimensions."""
        return 3 * _k * temperature * r**2 / (2 * 100 * (nm / 2) ** 2)

    return all(
        agrees(_calculus.slope(energy, r * nm), spring_force(r * nm, 100, nm / 2, temperature, 3))
        for r in (exact("0.5"), 1, 3)
    )


@theorem
def a_rubber_stretches_with_the_stress_of_its_energy():
    """The stress n k T (s - 1/s^2) is the slope of the energy, from 1/2 to 3 times the length.

    At a small stretch it gives a pull of 3 G for each unit of strain, which is E = 3 G. At 1.1 it
    is 9% under that, which is why Young's modulus is a limit and not a rate.
    """
    chains, temperature = quantity("1e26 m^-3"), quantity("300 K")

    def stress(s):
        return chains * _k * temperature * (s - s**-2)

    def slope_matches(s):
        """Whether the stress is the slope of the energy, and the law holds for 400-step strands."""
        return agrees(
            _calculus.slope(lambda x: pulled_energy(x, chains, temperature), exact(s)),
            stress(exact(s)),
        ) and rubber_stress(stress(exact(s)), exact(s), chains, temperature, 400)

    strain = exact("1/1000")
    return (
        all(slope_matches(s) for s in (exact("1/2"), exact("11/10"), 3))
        and abs(stress(1 + strain) / strain / (3 * shear_modulus(chains, temperature)) - 1) < strain
        and youngs_modulus(chains, temperature) == 3 * shear_modulus(chains, temperature)
        and rubber_stress.applies(0, 3, chains, temperature, 400)
        and not rubber_stress.applies(0, 6, chains, temperature, 400)
    )


@theorem
def natural_rubber_is_stiffer_than_its_crosslinks_predict_by_a_few_percent():
    """Dicumyl peroxide joins natural rubber, and each molecule of it makes two strands.

    From the mass of peroxide in the rubber (1 part per 100), its molar mass 270.38 g/mol, and
    the volume that a gram of rubber fills (1.1074 cm^3), G = n k T gives a rise of the modulus with
    temperature. Wood measured that rise, 592.5 Pa per K for each part per hundred, with the
    energy part of the modulus (which does not rise with temperature) taken out. It is 6.7% above
    this prediction. Wood puts the excess down to entanglements that act as extra joins, and says
    that his data cannot tell this from a flaw in the count of joins. The theory is the simplest
    one, with nothing fitted, and the gap is left standing.

    The count of strands does not use the modulus, and the modulus does not use the count.
    """
    rate = measured("5.925(1)e2 Pa K^-1", "wood-1973")
    volume = measured("1.1074(1) cm^3/g", "wood-1973")
    strands = strand_density(1, quantity("270.38 g/mol"), volume) * _avogadro
    predicted = shear_modulus(strands, quantity("1 K")) / quantity("1 K")
    excess = rate / predicted - 1
    return (
        _reads(predicted, "555.35 Pa/K")
        and not agrees(rate, predicted)
        and excess > 0
        and _reads(excess, "0.067")
    )


@theorem
def joining_units_in_every_way_leaves_one_chain_for_each_join_not_made():
    """Every way of making 0 to 4 links among 6 units that makes no ring is built, and counted.

    Each is followed from its start. 6 units with k joins make 6 - k chains, which is Carothers'
    count, and the average length is then 1 / (1 - p) with p = k / 6.
    """

    def holds(joins):
        """Whether each set of links makes 6 - joins chains, with an average of 1 / (1 - p)."""
        sets = joined_chains(6, joins)
        extent = Fraction(joins, 6)
        return len(sets) > 0 and all(
            len(chains) == 6 - joins
            and sum(chains) == 6
            and Fraction(6, len(chains)) == mean_length(extent)
            for chains in sets
        )

    return all(holds(k) for k in range(5))


@theorem
def a_chain_of_a_hundred_units_needs_99_in_100_groups_joined():
    """An average of 100 units needs p = 0.99, and 10 units need 0.9: nearly all must react."""
    return (
        extent_needed(100) == exact("0.99")
        and extent_needed(10) == exact("0.9")
        and mean_length(exact("0.99")) == 100
        and carothers.applies(100, exact("0.99"))
        and not carothers.applies(1, 1)
    )


@theorem
def units_in_a_row_make_flory_s_most_probable_distribution():
    """In a row of 12 units, with each gap joined by chance 9/10, all 2048 patterns are counted.

    The average number of chains with x units is then exactly (1 - p) p^(x-1) [2 + (11 - x)(1 - p)],
    the 2 coming from the two ends of the row. Far from the ends it is Flory's (1 - p) p^(x-1), for
    each place a chain could start.
    """
    p = exact("9/10")
    units = 12
    average = _line_of_joins(units, p)

    def formula(x):
        return (1 - p) * p ** (x - 1) * (2 + (units - x - 1) * (1 - p))

    return all(average[x] == formula(x) for x in range(1, units)) and average[units] == p ** (
        units - 1
    )


@theorem
def flory_s_shares_add_up_and_mass_leans_to_longer_chains():
    """The numbers of chains add to 1 and the masses add to 1, up to a tail of known size.

    For p = 9/10 and lengths up to 400, the tail left over is below 1e-17 for numbers and
    below 1e-15 for masses. The mean length is 10, 1 / (1 - p), and the mass-average length is
    19, so the ratio is 1.9, the 1 + p of `spread_of_lengths`. At p = 99/100 it is 1.99.
    """
    p = exact("9/10")
    top = 400
    numbers = sum(chance_of_length(x, p) for x in range(1, top + 1))
    masses = sum(weight_of_length(x, p) for x in range(1, top + 1))
    mean = sum(x * chance_of_length(x, p) for x in range(1, top + 1))
    heavy = sum(x * weight_of_length(x, p) for x in range(1, top + 1))
    return (
        0 < 1 - numbers < exact("1e-17")
        and 0 < 1 - masses < exact("1e-15")
        and 0 < mean_length(p) - mean < exact("1e-15")
        and 0 < (1 + p) / (1 - p) - heavy < exact("1e-12")
        and abs(heavy / mean - spread_of_lengths(p)) < exact("1e-10")
        and spread_of_lengths(exact("0.99")) == exact("1.99")
        and spread_of_lengths(0) == 1
    )


# How a chain moves. A chain of beads joined by the entropic springs above, each bead dragged by
# the liquid around it with friction zeta, relaxes mode by mode (Rouse 1953). Mode p bends the
# chain into p half-waves; its stiffness falls as p^2 / N^2, so the slowest mode, the whole
# chain turning over, takes a time that grows as N^2. When the liquid's flow carries the beads
# along with one another (Zimm 1956) the coil moves as one ball and the time grows as R^3, that
# is N^(3/2) for an ideal chain; and among long chains entangled with one another, which can
# only slide along their own tube (de Gennes 1971), it grows as N^3.


def _rouse_springs(beads):
    """The springs of a free chain of `beads`, as a matrix in whole numbers: each bead is pulled
    toward its neighbours, so a row reads -1, 2, -1, with 1 on the diagonal at the two ends."""
    rows = []
    for n in range(beads):
        row = [0] * beads
        for m in (n - 1, n + 1):
            if 0 <= m < beads:
                row[n] += 1
                row[m] -= 1
        rows.append(row)
    return rows


def rouse_time(friction_, beads, bond, temperature, mode):
    """The relaxation time of mode `mode` of a Rouse chain of `beads`, each pair `bond` apart
    on average: zeta b^2 / (3 k T lambda_p), with lambda_p = 4 sin^2(p pi / 2N) the p-th
    stiffness of the chain's springs."""
    stiffness = 4 * sin(pi * mode / (2 * beads)) ** 2
    return friction_ * bond**2 / (3 * _k * temperature * stiffness)


def longest_rouse_time(friction_, beads, bond, temperature):
    """The Rouse time of a long chain, zeta N^2 b^2 / (3 pi^2 k T): the slowest mode, which
    turns the whole chain over: `rouse_time` for mode 1 when 4 sin^2(pi / 2N) is (pi / N)^2."""
    return friction_ * beads**2 * bond**2 / (3 * pi**2 * _k * temperature)


def chain_spread_rate(friction_, beads, temperature):
    """How fast the middle of a Rouse chain spreads: k T / (N zeta), the rate of one bead that
    drags N times as much."""
    return _diffusion.spread_rate(temperature, beads * friction_)


def _a_rouse_chain(time, friction_, beads, bond, temperature, mode):
    """The friction, bond, and temperature are above zero; the chain has at least two beads,
    and the mode is a whole number from 1 to one less than the number of beads."""
    return (
        friction_ > quantity("0 kg/s")
        and bond > quantity("0 m")
        and temperature > quantity("0 K")
        and isinstance(beads, int)
        and beads >= 2
        and isinstance(mode, int)
        and 1 <= mode < beads
    )


@law(
    when=_a_rouse_chain,
    source=(
        "Rouse, J. Chem. Phys. 21, 1272 (1953), doi:10.1063/1.1699180; in the form of Tamm and "
        "Polovnikov, Dynamics of polymers: classic results and recent developments, eq. 42, "
        "arXiv:1707.09885; Doi and Edwards, The Theory of Polymer Dynamics (1986), chapter 4"
    ),
)
def rouse_modes(time, friction_, beads, bond, temperature, mode):
    """The relaxation time of each bending mode of a chain of beads and springs, dragged by a
    liquid that does not carry its flow from bead to bead, agrees with `rouse_time`.

    Approximate: the liquid is still, so it holds for chains in a melt of short chains, or for
    a dilute chain only when the flow between its beads is screened; and the chain may not be
    tangled with others, which a melt of long chains is.
    """
    return agrees(time, rouse_time(friction_, beads, bond, temperature, mode))


# How the slowest time and the spread of the whole chain grow with its length N, for each kind
# of motion: (time exponent, spread exponent).
_GROWTH = {
    "rouse": (exact(2), exact(-1)),
    "zimm": (exact("3/2"), exact("-1/2")),
    "reptation": (exact(3), exact(-2)),
}


def _known_motion(time_ratio, spread_ratio, length_ratio, motion):
    """The motion is rouse, zimm, or reptation, and the ratios are above zero."""
    return motion in _GROWTH and time_ratio > 0 and spread_ratio > 0 and length_ratio > 0


@law(
    when=_known_motion,
    source=(
        "Tamm and Polovnikov, arXiv:1707.09885, eqs. 40, 99, and 128; Zimm, J. Chem. Phys. 24, "
        "269 (1956), doi:10.1063/1.1742462; de Gennes, J. Chem. Phys. 55, 572 (1971), "
        "doi:10.1063/1.1675789"
    ),
)
def longer_chains_are_slower(time_ratio, spread_ratio, length_ratio, motion):
    """When a chain is made `length_ratio` times longer, its slowest time grows and its spread
    rate falls by the powers of the length for its kind of motion: N^2 and 1/N for a Rouse
    chain, N^(3/2) and N^(-1/2) for a Zimm chain in a theta solvent, N^3 and N^(-2) for a
    chain that reptates.

    Approximate: only the powers are fixed, and each holds alone; real chains cross over from
    one to the next; the chains must be long, and for reptation many times the length between
    entanglements; and the measured viscosities of entangled melts grow nearer N^3.4 than N^3.
    """
    time_power, spread_power = _GROWTH[motion]
    scale = log(length_ratio)
    return agrees(time_ratio, exp(time_power * scale)) and agrees(
        spread_ratio, exp(spread_power * scale)
    )


@theorem
def a_three_bead_chain_bends_in_the_two_shapes_the_formula_gives():
    """The springs of three beads have the shapes (1, 0, -1), with stiffness 1, and (1, -2, 1),
    with stiffness 3; these are 4 sin^2(p pi / 6) for p = 1 and 2, so `rouse_time` gives each
    mode the time its stiffness sets."""
    springs = _rouse_springs(3)
    shapes = {1: (1, 0, -1), 2: (1, -2, 1)}

    def pulled(shape):
        return tuple(sum(a * x for a, x in zip(row, shape, strict=True)) for row in springs)

    zeta, b, t = quantity("1e-11 kg/s"), quantity("1 nm"), quantity("300 K")
    unit = zeta * b**2 / (3 * _k * t)
    return (
        pulled(shapes[1]) == tuple(1 * x for x in shapes[1])
        and pulled(shapes[2]) == tuple(3 * x for x in shapes[2])
        and rouse_modes(unit, zeta, 3, b, t, 1)
        and rouse_modes(unit / 3, zeta, 3, b, t, 2)
    )


@theorem
def a_long_chain_turns_over_in_zeta_n2_b2_over_3_pi2_kt():
    """For a hundred beads the slowest mode's time is the long-chain Rouse time to within a
    ten-thousandth, and in that time the chain's middle spreads over its own size: D tau_1 is
    N b^2 / (3 pi^2), the mean square size over 3 pi^2."""
    zeta, b, t = quantity("1e-11 kg/s"), quantity("1 nm"), quantity("300 K")
    slowest = rouse_time(zeta, 100, b, t, 1)
    long = longest_rouse_time(zeta, 100, b, t)
    spread = chain_spread_rate(zeta, 100, t) * long
    return long < slowest < long * exact("1.0001") and agrees(
        spread, ideal_size_squared(100, b) / (3 * pi**2)
    )


@theorem
def a_chain_twice_as_long_is_slower_by_four_by_three_or_by_eight():
    """Doubling a chain makes its slowest time 4 times longer if it moves as a Rouse chain,
    2 root 2 if the liquid carries its flow, and 8 if it reptates; and it spreads 2, root 2,
    or 4 times more slowly. A chain crossing over from one kind of motion to the next has no
    single power, so the law does not take it."""
    law = longer_chains_are_slower
    return (
        law(4, exact("1/2"), 2, "rouse")
        and law(2 * sqrt(2), 1 / sqrt(2), 2, "zimm")
        and law(8, exact("1/4"), 2, "reptation")
        and not law(4, exact("1/2"), 2, "reptation")
        and not law.applies(4, exact("1/2"), 2, "crossover")
    )


@theorem
def a_chain_has_no_mode_that_bends_it_into_n_half_waves():
    """A chain of N beads has N - 1 bending modes; mode N, like mode 0, is refused."""
    zeta, b, t = quantity("1e-11 kg/s"), quantity("1 nm"), quantity("300 K")
    law = rouse_modes
    return law.applies(quantity("1 s"), zeta, 3, b, t, 2) and not law.applies(
        quantity("1 s"), zeta, 3, b, t, 3
    )


# The worm-like chain: a stiff thread with no bonds at all, only a bending stiffness, measured by
# its persistence length l_p, the distance over which its direction is forgotten.

_WORM = (
    "Marko and Siggia, Macromolecules 28, 8759 (1995), as given by Norris, The worm-like chain"
    " model at small and large stretch, arXiv:0707.3977 (2007), eqs. 1, 2, 9 and 11, and by"
    " Flyvbjerg, arXiv:cond-mat/0103417 (2001), eq. 2"
)


def worm_force(extension, contour, persistence, temperature):
    """Marko and Siggia's pull of a worm-like chain held at an extension z of its length L:
    F = (k T / l_p) (1 / (4 (1 - z/L)^2) - 1/4 + z/L)."""
    for name, value in (("contour", contour), ("persistence", persistence)):
        if not value > 0 * value:
            raise ChemError(f"the {name} length must be above zero: it is {value}")
    share = extension / contour
    if not 0 <= share < 1:
        raise ChemError(f"a chain can be held from 0 up to short of its length: {extension}")
    return _k * temperature / persistence * (1 / (4 * (1 - share) ** 2) - exact("1/4") + share)


def _short_of_straight(force, extension, contour, persistence, temperature):
    """The lengths and the temperature are above zero, and the chain is held from 0 up to short of
    its full length."""
    return (
        contour > 0 * contour
        and persistence > 0 * persistence
        and temperature > 0 * temperature
        and 0 <= extension / contour < 1
    )


@law(when=_short_of_straight, source=_WORM)
def marko_siggia(force, extension, contour, persistence, temperature):
    """A long worm-like chain, L much longer than l_p, held at extension z pulls with
    F l_p / (k T) = 1 / (4 (1 - z/L)^2) - 1/4 + z/L.

    It is an interpolation between the exact ends: at small stretch it is the spring
    3 k T z / (2 l_p L), the chain of Kuhn steps 2 l_p; near full stretch it rises as
    1 / (4 (1 - z/L)^2). Between, it differs from the exact worm-like chain by up to 17%
    (Flyvbjerg). A chain held at its full length or beyond is refused: the force there is
    infinite, and nothing in the model stretches the thread itself.
    """
    return agrees(force, worm_force(extension, contour, persistence, temperature))


@theorem
def the_worm_like_chain_starts_as_a_kuhn_spring_and_stiffens():
    """For every stretch 0 <= s < 1, the Marko-Siggia force minus the spring 3 s / 2 is
    s^2 (3 - 2 s) / (4 (1 - s)^2), never below zero: the chain is the Gaussian spring of
    `spring_force` with Kuhn steps 2 l_p at first, and only stiffer after. A 16 um piece of
    DNA-like thread with l_p = 50 nm held at a tenth of its length pulls with that spring
    to within a fifteenth."""
    s = unknown("stretch")
    with given(s >= 0, s < 1):
        pull = 1 / (4 * (1 - s) ** 2) - exact("1/4") + s
        excess = pull - 3 * s / 2
        shape = show(excess == s**2 * (3 - 2 * s) / (4 * (1 - s) ** 2))
        stiffer = show(excess >= 0)
    contour, persistence, warm = quantity("16 um"), quantity("50 nm"), quantity("300 K")
    held = contour / 10
    force = worm_force(held, contour, persistence, warm)
    steps = int((contour / (2 * persistence)).value)
    spring = spring_force(held, steps, 2 * persistence, warm, 3)
    return (
        shape
        and stiffer
        and spring < force < spring * exact("16/15")
        and marko_siggia(force, held, contour, persistence, warm)
        and not marko_siggia(spring / 2, held, contour, persistence, warm)
        and marko_siggia.applies(force, held, contour, persistence, warm)
        # Held at its full length, the thread would need an endless pull.
        and not marko_siggia.applies(force, contour, contour, persistence, warm)
    )
