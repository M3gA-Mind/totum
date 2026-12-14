"""Why any two atoms pull on each other, worked out for hydrogen from Schrodinger's equation.

Two neutral atoms far apart should not feel each other: each cloud is round, so it has no field
outside. But the electron of each atom is somewhere at each moment, and so the atom is a small
dipole. Its field leans the other electron, and leaning together lowers the energy (London, 1930).
At a distance R, in Bohr radii, the pull is -C / R^6 hartrees.

`weak_attractions` finds such a C for charges on springs. Here it is found for real hydrogen. The
push between two dipoles along z is V = (x1 x2 + y1 y2 - 2 z1 z2) / R^3. On average over the round
atoms it is zero, and what is left is the second order: how much the two clouds gain by changing
shape together.

The change of shape is V times a sum of c_mn r1^m r2^n (Slater and Kirkwood, 1931; Pauling and
Beach, 1935). Any numbers c_mn give a C that is too small, as they miss some of the gain. How far
they are from obeying the equation says how much they can have missed at most, so C is caught
between two fractions. All integrals are whole numbers over powers of 2, and nothing is rounded.

The same works for one atom in a field, which gives how easily it leans, and for three atoms, whose
pulls do not just add up (Axilrod and Teller, 1943).

Approximate in three ways. The nuclei stand still. Terms in 1 / R^8 and beyond are left out, which
are 10% at 14 Bohr radii, and the clouds must not touch. And the field is taken to arrive at
once. Beyond some hundred Bohr radii it comes too late, and the pull falls as 1 / R^7 (Casimir and
Polder, 1948).
"""

from functools import cache as _cache
from itertools import pairwise as _pairwise
from itertools import product as _product
from math import factorial as _factorial

_constants = use("constants")
_hydrogen = use("hydrogen")
_variation = use("variation")

# --- One atom ---------------------------------------------------------------------------------
#
# A change of shape is a sum of z r^(m - 1) times the ground state e^(-r), and is kept as the list
# of its numbers for m = 1, 2, and so on.


def _mean(power):
    """The average of r to some power, from -1 up, in the ground state."""
    return exact(_factorial(power + 2)) / 2 ** (power + 1)


def _together(m, n):
    """The overlap of z r^(m - 1) and z r^(n - 1). The average of z^2 is a third of that of r^2."""
    return _mean(m + n) / 3


def _cost(m, n):
    """How much energy such a change costs, between two of them.

    For a factor g on the ground state it is the average of half the product of the two slopes.
    """
    return exact(m * n + 2) / 2 * _mean(m + n - 2) / 3


def _raised(m):
    """What the energy less that of the ground state makes of z r^(m - 1): pairs of m and a number.

    For a factor g it is -1/2 of the curvature of g, plus the slope of g along r.
    """
    found = [(m - 1, exact(m))]
    if m > 1:
        found.append((m - 2, -exact(m * (m + 1) - 2) / 2))
    return found


def _solve(rows, right):
    """The numbers x for which rows times x is right, exactly."""
    # Gauss-Jordan elimination: scale each row to put 1 on the diagonal, then
    # clear its column.
    rows = [[*row, y] for row, y in zip(rows, right, strict=True)]
    for k in range(len(rows)):
        rows[k] = [x / rows[k][k] for x in rows[k]]
        for i in range(len(rows)):
            if i != k and rows[i][k]:
                times = rows[i][k]
                rows[i] = [x - times * y for x, y in zip(rows[i], rows[k], strict=True)]
    return [row[-1] for row in rows]


def _terms(terms):
    """The powers to use. Ask before a cache is asked, as Python may take True for 1 there."""
    if not isinstance(terms, int) or isinstance(terms, bool) or not 1 <= terms <= 8:
        raise ChemError(f"the number of terms is a whole number from 1 to 8, not {terms!r}")
    return range(1, terms + 1)


def polarizability(terms=2):
    """How easily hydrogen leans in a field, in cubic Bohr radii: the dipole for each unit of it.

    It is never too large. Two terms already give the exact value, as more do not change it.
    """
    _terms(terms)
    return _polarizability(terms)


@_cache
def _polarizability(terms, /):
    """The polarizability with this many terms, remembered once found."""
    # The best change of shape balances its cost against the pull of the field,
    # z. In a field F the atom gains alpha F^2 / 2, so alpha is twice the gain
    # for each F^2.
    size = _terms(terms)
    pull = [_together(m, 1) for m in size]
    shape = _solve([[_cost(m, n) for n in size] for m in size], pull)
    return 2 * sum(map(_times, shape, pull, strict=True))


def _times(x, y):
    """The product of two numbers, for `map`."""
    return x * y


# --- Two atoms --------------------------------------------------------------------------------


@_cache
def _leaning_together(terms, /):
    """The best c_mn, in order, for each two powers m and n."""
    # Each term is a pair of powers (m, n), one for each atom.
    both = list(_product(_terms(terms), repeat=2))

    # The cost of changing both clouds at once: one atom pays, while the other
    # keeps its shape.
    rows = [
        [_cost(m, k) * _together(n, j) + _together(m, k) * _cost(n, j) for k, j in both]
        for m, n in both
    ]

    # The push between the two dipoles, z1 z2, measured on each term.
    pull = [_together(m, 1) * _together(n, 1) for m, n in both]
    return both, _solve(rows, pull), pull


# The pushes along x, y, and z add up as 1 + 1 + (-2)^2, and the x, y, and z of one electron are
# independent, so each gives the same.
_WAYS = 6


def london_constant(terms=4):
    """The least and the most that C can be for two hydrogen atoms, in hartrees times bohr^6.

    The least is what a change of shape with so many powers of each distance gains. For the most,
    see what is left of the equation that the best change obeys. To remove that could gain no more
    than its square over the least energy of a change.

    That energy is 3/4 of a hartree. The push, every term of the change, and so all that is left
    have a factor z1 z2, or x1 x2, or y1 y2. They change sign if either electron alone is mirrored,
    and the ground state does not. So none of it has an atom in its ground state, and the least
    that each atom can do instead is its second level, 3/8 of a hartree higher.
    """
    _terms(terms)
    return _london_constant(terms)


@_cache
def _london_constant(terms, /):
    """The two bounds on C with this many terms, remembered once found."""
    both, shape, pull = _leaning_together(terms)

    # The gain from the best change of shape: the lower bound.
    least = sum(map(_times, shape, pull, strict=True))

    # What is left of the equation, as a sum of z1 z2 r1^(m-1) r2^(n-1): first
    # the push itself, then what the energy, less the ground state's, does to
    # each term of the change.
    left = {(1, 1): exact(-1)}
    for (m, n), c in zip(both, shape, strict=True):
        for k, x in _raised(m):
            left[k, n] = left.get((k, n), 0) + c * x
        for k, x in _raised(n):
            left[m, k] = left.get((m, k), 0) + c * x

    # The size of what is left, squared.
    square = sum(
        x * y * _together(m, k) * _together(n, j)
        for (m, n), x in left.items()
        for (k, j), y in left.items()
        if x and y
    )
    return _WAYS * least, _WAYS * (least + square / exact("3/4"))


def pull(distance, terms=4):
    """The energy of two hydrogen atoms at a distance, from the first term alone.

    Its error covers how far apart the two bounds on the constant are, so fewer terms give a wider
    one. It does not cover the terms that are left out, which fall faster with distance.
    """
    if not distance > 0 * _hydrogen.bohr_radius:
        raise ChemError(f"the distance must be above zero: it is {distance}")
    low, high = london_constant(terms)

    # The constant is caught between its bounds; the error of the result spans
    # that range.
    anywhere = Quantity.bounded(exact(0), (0,) * 7, exact(1))  # From -1 to 1.
    constant = (low + high) / 2 + (high - low) / 2 * anywhere
    return -constant * hartree * (_hydrogen.bohr_radius / distance) ** 6


# The hartree, twice the Rydberg energy, about 27.2 eV.
hartree = 2 * _hydrogen.rydberg_energy

# --- Three atoms ------------------------------------------------------------------------------


def sways(terms):
    """Hydrogen as a few charges on springs, which lean as it does in a field of any speed.

    Each has an energy and a strength, which is twice the energy times the square of how far z takes
    the ground state to it. Not exact: the energies are rounded to 2^-128.
    """
    _terms(terms)
    return _sways(terms)


@_cache
def _sways(terms, /):
    """The sways found with this many terms, remembered once found."""
    # The energies of the sways are those that the cost and overlap of the
    # changes allow.
    size, one = _terms(terms), _variation.ONE
    found = _variation.states(
        [[_variation.whole(_cost(m, n)) for n in size] for m in size],
        [[_variation.whole(_together(m, n)) for n in size] for m in size],
    )
    swings = []
    for energy, shape in found:
        # How far z takes the ground state to this sway.
        reach = sum(exact(c) / one * _together(m, 1) for m, c in zip(size, shape, strict=True))
        swings.append((exact(energy) / one, 2 * exact(energy) / one * reach**2))
    return tuple(swings)  # The same one is given to all who ask, so nobody may change it.


def _checked(*atoms):
    """Refuse an atom that does not sway, or a sway that costs no energy."""
    for atom in atoms:
        if not atom:
            raise ChemError("each atom needs at least one sway: a pair of an energy and a strength")
        for energy, strength in atom:
            if not (energy > 0 and strength >= 0):
                raise ChemError(
                    "each sway needs an energy above zero, and a strength that is not below: "
                    f"they are {energy} and {strength}"
                )


def constant_of_sways(first, second):
    """London's constant for two atoms, each a list of energies and strengths of its sways."""
    _checked(first, second)

    # London's sum over every pair of sways, one from each atom.
    return exact("3/2") * sum(f * g / (v * w * (v + w)) for v, f in first for w, g in second)


def constant_of_three(first, second, third):
    """The constant of three atoms that sway together, from the sways of each.

    It follows from how far each atom leans in a field that changes with any speed (Casimir and
    Polder). Not a bound.
    """
    _checked(first, second, third)

    # The Axilrod-Teller sum over one sway from each of the three atoms.
    return exact("3/2") * sum(
        f * g * h * (u + v + w) / (u * v * w * (u + v) * (v + w) * (w + u))
        for u, f in first
        for v, g in second
        for w, h in third
    )


# --- Checks -----------------------------------------------------------------------------------

# C for two hydrogen atoms, and the constant for three of them.
# Yan, Babb, Dalgarno, and Drake, Phys. Rev. A 54, 2824 (1996), tables VI and IX. Calculations.
_PUBLISHED = exact("6.49902670540583931313")
_PUBLISHED_THREE = exact("21.64246451063597833811")


@theorem
def hydrogen_leans_by_nine_halves():
    """Its polarizability is 9/2 cubic Bohr radii, exactly (Wentzel, Waller, and Epstein, 1926).

    The first term alone gives 4, and a third adds nothing to the two that are needed.
    """
    return (
        polarizability(1) == 4
        and polarizability(2) == exact("9/2")
        and polarizability(3) == exact("9/2")
    )


@theorem
def two_hydrogen_atoms_pull_on_each_other():
    """Any change of shape gains something, so C is above zero: at least 6 with one term."""
    # One term is the change z r^0 in each atom, and it already gives 6.
    return london_constant(1)[0] == 6


@theorem
def the_constant_is_caught_between_two_fractions():
    """C is between 6.49902 and 6.4992, and the value of a much longer calculation is inside."""
    low, high = london_constant(5)
    return exact("6.49902") < low < _PUBLISHED < high < exact("6.4992")


@theorem
def more_terms_close_the_gap():
    """Each step raises the lower bound and lowers the upper one."""
    bounds = [london_constant(terms) for terms in range(1, 5)]
    return all(low < more and less < high for (low, high), (more, less) in _pairwise(bounds))


@theorem
def a_few_sways_stand_for_the_whole_atom():
    """Three charges on springs give the polarizability, and C just as the long way does."""
    some = sways(3)

    # The sum of strength over energy squared is the polarizability, which must
    # come to 9/2.
    leaning = sum(f / w**2 for w, f in some)
    return (
        abs(leaning - exact("9/2")) < exact("1e-30")
        and abs(constant_of_sways(some, some) - london_constant(3)[0]) < exact("1e-30")
        and len(some) == 3
    )


@theorem
def the_strengths_add_up_to_one_electron():
    """Thomas, Reiche, and Kuhn: an atom sways as strongly as the number of its electrons."""
    return abs(sum(f for _, f in sways(4)) - 1) < exact("1e-30")


@theorem
def three_atoms_have_a_constant_of_their_own():
    """Within 0.0001 of the published 21.6425, with five sways for each."""
    some = sways(5)
    return abs(constant_of_three(some, some, some) - _PUBLISHED_THREE) < exact("0.0001")


@theorem
def one_sway_is_the_formula_of_london():
    """With one spring for each atom, C is 3/2 v w / (v + w) times both polarizabilities."""
    # Two made-up atoms: one sway each, with energy 1/2 and strength 1, and 1/3
    # and 3/4.
    first, second = [(exact("1/2"), exact(1))], [(exact("1/3"), exact("3/4"))]
    (v, f), (w, g) = first[0], second[0]
    return constant_of_sways(first, second) == (
        exact("3/2") * v * w / (v + w) * (f / v**2) * (g / w**2)
    )


@theorem
def the_pull_is_tiny_next_to_a_bond():
    """At 0.5 nm it is 0.25 meV, and at room temperature heat has a hundred times more."""
    here = -pull(quantity("0.5 nm"))

    # kT at 300 K, the typical energy of heat at room temperature, about 26 meV.
    heat = _constants.boltzmann * quantity("300 K")
    return quantity("0.0002 eV") < here < quantity("0.0003 eV") and heat > 90 * here


@theorem
def a_silly_number_of_terms_is_refused():
    """No term at all gives no change of shape."""
    try:
        london_constant(0)
    except ChemError:
        return True
    return False
