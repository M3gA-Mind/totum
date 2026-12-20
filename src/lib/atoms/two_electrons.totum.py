"""Atoms with two electrons: helium, its relatives, and the hydride ion.

Two electrons push on each other, and no formula gives their energy. But a state can contain
the distance between them, as Hylleraas showed in 1929. Then every integral is a fraction, so
the energy of the state is exact, and by the rule of Ritz the true energy is not above it.

Lengths are in Bohr radii and energies in hartrees, 27.2 eV. The nucleus stands still, and the
electrons are slow, until a theorem says otherwise.
"""

from math import factorial as _factorial

_constants = use("constants")
_counting = use("counting")
_c = _constants.speed_of_light
_hydrogen = use("hydrogen")
_identical = use("identical_particles")
_particles = use("particles")
_trends = use("periodic_trends")
_variation = use("variation")

hartree = _particles.electron.mass * (_constants.fine_structure * _c) ** 2
"""The unit of energy for atoms: twice what binds the electron of hydrogen."""

# With s the sum of the two distances from the nucleus, t their difference, and u the distance
# between the electrons, a state is e^(-k s) times a sum of terms s^a t^b u^c.


def _area(powers, fade):
    """The integral of s^a t^b u^c e^(-fade s), over 0 < t < u < s."""
    a, b, c = powers

    # Integrate over t, then u, then s: the last step gives a factorial over a
    # power of fade.
    return exact(_factorial(a + b + c + 2)) / ((b + 1) * (b + c + 2) * fade ** (a + b + c + 3))


def _times(first, second):
    """The product of two sums of terms."""
    out = {}
    for p, x in first.items():
        for q, y in second.items():
            # Multiplying two terms adds their powers of s, t, and u.
            key = tuple(i + j for i, j in zip(p, q, strict=True))
            out[key] = out.get(key, 0) + x * y
    return out


def _slopes(powers, fade):
    """The slopes of one term by s, t, and u, without the exponential."""
    a, b, c = powers

    # The slope of e^(-k s) s^a by s is (a / s - k) times the term; t and u have
    # no exponential.
    return (
        {(a, b, c): -fade} | ({(a - 1, b, c): exact(a)} if a else {}),
        {(a, b - 1, c): exact(b)} if b else {},
        {(a, b, c - 1): exact(c)} if c else {},
    )


# What the volume and the slopes are weighted with, in these coordinates.
_VOLUME = {(2, 0, 1): 1, (0, 2, 1): -1}
_WITH_S = {(1, 0, 2): 1, (1, 2, 0): -1}
_WITH_T = {(2, 1, 0): 1, (0, 1, 2): -1}


def tables(protons, terms, fade):
    """The energy and the overlap between each two terms, as exact fractions."""
    _counting.no_truth_values(protons=protons)
    # The potential energy, times the volume weight u (s^2 - t^2): the nucleus
    # pulls on each electron, at distances (s + t) / 2 and (s - t) / 2, and the
    # electrons push apart.
    pull = {(1, 0, 1): -4 * protons, (2, 0, 0): 1, (0, 2, 0): -1}

    def summed(weight, product):
        """The integral of a weight times a sum of terms, over the whole
        space."""
        return sum(x * _area(p, 2 * fade) for p, x in _times(weight, product).items())

    def entry(i, j):
        """The energy and the overlap of terms i and j: kinetic plus potential,
        then overlap."""
        # Kinetic energy is the overlap of slopes. In s, t, and u it has mixed
        # parts too.
        (s, t, u), (s2, t2, u2) = _slopes(terms[i], fade), _slopes(terms[j], fade)
        motion = sum(summed(_VOLUME, _times(x, y)) for x, y in ((s, s2), (t, t2), (u, u2)))
        motion += summed(_WITH_S, _times(u, s2)) + summed(_WITH_S, _times(s, u2))
        motion += summed(_WITH_T, _times(u, t2)) + summed(_WITH_T, _times(t, u2))
        both = _times({terms[i]: 1}, {terms[j]: 1})
        return motion + summed(pull, both), summed(_VOLUME, both)

    size = range(len(terms))

    # Each table is symmetric, so compute only the lower half and mirror it.
    found = {(i, j): entry(i, j) for i in size for j in size if j <= i}
    return tuple([[found[max(i, j), min(i, j)][k] for j in size] for i in size] for k in (0, 1))


def terms_up_to(top, opposite_spins=True):
    """Every term whose powers add up to at most `top`.

    Two electrons with opposite spins may swap places without a change, so t, which turns
    around, has even powers. With equal spins the state must change its sign: odd powers.
    """
    _counting.no_truth_values(top=top)
    # The power of t starts at 0 for opposite spins and at 1 for equal ones, and
    # steps by two.
    first = 0 if opposite_spins else 1
    return [
        (a, b, c)
        for a in range(top + 1)
        for b in range(first, top + 1, 2)
        for c in range(top + 1 - b)
        if a + b + c <= top
    ]


def upper_bound(protons, top, fade, opposite_spins=True):
    """An exact fraction that the lowest energy of the atom cannot exceed."""
    _counting.no_truth_values(protons=protons, top=top)
    return _variation.lowest_energy(*tables(protons, terms_up_to(top, opposite_spins), fade))


# The best energies known, with many thousands of terms: Korobov, PRA 66, 024501 (2002) for
# helium, and Frolov, J. Phys. A 40, 6175 (2007), doi 10.1088/1751-8113/40/23/011, for the ion.
_HELIUM, _HYDRIDE = exact("-2.903724377034"), exact("-0.527751016544")

# The bounds this program finds: 22 terms for helium, and terms up to power 5
# for the ion H-. Any fade k gives a true bound; a well-chosen one gives a tight
# bound.
helium = upper_bound(2, 4, exact("1.9"))
hydride = upper_bound(1, 5, exact("0.75"))


def _both_energies_are_bound(energy, best_known):
    """Both energies are below zero, so that a tenth of a percent above lies nearer zero."""
    return energy < 0 and best_known < 0


@law(
    when=_both_energies_are_bound,
    source="Ritz (1909), doi:10.1515/crll.1909.135.1, and Hylleraas (1929), doi:10.1007/BF01375457",
)
def a_bound_from_above(energy, best_known):
    """The energy of a state is never below the true one. These are within 0.1%."""
    return best_known < energy < best_known * exact("0.999")


@theorem
def one_number_already_explains_most_of_helium():
    """With e^(-k s) alone, the energy is k^2 - 2 Z k + 5 k / 8, least at k = Z - 5/16.

    So each electron hides 5/16 of a proton from the other one. The energy is 98% right.
    """
    fade = 2 - exact("5/16")
    simple = upper_bound(2, 0, fade)
    return simple == -(fade**2) and abs(simple / _HELIUM - 1) < exact("0.02")


@theorem
def an_energy_above_zero_is_no_bound_of_a_bound_state():
    """The window of a tenth of a percent points the wrong way for a positive energy."""
    return a_bound_from_above.applies(helium, _HELIUM) and not any(
        a_bound_from_above.applies(*case) for case in ((exact(1), _HELIUM), (helium, exact(0)))
    )


@theorem
def helium_comes_out_to_four_decimals():
    """22 terms give -2.9037 hartrees."""
    return a_bound_from_above(helium, _HELIUM) and helium - _HELIUM < exact("0.00004")


@theorem
def more_terms_never_raise_the_bound():
    """Each larger set of terms contains the last, so its bound is never higher.

    This is the rule of Ritz in practice: adding freedom to a state can only
    lower its energy.
    """
    bounds = [upper_bound(2, top, exact("1.8")) for top in range(4)]
    return all(bounds[k + 1] <= bounds[k] for k in range(3))


@theorem
def the_ionization_energy_of_helium_follows():
    """Measured: 24.587 eV. What is left of helium has one electron and -Z^2 / 2 hartrees.

    The nucleus moves a little, which lowers every energy by the ratio of the masses.
    """
    # The mass of the bare helium nucleus: the atom less its two electrons.
    nucleus = use("isotopes").isotope(He, 4).mass - 2 * _particles.electron.mass
    moving = 1 / (1 + _particles.electron.mass / nucleus)
    found = (-2 - helium) * hartree * moving
    return abs(found - quantity("24.5874 eV")) < quantity("0.002 eV") and abs(
        found / _trends.ionization_energy(He) - 1
    ) < exact("0.0002")


@theorem
def hydrogen_can_hold_a_second_electron():
    """This is a proof: the bound is below -1/2, the energy of hydrogen and a free electron.

    The second electron is held by 0.75 eV (measured: 0.754). If each electron only saw the
    average of the other one, it would not be held at all: the best such state has -0.488.
    """
    # Hydrogen alone with a free electron has -1/2 hartree; the ion lies below
    # that.
    held = (-exact("1/2") - hydride) * hartree
    return (
        a_bound_from_above(hydride, _HYDRIDE)
        and hydride < exact("-1/2")
        and quantity("0.74 eV") < held < quantity("0.756 eV")
    )


@theorem
def a_heavier_nucleus_pulls_both_electrons_closer():
    """Li+ needs 75.64 eV to lose one, and the push between its electrons matters less."""
    ion = upper_bound(3, 3, exact("2.8"))

    # Li2+, with one electron and three protons, has -Z^2 / 2 = -9/2 hartrees.
    needed = (-exact("9/2") - ion) * hartree
    return quantity("75.5 eV") < needed < quantity("75.7 eV")


@theorem
def electrons_with_equal_spins_stay_apart():
    """Their state vanishes where both are at one place, or at one distance, t = 0.

    So the lowest level with equal spins lies 19.8 eV above the other one, and as light cannot
    turn a spin around, helium stays there for over two hours.
    """
    same = upper_bound(2, 5, exact("1.35"), opposite_spins=False)

    # The bound for the lowest level with equal spins, and its height above
    # helium's lowest.
    step = (same - helium) * hartree
    return (
        all(powers[1] % 2 for powers in terms_up_to(5, opposite_spins=False))
        and not _identical.exclusion([2])
        and exact("-2.1753") < same < exact("-2.17")
        and quantity("19.8 eV") < step < quantity("20.0 eV")
    )


@theorem
def without_the_push_between_them_hydrogen_gives_the_answer():
    """Two electrons that ignore each other have twice the energy of one."""
    # Hydrogen's level is -1/2 hartree; with Z = 2 it is four times deeper, so
    # two make -4.
    alone = _hydrogen.energy(1, use("isotopes").isotope(H, 1)) / hartree
    return abs(2 * alone * 4 + 4) < exact("0.003") and helium > -4
