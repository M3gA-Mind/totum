"""How electrons fill an atom, for neutral atoms in their lowest state.

A configuration is a dictionary from each subshell, written (n, l), to its electrons. The
letters s, p, d, and f stand for l = 0, 1, 2, and 3.
"""

_counting = use("counting")
_hydrogen = use("hydrogen")
_identical = use("identical_particles")
_isotopes = use("isotopes")

# Subshells fill in order of n + l, and then of n (Madelung's rule).
_ORDER = sorted(
    ((n, angular) for n in range(1, 9) for angular in range(min(n, 4))),
    key=lambda s: (s[0] + s[1], s[0]),
)

# Where nature departs from the rule: electrons moved, as (from, to, how many). These are all
# the differences from the table at https://pubchem.ncbi.nlm.nih.gov/periodic-table. The
# heaviest atoms there are predicted, not measured, and for lawrencium sources disagree.
_MOVED = {
    "Cr": ((4, 0), (3, 2), 1),
    "Cu": ((4, 0), (3, 2), 1),
    "Nb": ((5, 0), (4, 2), 1),
    "Mo": ((5, 0), (4, 2), 1),
    "Ru": ((5, 0), (4, 2), 1),
    "Rh": ((5, 0), (4, 2), 1),
    "Pd": ((5, 0), (4, 2), 2),
    "Ag": ((5, 0), (4, 2), 1),
    "La": ((4, 3), (5, 2), 1),
    "Ce": ((4, 3), (5, 2), 1),
    "Gd": ((4, 3), (5, 2), 1),
    "Pt": ((6, 0), (5, 2), 1),
    "Au": ((6, 0), (5, 2), 1),
    "Ac": ((5, 3), (6, 2), 1),
    "Th": ((5, 3), (6, 2), 2),
    "Pa": ((5, 3), (6, 2), 1),
    "U": ((5, 3), (6, 2), 1),
    "Np": ((5, 3), (6, 2), 1),
    "Cm": ((5, 3), (6, 2), 1),
}


def capacity(angular):
    """How many electrons a subshell holds: one for each state, with two directions of spin."""
    _counting.no_truth_values(angular=angular)
    return 2 * (2 * angular + 1)


def filling_order(electrons):
    """The configuration that the filling rule predicts."""
    _counting.no_truth_values(electrons=electrons)
    filled = {}

    # Fill each subshell in turn, as full as it can be, until no electrons are
    # left.
    for n, angular in _ORDER:
        if here := min(electrons, capacity(angular)):
            filled[n, angular] = here
            electrons -= here
    return filled


def configuration(atom):
    """The configuration of an element, with the known exceptions."""
    filled = filling_order(_isotopes.atomic_number(atom))

    # Move the electrons that nature puts in a different subshell than the rule
    # does.
    if str(atom) in _MOVED:
        source, target, moved = _MOVED[str(atom)]
        filled[source] -= moved
        filled[target] = filled.get(target, 0) + moved
    return {subshell: number for subshell, number in filled.items() if number}


def unpaired(number, angular):
    """How many electrons of a subshell are alone in their orbital.

    Hund's rule: electrons spread over the orbitals of a subshell before they pair up.
    """
    _counting.no_truth_values(number=number, angular=angular)
    # Each orbital takes one electron first; once all have one, each new one
    # pairs up.
    orbitals = 2 * angular + 1
    return number if number <= orbitals else 2 * orbitals - number


def unpaired_electrons(atom):
    """How many unpaired electrons an atom has. Any at all make it magnetic."""
    # Full subshells have no unpaired electrons, so only partly filled ones
    # count.
    return sum(unpaired(number, angular) for (_, angular), number in configuration(atom).items())


def period(atom):
    """The row of the periodic table: the highest n in use."""
    # Palladium, 4d10, uses no 5s at all, yet it sits in the fifth row.
    if str(atom) == "Pd":
        return 5
    return max(n for n, _ in configuration(atom))


def valence_electrons(atom):
    """The outer s and p electrons of a main-group element, which form its bonds."""
    # The subshell filled last tells whether this is a main-group element: s or
    # p, not d or f.
    filled = configuration(atom)
    last = max(filled, key=_ORDER.index)
    if last[1] > 1:
        raise ChemError(f"{atom} is not a main-group element")
    outer = period(atom)
    return sum(number for (n, _), number in filled.items() if n == outer)


def is_noble(atom):
    """Whether the outer shell is full, which leaves an element almost inert."""
    # Helium's shell, 1s2, is full with two electrons; every other noble gas
    # ends in s2 p6.
    return str(atom) == "He" or (
        (period(atom), 1) in configuration(atom) and valence_electrons(atom) == 8
    )


@law(
    always=(
        "The Pauli exclusion principle limits each subshell to its number of available states."
    ),
    source=(
        "OpenStax University Physics Volume 3, §8.4, The Exclusion Principle and the Periodic Table"
    ),
)
def respects_exclusion(filled):
    """No subshell holds more electrons than it has states."""
    return all(number <= capacity(angular) for (_, angular), number in filled.items())


def _one_element(atom):
    """The structure is one element: the rule is for the atoms of the periodic table."""
    return len(atom.atoms) == 1


@law(
    when=_one_element,
    source="OpenStax Chemistry 2e, §6.4, Electronic Structure of Atoms, the filling order",
)
def filling_rule(atom):
    """Subshells fill in order of n + l, and then of n.

    Approximate: 19 elements depart from it, because nearby subshells have similar energies.
    """
    return configuration(atom) == filling_order(_isotopes.atomic_number(atom))


@theorem
def capacities_come_from_exclusion():
    """One electron for each state that `hydrogen` lists, as `identical_particles` demands."""
    # Count the states of level 4 for each l, and check that each holds at most
    # one electron.
    in_level_4 = _hydrogen.states(4)
    counted = [sum(1 for state in in_level_4 if state[1] == angular) for angular in range(4)]
    return counted == [capacity(angular) for angular in range(4)] and all(
        _identical.exclusion([in_level_4.count(state)]) for state in in_level_4
    )


@theorem
def iron_has_four_unpaired_electrons():
    """Iron, 3d6 4s2, has four lone electrons in its d subshell, which is why it
    is magnetic.

    Hund's rule spreads its six d electrons over five orbitals: only one pair
    forms.
    """
    return (
        configuration(Fe)
        == {(1, 0): 2, (2, 0): 2, (2, 1): 6, (3, 0): 2, (3, 1): 6} | {(4, 0): 2, (3, 2): 6}
        and unpaired_electrons(Fe) == 4
    )


@theorem
def chromium_and_copper_break_the_rule():
    """The filling rule predicts iron, but not chromium or copper, which take
    one electron from 4s to make a d subshell half full or full.
    """
    return filling_rule(Fe) and not filling_rule(Cr) and not filling_rule(Cu)


@theorem
def the_rule_is_for_one_element_and_not_for_a_molecule():
    """Oganesson is the last element, and water is no atom, so it has no filling."""
    return filling_rule.applies(Og) and not filling_rule.applies(water)


@theorem
def exceptions_still_respect_exclusion():
    """Even where nature departs from the filling rule, no subshell is
    overfull."""
    return all(respects_exclusion(configuration(atom)) for atom in (Cr, Cu, Pd, Gd, Au, Th, Cm))


@theorem
def noble_gases_have_full_shells():
    """The six noble gases have full outer shells, which is why they barely
    react.

    Atoms that react readily, such as hydrogen, oxygen, chlorine, sodium, and
    calcium, do not.
    """
    return all(is_noble(a) for a in (He, Ne, Ar, Kr, Xe, Rn)) and not any(
        is_noble(a) for a in (H, O, Cl, Na, Ca)
    )


@theorem
def carbon_has_four_outer_electrons_and_oxygen_six():
    """Carbon has four outer electrons and oxygen six, which is why carbon makes
    four bonds and oxygen two.
    """
    return valence_electrons(C) == 4 and valence_electrons(O) == 6 and period(O) == 2


def _written(atom):
    """The subshells outside the last noble gas, such as "3d5 4s1"."""
    filled = configuration(atom)

    # The noble gas just before the atom: its subshells are left out of the
    # written form.
    inner = [
        c for c in (Ar, Kr, Xe, Rn) if _isotopes.atomic_number(c) < _isotopes.atomic_number(atom)
    ][-1]
    outside = {
        shell: number for shell, number in filled.items() if shell not in configuration(inner)
    }
    return " ".join(f"{n}{'spdf'[k]}{number}" for (n, k), number in sorted(outside.items()))


@theorem
def every_exception_matches_the_published_table():
    """Copied from the table at pubchem.ncbi.nlm.nih.gov/periodic-table."""
    published = {
        Cr: "3d5 4s1",
        Cu: "3d10 4s1",
        Nb: "4d4 5s1",
        Mo: "4d5 5s1",
        Ru: "4d7 5s1",
        Rh: "4d8 5s1",
        Pd: "4d10",
        Ag: "4d10 5s1",
        La: "5d1 6s2",
        Ce: "4f1 5d1 6s2",
        Gd: "4f7 5d1 6s2",
        Pt: "4f14 5d9 6s1",
        Au: "4f14 5d10 6s1",
        Ac: "6d1 7s2",
        Th: "6d2 7s2",
        Pa: "5f2 6d1 7s2",
        U: "5f3 6d1 7s2",
        Np: "5f4 6d1 7s2",
        Cm: "5f7 6d1 7s2",
    }
    return len(published) == len(_MOVED) and all(
        _written(atom) == text and not filling_rule(atom) for atom, text in published.items()
    )
