"""How atoms change across the periodic table, for the first twenty elements.

These are tendencies, not laws without exception. The program names every exception.
"""

from itertools import pairwise as _pairwise

_shells = use("shells")

_TRENDS_DATA = (
    "ionization energies from the PubChem periodic table and covalent radii of Cordero et al., "
    "Dalton Trans. 2832 (2008), doi:10.1039/b801115j, for the first twenty elements"
)

# Ionization energy in electronvolts and Pauling electronegativity, from
# https://pubchem.ncbi.nlm.nih.gov/periodic-table, and covalent radius in picometres, from
# Cordero et al., Dalton Trans. 2832 (2008).
_TABLE = {
    H: ("13.598", "2.2", 31),
    He: ("24.587", None, 28),
    Li: ("5.392", "0.98", 128),
    Be: ("9.323", "1.57", 96),
    B: ("8.298", "2.04", 84),
    C: ("11.260", "2.55", 76),
    N: ("14.534", "3.04", 71),
    O: ("13.618", "3.44", 66),
    F: ("17.423", "3.98", 57),
    Ne: ("21.565", None, 58),
    Na: ("5.139", "0.93", 166),
    Mg: ("7.646", "1.31", 141),
    Al: ("5.986", "1.61", 121),
    Si: ("8.152", "1.9", 111),
    P: ("10.487", "2.19", 107),
    S: ("10.360", "2.58", 105),
    Cl: ("12.968", "3.16", 102),
    Ar: ("15.760", None, 106),
    K: ("4.341", "0.82", 203),
    Ca: ("6.113", "1", 176),
}

# The twenty elements in order of their protons, from hydrogen to calcium.
elements = tuple(_TABLE)


def _row(atom):
    """The row of `_TABLE` for an element, or an error if it is not one of the
    twenty."""
    if atom not in _TABLE:
        raise ChemError(f"{atom} is not among the first twenty elements")
    return _TABLE[atom]


def ionization_energy(atom):
    """The energy needed to take one electron from a free atom."""
    return exact(_row(atom)[0]) * quantity("1 eV")


def electronegativity(atom):
    """How strongly an atom pulls shared electrons, on Pauling's scale."""
    if _row(atom)[1] is None:
        raise ChemError(f"{atom} has no electronegativity, because it forms almost no bonds")
    return exact(_row(atom)[1])


def covalent_radius(atom):
    """Half the typical distance between two atoms joined by a single bond."""
    return _row(atom)[2] * quantity("1 pm")


def _same_period(left, right):
    """The two atoms are in the same row of the table."""
    return _shells.period(left) == _shells.period(right)


def _both_main_group(upper, lower):
    """The two atoms have the same number of outer electrons, in different rows."""
    return _shells.valence_electrons(upper) == _shells.valence_electrons(lower) and (
        _shells.period(upper) != _shells.period(lower)
    )


@law(when=_same_period, fitted_on=_TRENDS_DATA)
def harder_to_ionize_to_the_right(left, right):
    """Across a row the nuclear charge grows, and the outer electrons are held more tightly.

    A tendency: it dips where a new subshell starts, and where electrons begin to pair.
    """
    return ionization_energy(left) < ionization_energy(right)


@law(when=_same_period, fitted_on=_TRENDS_DATA)
def smaller_to_the_right(left, right):
    """Across a row, the stronger pull of the nucleus makes atoms smaller."""
    return covalent_radius(left) > covalent_radius(right)


@law(when=_both_main_group, fitted_on=_TRENDS_DATA)
def larger_and_looser_below(upper, lower):
    """Down a column, each row adds a shell: atoms are larger, and lose electrons more easily."""
    return covalent_radius(upper) < covalent_radius(lower) and (
        ionization_energy(upper) > ionization_energy(lower)
    )


def bond_polarity(first, second):
    """The difference in electronegativity. Above about 1.7 a bond is mostly ionic."""
    return abs(electronegativity(first) - electronegativity(second))


# Each element and the one after it, where both are in the same row of the
# table.
_neighbours = [pair for pair in _pairwise(elements) if _same_period(*pair)]


@theorem
def ionization_rises_along_rows_except_at_four_places():
    """Boron and aluminium start a p subshell. Oxygen and sulfur start pairing electrons."""
    # Pairs (a, b) where b, one step to the right, is not harder to ionize
    # than a.
    exceptions = [str(b) for a, b in _neighbours if not harder_to_ionize_to_the_right(a, b)]
    return exceptions == ["B", "O", "Al", "S"]


@theorem
def atoms_shrink_along_rows_except_at_noble_gases():
    """The radii of noble gases are estimates, because they hardly bond."""
    exceptions = [str(b) for a, b in _neighbours if not smaller_to_the_right(a, b)]
    return exceptions == ["Ne", "Ar"]


@theorem
def columns_grow_downwards():
    """Down a column, from lithium to potassium and from fluorine to chlorine,
    atoms grow larger and give up an electron more easily, because each row adds
    a shell farther out.
    """
    pairs = [(Li, Na), (Na, K), (Be, Mg), (Mg, Ca), (C, Si), (O, S), (F, Cl)]
    return all(larger_and_looser_below(*pair) for pair in pairs)


@theorem
def trends_compare_only_neighbours_of_the_right_kind():
    """Sodium starts a new row after neon, and carbon has more outer electrons than lithium."""
    return not (
        harder_to_ionize_to_the_right.applies(Ne, Na)
        or smaller_to_the_right.applies(Ne, Na)
        or larger_and_looser_below.applies(Li, C)
        or larger_and_looser_below.applies(Li, Li)
    )


@theorem
def salt_is_ionic_and_methane_is_not():
    """Sodium and chlorine differ by more than 1.7 in electronegativity, so salt
    is ionic.

    Carbon and hydrogen differ by less than 0.5, so methane shares its electrons
    almost evenly.
    """
    return bond_polarity(Na, Cl) > exact("1.7") and bond_polarity(C, H) < exact("0.5")
