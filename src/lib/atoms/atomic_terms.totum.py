"""Count the LS terms of an atomic configuration from its occupied spin orbitals.

Each configuration names distinct subshells by their orbital quantum number and occupancy.
The Pauli condition allows each spin orbital once. Each determinant of occupied orbitals
contributes one pair of projections M_L and M_S. A term of size (L, S) has each pair from
-L to L and -S to S once. At nonnegative projections, two successive finite differences
remove every term larger in either direction and leave the multiplicity of (L, S). The sum of
term sizes is checked against the exact product of the subshell determinant counts.

The same count with one-electron j projections gives the allowed totals in jj coupling.
Energies and ordering require interactions.
"""

from math import comb as _choose

from totum.numbers.exactness import integer_product as _product

_angular = use("angular_momentum")
_counting = use("counting")


def _subshell_projections(orbital, electrons):
    """Count each projection by adding one available spin orbital at a time."""
    _counting.no_truth_values(orbital=orbital, electrons=electrons)
    if not isinstance(orbital, int) or orbital < 0 or not isinstance(electrons, int):
        raise ChemError("give a nonnegative integer orbital number and an integer electron count")
    if not 0 <= electrons <= 2 * (2 * orbital + 1):
        raise ChemError("the electron count exceeds the available spin orbitals or is negative")

    return _choose_projections(
        [(m, ms2) for m in _angular.directions(orbital) for ms2 in (-1, 1)], electrons
    )


def _choose_projections(orbitals, electrons):
    """Count determinants of a given size by the sum of their two projections."""
    by_count = [{(0, 0): 1}, *({} for _ in range(electrons))]
    for first, second in orbitals:
        # Going backwards lets the new orbital appear at most once in each determinant.
        for count in range(electrons, 0, -1):
            for (left, right), ways in by_count[count - 1].items():
                key = left + first, right + second
                by_count[count][key] = by_count[count].get(key, 0) + ways
    return by_count[electrons]


def _join_projections(subshells):
    """Add the projections of independently occupied subshells."""
    projections = {(0, 0): 1}
    for subshell in subshells:
        joined = {}
        for (left, left_spin2), left_ways in projections.items():
            for (right, right_spin2), right_ways in subshell.items():
                key = left + right, left_spin2 + right_spin2
                joined[key] = joined.get(key, 0) + left_ways * right_ways
        projections = joined
    return projections


def terms(configuration):
    """Give (L, S, count) in increasing L and S for pairs of orbital number and occupancy.

    Each pair in the input represents a distinct subshell. For example, [(0, 2), (1, 2)]
    is a full s subshell and two electrons in a p subshell.
    """
    projections = _join_projections(
        _subshell_projections(orbital, n) for orbital, n in configuration
    )
    result = []
    for (orbital, spin2), count in sorted(projections.items()):
        if orbital >= 0 and spin2 >= 0:
            multiplicity = (
                count
                - projections.get((orbital + 1, spin2), 0)
                - projections.get((orbital, spin2 + 2), 0)
                + projections.get((orbital + 1, spin2 + 2), 0)
            )
            if multiplicity:
                result.append((orbital, spin2 / 2, multiplicity))
    return result


def ls_levels(configuration):
    """Give the LS term-symbol data (L, S, J, parity, count), in increasing L, S, J.

    The input gives the orbital number and occupancy of each distinct subshell,
    as in `terms`. A label has spin multiplicity 2S+1 and the allowed totals J
    from coupling L and S. Every occupied orbital contributes its spatial
    parity (-1)^l. The total parity is +1 for even and -1 for odd.
    The final count gives the number of copies of the same label.
    """
    subshells = [(orbital, n) for orbital, n in configuration]
    ls_terms = terms(subshells)
    parity = -1 if sum(orbital * n for orbital, n in subshells) % 2 else 1
    return [
        (orbital, spin, total, parity, count)
        for orbital, spin, count in ls_terms
        for total in _angular.possible_totals(orbital, spin)
    ]


def _jj_projections(orbital, j, electrons):
    """Pick distinct one-electron m_j states within one j subshell."""
    _counting.no_truth_values(orbital=orbital, j=j, electrons=electrons)
    if not isinstance(orbital, int) or orbital < 0:
        raise ChemError("give a nonnegative integer orbital number")
    if j not in _angular.possible_totals(orbital, exact("1/2")):
        raise ChemError("give an allowed j for orbital angular momentum coupled with spin 1/2")
    if not isinstance(electrons, int) or not 0 <= electrons <= 2 * j + 1:
        raise ChemError("give a whole electron count within the available spin orbitals")
    return _choose_projections([(m, 0) for m in _angular.directions(j)], electrons)


def jj_terms(configuration):
    """Give (J, count) for triples (l, j, occupancy) of distinct jj subshells.

    First couple each electron's l with its spin, then add the occupied states.
    At any nonnegative M, subtract the count at M+1 to remove larger multiplets.
    NIST, Atomic Spectroscopy, Allowed Terms.
    https://physics.nist.gov/Pubs/AtSpec/node08.html
    """
    projections = _join_projections(_jj_projections(*shell) for shell in configuration)
    result = []
    for (m, _), count in sorted(projections.items()):
        multiplicity = count - projections.get((m + 1, 0), 0)
        if m >= 0 and multiplicity:
            result.append((m, multiplicity))
    return result


@theorem
def a_p_three_halves_pair_has_even_total_angular_momentum():
    """NIST's equivalent-electron table allows only J = 0 and 2 for this pair."""
    half = exact("1/2")
    return jj_terms([(1, 3 * half, 2)]) == [(0, 1), (2, 1)] and jj_terms(
        [(1, half, 1), (1, 3 * half, 1)]
    ) == [(1, 1), (2, 1)]


@theorem
def carbon_has_the_three_p_two_terms():
    """The NIST Atomic Spectra tables for C I list 1S, 3P and 1D for the ground configuration.

    https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds3sec3.pdf
    """
    return terms([(0, 2), (1, 2)]) == [(0, 0, 1), (1, 1, 1), (2, 0, 1)]


@theorem
def different_subshells_can_add_spin_in_both_ways():
    """One s and one p electron yield one singlet P and one triplet P."""
    return terms([(0, 1), (1, 1)]) == [(1, 0, 1), (1, 1, 1)]


@theorem
def empty_and_full_subshells_are_singlets():
    """Empty and full subshells have only the singlet S term."""
    return all(
        terms([(orbital, n)]) == [(0, 0, 1)]
        for orbital in range(4)
        for n in (0, 2 * (2 * orbital + 1))
    )


@theorem
def term_dimensions_account_for_every_determinant():
    """Check every occupation of s through f, and an open s and p subshell together."""
    cases = [[(orbital, n)] for orbital in range(4) for n in range(2 * (2 * orbital + 1) + 1)]
    cases.append([(0, 1), (1, 3)])
    return all(
        sum(
            (2 * orbital + 1) * (2 * s + 1) * multiplicity
            for orbital, s, multiplicity in terms(case)
        )
        == _product(_choose(2 * (2 * orbital + 1), n) for orbital, n in case)
        for case in cases
    )


_orbit, _spin, _total = unknown("L"), unknown("S"), unknown("J")
_projected_spin, _factor = unknown("J_dot_S"), unknown("g")
_level = (_orbit, _spin, _total, _projected_spin, _factor)
_level_case = [_orbit == 1, _spin == 1, _total == 1, _projected_spin == 1, _factor == 3 / 2]
_ZEEMAN_SOURCE = "NIST Atomic Spectroscopy Compendium, Zeeman Effect"
# https://www.nist.gov/pml/atomic-spectroscopy-compendium-basic-ideas-notation-data-and-formulas/atomic-spectroscopy-zeeman


def _coupled_level(orbital, spin, total, projection, factor):
    """The angular momenta are nonnegative, with a positive allowed total."""
    return (
        orbital >= 0,
        spin >= 0,
        total > 0,
        total >= orbital - spin,
        total >= spin - orbital,
        total <= orbital + spin,
    )


@law(when=_coupled_level, over=_level, source="Angular-momentum addition, J = L + S")
def spin_projection(orbital, spin, total, projection, factor):
    """J dotted with S is half of J squared plus S squared minus L squared."""
    return projection == -_angular.dot(total, spin, orbital)


@law(when=_coupled_level, over=_level, source=_ZEEMAN_SOURCE)
def magnetic_projection(orbital, spin, total, projection, factor):
    """For orbital factor 1 and spin factor 2, the projected moment is that of J + S."""
    return factor * total * (total + 1) == total * (total + 1) + projection


@law(
    when=_coupled_level,
    over=_level,
    from_=[spin_projection, magnetic_projection],
    example=_level_case,
)
def lande_relation(orbital, spin, total, projection, factor):
    """In pure LS coupling and a weak field, the Landé factor follows by projection."""
    return 2 * total * (total + 1) * (factor - 1) == total * (total + 1) + spin * (
        spin + 1
    ) - orbital * (orbital + 1)


def lande_factor(orbital, spin, total):
    """Calculate the weak-field Landé factor for an allowed level with positive J."""
    _counting.no_truth_values(orbital=orbital, spin=spin, total=total)
    if total <= 0 or total not in _angular.possible_totals(orbital, spin):
        raise ChemError("the Landé factor needs a positive allowed total angular momentum")
    return 1 - _angular.dot(total, spin, orbital) / (total * (total + 1))


@theorem
def the_triplet_p_one_level_has_three_halves():
    """Check the three relations for the ideal Landé factor of a triplet P level with J=1."""
    factor = lande_factor(1, 1, 1)
    laws = [spin_projection, magnetic_projection, lande_relation]
    level = (1, 1, 1, 1, factor)
    return (
        factor == 3 / 2
        and all(item.applies(*level) and item(*level) for item in laws)
        and all(not item.applies(1, 1, 0, 0, 0) for item in laws)
    )


def hund_ground_term(configuration):
    """Order allowed LS terms by Hund's rules and return (L, S, J).

    Maximize S, then L at that S. One open subshell selects the least allowed
    J below half filling and the greatest above. When L vanishes there is
    only one J, even for several open shells. Other multiple open shells need
    additional coupling information. These are ordering rules for given
    configurations, not a calculation of their energies.
    """
    shells = tuple(configuration)
    spin, orbital = max((spin, orbital) for orbital, spin, _ in terms(shells))
    if orbital == 0:
        return orbital, spin, spin
    opened = [(ell, n) for ell, n in shells if 0 < n < 2 * (2 * ell + 1)]
    if len(opened) != 1:
        raise ChemError("Hund's third rule needs one open subshell when L is nonzero")
    ell, n = opened[0]
    total = abs(orbital - spin) if n <= 2 * ell + 1 else orbital + spin
    return orbital, spin, total


# Martin, Wiese and Kramida, Atomic Spectroscopy, Table 11.3.
# https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=926987#page=8
# Symbol, open (orbital number, occupancy) pairs, L, twice S, twice J.
_ground_levels = (
    ("H", ((0, 1),), 0, 1, 1),
    ("He", (), 0, 0, 0),
    ("Li", ((0, 1),), 0, 1, 1),
    ("Be", (), 0, 0, 0),
    ("B", ((1, 1),), 1, 1, 1),
    ("C", ((1, 2),), 1, 2, 0),
    ("N", ((1, 3),), 0, 3, 3),
    ("O", ((1, 4),), 1, 2, 4),
    ("F", ((1, 5),), 1, 1, 3),
    ("Ne", (), 0, 0, 0),
    ("Na", ((0, 1),), 0, 1, 1),
    ("Mg", (), 0, 0, 0),
    ("Al", ((1, 1),), 1, 1, 1),
    ("Si", ((1, 2),), 1, 2, 0),
    ("P", ((1, 3),), 0, 3, 3),
    ("S", ((1, 4),), 1, 2, 4),
    ("Cl", ((1, 5),), 1, 1, 3),
    ("Ar", (), 0, 0, 0),
    ("K", ((0, 1),), 0, 1, 1),
    ("Ca", (), 0, 0, 0),
    ("Sc", ((2, 1),), 2, 1, 3),
    ("Ti", ((2, 2),), 3, 2, 4),
    ("V", ((2, 3),), 3, 3, 3),
    ("Cr", ((2, 5), (0, 1)), 0, 6, 6),
    ("Mn", ((2, 5),), 0, 5, 5),
    ("Fe", ((2, 6),), 2, 4, 8),
    ("Co", ((2, 7),), 3, 3, 9),
    ("Ni", ((2, 8),), 3, 2, 8),
    ("Cu", ((0, 1),), 0, 1, 1),
    ("Zn", (), 0, 0, 0),
    ("Ga", ((1, 1),), 1, 1, 1),
    ("Ge", ((1, 2),), 1, 2, 0),
    ("As", ((1, 3),), 0, 3, 3),
    ("Se", ((1, 4),), 1, 2, 4),
    ("Br", ((1, 5),), 1, 1, 3),
    ("Kr", (), 0, 0, 0),
)


@theorem
def hund_ordering_matches_the_first_thirty_six_ground_levels():
    """Zero of 36 ground level labels differ from the NIST table, from hydrogen to krypton.

    The table supplies both the configurations and the spectroscopic assignments.
    LS labels involve interpretation of spectra. This checks the ordering rule
    conditional on the configuration, not an independent measurement of S and L.
    """
    return len(_ground_levels) == 36 and all(
        hund_ground_term(shells) == (orbital, spin2 / 2, total2 / 2)
        for _, shells, orbital, spin2, total2 in _ground_levels
    )
