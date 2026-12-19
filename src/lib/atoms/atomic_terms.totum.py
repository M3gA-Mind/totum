"""Count the LS terms of an atomic configuration from its occupied spin orbitals.

Each configuration names distinct subshells by their orbital quantum number and occupancy.
The Pauli condition allows each spin orbital once. Each determinant of occupied orbitals
contributes one pair of projections M_L and M_S. A term of size (L, S) has each pair from
-L to L and -S to S once. At nonnegative projections, two successive finite differences
remove every term larger in either direction and leave the multiplicity of (L, S).

These are the allowed terms in LS coupling. Their energies and order require interactions.
"""

from math import comb as _choose
from math import prod as _product

_angular = use("angular_momentum")
_counting = use("counting")


def _subshell_projections(orbital, electrons):
    """Count each projection by adding one available spin orbital at a time."""
    _counting.no_truth_values(orbital=orbital, electrons=electrons)
    if not isinstance(orbital, int) or orbital < 0 or not isinstance(electrons, int):
        raise ChemError("give a nonnegative integer orbital number and an integer electron count")
    if not 0 <= electrons <= 2 * (2 * orbital + 1):
        raise ChemError("the electron count exceeds the available spin orbitals or is negative")

    by_count = [{(0, 0): 1}, *({} for _ in range(electrons))]
    for projection_l in _angular.directions(orbital):
        for projection_spin2 in (-1, 1):
            # Go backwards so the new orbital appears at most once in each determinant.
            for count in range(electrons, 0, -1):
                for (total_l, total_spin2), ways in by_count[count - 1].items():
                    key = total_l + projection_l, total_spin2 + projection_spin2
                    by_count[count][key] = by_count[count].get(key, 0) + ways
    return by_count[electrons]


def terms(configuration):
    """Give (L, S, count) in increasing L and S for pairs of orbital number and occupancy.

    Each pair in the input represents a distinct subshell. For example, [(0, 2), (1, 2)]
    is a full s subshell and two electrons in a p subshell.
    """
    projections = {(0, 0): 1}
    for orbital, electrons in configuration:
        joined = {}
        for (left_l, left_spin2), left_ways in projections.items():
            for (right_l, right_spin2), right_ways in _subshell_projections(
                orbital, electrons
            ).items():
                key = left_l + right_l, left_spin2 + right_spin2
                joined[key] = joined.get(key, 0) + left_ways * right_ways
        projections = joined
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
