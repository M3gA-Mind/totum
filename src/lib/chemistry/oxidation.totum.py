"""Oxidation numbers, half-reactions, and standard potentials.

An oxidation number is the charge that an atom would have if every bond gave both of its
electrons to the more electronegative atom of the pair. Here they are worked out from drawn
molecules, so a reaction shows what lost electrons and what gained them. Half-reactions add up
to whole ones, a table of standard potentials says which metal dissolves in which acid, and
Gibbs energies (not volts) add along a chain of steps.
"""

# The least common multiple, to make the electrons of two halves equal.
from math import lcm as _lcm

use("sources")

# Other programs of the library that this one builds on, and Faraday's
# constant: the charge of a mole of electrons.
_counting = use("counting")
_trends = use("periodic_trends")
_isotopes = use("isotopes")
_electrochemistry = use("electrochemistry")
_faraday = use("constants").faraday

# Pauling electronegativity of manganese, which `periodic_trends` leaves out. Source, as for its
# table: https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/JSON (column Electronegativity).
_MORE = {Mn: "1.55"}

# Two different atoms closer than this are a close call. Pauling's phosphorus (2.19) is just
# below hydrogen (2.2), yet phosphine is written with phosphorus at -3, so it is refused.
_CLOSE = exact("0.05")


def electronegativity(atom):
    """How strongly an atom pulls shared electrons, on Pauling's scale."""
    if atom in _trends.elements:
        return _trends.electronegativity(atom)
    if atom in _MORE:
        return exact(_MORE[atom])
    raise ChemError(f"no electronegativity is listed for {atom}")


def _atom(drawn):
    """The element of an atom in a drawing."""
    return _isotopes.elements[drawn.element.number]


def _elements(species):
    """The element of each atom, in the order drawn (or listed, if not
    drawn)."""
    if species.graph is not None:
        return tuple(_atom(a) for a in species.graph.atoms)
    return tuple(species.atoms)


def _number(graph, i):
    """The oxidation number of atom i of a drawing.

    It starts from the charge drawn on the atom. Each bond to a more
    electronegative atom adds its order; each bond to a less one takes it
    away. A bond to its own element changes nothing."""
    here, total = graph.atoms[i], graph.atoms[i].charge
    for j in graph.neighbours[i]:
        there = graph.atoms[j]
        if there.element.number != here.element.number:
            # A close call is refused rather than decided either way.
            gap = electronegativity(_atom(there)) - electronegativity(_atom(here))
            if abs(gap) < _CLOSE:
                raise ChemError(
                    f"{_atom(here)} and {_atom(there)} are too close in electronegativity"
                )

            # The other atom pulls harder: this one gives up the bond's
            # electrons, one for each shared pair, and its number rises.
            order = graph.orders[frozenset((i, j))]
            total += order if gap > 0 else -order
    return total


def oxidation_numbers(species):
    """The oxidation number of each atom, in the order the species was drawn.

    Each bond gives its electrons to the more electronegative atom, and a bond between atoms of
    one element gives one to each. A lone atom or ion has its charge. Atoms that touch only their
    own kind keep the charge drawn, so ozone as O=O(+)-O(-) gives 0, +1, -1, not three zeros.

    That is one Lewis form. The other, with the ends swapped, gives -1, +1, 0, so in the hybrid
    the ends are -1/2 each and the middle atom is +1. Books that give ozone a plain 0 for every
    atom are quoting the average, which is what the numbers always add up to.
    """
    # Nothing at all has no numbers. Undrawn, only a lone atom or ion can be
    # numbered: by its charge.
    if not species.atoms:
        return ()
    if species.graph is None:
        if sum(species.atoms.values()) == 1:
            return (charge(species),)
        raise ChemError(f"the bonds of {species} are not known; draw it, as in H - O - H")
    return tuple(_number(species.graph, i) for i in range(len(species.graph.atoms)))


def oxidation_state(species, element):
    """The oxidation number of an element in a species, if all its atoms agree."""
    # Every number that atoms of this element have here; there must be one.
    pairs = zip(_elements(species), oxidation_numbers(species), strict=True)
    found = {n for a, n in pairs if a == element}
    if len(found) != 1:
        raise ChemError(f"{element} in {species} has the numbers {sorted(found)}, not one")
    return found.pop()


def _decidable(species, element, number):
    """The species is drawn (or is one atom), and no bond in it is a close call."""
    try:
        oxidation_numbers(species)
    except ChemError:
        return False
    return True


@law(
    when=_decidable,
    source="OpenStax Chemistry 2e, §4.2, Classifying Chemical Reactions (oxidation numbers)",
    source="OpenStax Chemistry 2e, §4.2, Classifying Chemical Reactions (oxidation numbers)",
)
def oxidation_number_of(species, element, number):
    """An atom's oxidation number is its charge after each bond gives its electrons away.

    Approximate: it is bookkeeping, and for bonds between close atoms, such as C and S, only a
    convention.
    """
    _counting.no_truth_values(number=number)
    return oxidation_state(species, element) == number


def _one_for_each_atom(species, numbers):
    """There is one number for each atom of the species."""
    # `atoms` counts each element, so their sum is the number of atoms.
    return len(numbers) == sum(species.atoms.values())


@law(
    when=_one_for_each_atom,
    source="OpenStax Chemistry 2e, §17.1, Review of Redox Chemistry",
    source="OpenStax Chemistry 2e, §17.1, Review of Redox Chemistry",
)
def numbers_add_up_to_the_charge(species, numbers):
    """The oxidation numbers of all atoms of a species add up to its charge."""
    return sum(numbers) == charge(species)


def _by_element(mixture):
    """For each element, by its symbol, the number of every one of its atoms
    in a mixture: each molecule counted as many times as it appears."""
    found = {}
    for species, times in mixture.amounts.items():
        for a, n in zip(_elements(species), oxidation_numbers(species), strict=True):
            found.setdefault(str(a), []).extend([n] * times)
    return found


def number_changes(reaction):
    """For each element, the oxidation numbers of its atoms added up, after minus before."""
    before, after = _by_element(reaction.reactants), _by_element(reaction.products)
    return {e: sum(after.get(e, [])) - sum(before.get(e, [])) for e in sorted(before | after)}


def disproportionated(reaction):
    """The elements of one reactant whose atoms all start alike and end both higher and lower."""
    before, after = _by_element(reaction.reactants), _by_element(reaction.products)

    # For each element, the reactants that hold it.
    holders = {
        e: [s for s in reaction.reactants.amounts if e in map(str, _elements(s))] for e in before
    }

    # One reactant holds it, all its atoms there have one number, and in the
    # products some are below that number and some above.
    return tuple(
        e
        for e in sorted(before)
        if len(holders[e]) == 1
        and len(set(before[e])) == 1
        and min(after.get(e, [0])) < before[e][0] < max(after.get(e, [0]))
    )


def oxidized(reaction):
    """The elements whose oxidation numbers rise, which is losing electrons."""
    # An element that splits both rises and falls, so it counts here too.
    split = disproportionated(reaction)
    return tuple(e for e, change in number_changes(reaction).items() if change > 0 or e in split)


def reduced(reaction):
    """The elements whose oxidation numbers fall, which is gaining electrons."""
    split = disproportionated(reaction)
    return tuple(e for e, change in number_changes(reaction).items() if change < 0 or e in split)


def electrons_transferred(reaction):
    """The electrons that the changes in oxidation number need, per firing of the reaction.

    For a half-reaction, it is what it takes up or gives off. An element that disproportionates
    is counted atom by atom, since its numbers rise and fall together.
    """
    before, after = _by_element(reaction.reactants), _by_element(reaction.products)
    split, lost, gained = disproportionated(reaction), 0, 0

    # Count electrons lost and gained. For most elements the net change is
    # enough; one that splits is counted atom by atom from where it started.
    for e, change in number_changes(reaction).items():
        if e in split:
            start = before[e][0]
            lost += sum(n - start for n in after[e] if n > start)
            gained += sum(start - n for n in after[e] if n < start)
        else:
            lost, gained = lost + max(change, 0), gained + max(-change, 0)

    # In a half-reaction only one side changes, so the larger is the count.
    return max(lost, gained)


def _numbered(reaction):
    """Every species in the reaction is drawn (or one atom), and no bond is a close call."""
    try:
        number_changes(reaction)
    except ChemError:
        return False
    return True


@law(
    when=_numbered,
    source="OpenStax Chemistry 2e, §17.1, Review of Redox Chemistry (half-reaction method)",
    source="OpenStax Chemistry 2e, §17.1, Review of Redox Chemistry (half-reaction method)",
)
def electrons_lost_equal_electrons_gained(reaction):
    """In a balanced reaction, the oxidation numbers that rise do so as much as the rest fall."""
    # Electrons are neither made nor lost: every one given is taken.
    changes = list(number_changes(reaction).values())
    return sum(c for c in changes if c > 0) == -sum(c for c in changes if c < 0)


def add_reactions(first, second, first_times=1, second_times=1):
    """Add two reactions side by side, and cancel what stands on both sides."""
    _counting.no_truth_values(first_times=first_times, second_times=second_times)
    for name, times in (("first_times", first_times), ("second_times", second_times)):
        if times < 1:
            raise ChemError(f"{name} must be a whole number of at least 1: it is {times}")

    # Put every reactant on the left and every product on the right, each
    # taken as many times as its reaction is.
    left, right = {}, {}
    for r, k in ((first, first_times), (second, second_times)):
        for s, n in r.reactants.amounts.items():
            left[s] = left.get(s, 0) + k * n
        for s, n in r.products.amounts.items():
            right[s] = right.get(s, 0) + k * n

    # What stands on both sides, such as electrons, cancels.
    for s in list(left):
        common = min(left[s], right.get(s, 0))
        left[s] -= common
        right[s] = right.get(s, 0) - common

    # Write what is left as a reaction again.
    parts = [[x * n for x, n in side.items() if n > 0] for side in (left, right)]
    if not all(parts):
        raise ChemError("nothing is left on one side once the two reactions are added")
    return sum(parts[0][1:], parts[0][0]) >> sum(parts[1][1:], parts[1][0])


def combine(giving, taking):
    """Add a half-reaction that gives off electrons to one that takes them up, so they cancel."""
    given, taken = amount(electron, giving.products), amount(electron, taking.reactants)
    if not given or not taken:
        raise ChemError("combine needs a half that gives off electrons and one that takes them up")

    # Take each half as often as it needs for both to move the same
    # electrons: 2 and 3 become 6, by three of one and two of the other.
    both = _lcm(given, taken)
    return add_reactions(giving, taking, both // given, both // taken)


def _swap_electrons(giving, taking, whole):
    """The first half-reaction gives off electrons and the second takes them up."""
    return amount(electron, giving.products) > 0 and amount(electron, taking.reactants) > 0


@law(
    when=_swap_electrons,
    source=(
        "OpenStax Chemistry 2e, §17.2, Galvanic Cells; OpenStax Chemistry 2e, §17.1, "
        "Review of Redox Chemistry"
    ),
    source=(
        "OpenStax Chemistry 2e, §17.2, Galvanic Cells; OpenStax Chemistry 2e, §17.1, "
        "Review of Redox Chemistry"
    ),
)
def half_reactions_add_up(giving, taking, whole):
    """Half-reactions, with the electrons made equal, add up to the whole reaction."""
    return combine(giving, taking) == whole


# Ions and molecules drawn with their bonds and charges, so that each atom
# can be numbered: the hydrogen ion, sulfate, nitrate, ammonium,
# permanganate, mercury(I), alane (AlH3), and phosphine (PH3).
_H = ion(H, 1)
_sulfate = ion(S(double - O, double - O, O(charge=-1), O(charge=-1)))
_nitrate = ion(N(double - O, O(charge=-1), O(charge=-1), charge=1))
_ammonium = ion(N(H * 4, charge=1))
_permanganate = ion(Mn(double - O, double - O, double - O, O(charge=-1)))
_mercurous = ion(Hg(charge=1) - Hg(charge=1))
_alane = molecule(Al(H, H, H))
_phosphine = molecule(P(H, H, H))


def _metal(atom, charge_, volts):
    """A row of the table for a metal: its ion takes up electrons and
    becomes the metal, at this potential."""
    return (reaction(ion(atom, charge_) + charge_ * electron >> molecule(atom)), volts)


def _book(text, unit):
    """A number from an OpenStax table. The book gives no uncertainty, so it is taken as one unit
    in the last digit printed, and the bound is three times that."""
    return measured(f"{text}(1) {unit}", "openstax-chemistry-2e")


# Standard potentials of half-reactions in acid at 25 degrees Celsius, in volts against
# hydrogen, from OpenStax, Chemistry 2e, appendix L (https://openstax.org/books/chemistry-2e/
# pages/l-standard-electrode-half-cell-potentials). H+ stands for the H3O+ printed there. Each
# was measured, and is written as text so that `standard_potential` can mark it. Hydrogen's
# zero is not measured: it is the definition of the scale.
_TABLE = {
    "Ag+/Ag": _metal(Ag, 1, "0.7996"),
    "Au3+/Au": _metal(Au, 3, "1.498"),
    "Cu2+/Cu": _metal(Cu, 2, "0.337"),
    "Zn2+/Zn": _metal(Zn, 2, "-0.7618"),
    "Fe2+/Fe": _metal(Fe, 2, "-0.447"),
    "Pb2+/Pb": _metal(Pb, 2, "-0.1262"),
    "Mg2+/Mg": _metal(Mg, 2, "-2.372"),
    "Al3+/Al": _metal(Al, 3, "-1.662"),
    "Ni2+/Ni": _metal(Ni, 2, "-0.257"),
    "Cr3+/Cr": _metal(Cr, 3, "-0.744"),
    "Cr2+/Cr": _metal(Cr, 2, "-0.913"),
    "Hg2+/Hg": _metal(Hg, 2, "0.851"),
    "Cu+/Cu": _metal(Cu, 1, "0.521"),
    "Cu2+/Cu+": (reaction(ion(Cu, 2) + electron >> ion(Cu, 1)), "0.153"),
    "Cr3+/Cr2+": (reaction(ion(Cr, 3) + electron >> ion(Cr, 2)), "-0.407"),
    "Hg2+/Hg2^2+": (reaction(2 * ion(Hg, 2) + 2 * electron >> _mercurous), "0.92"),
    "Hg2^2+/Hg": (reaction(_mercurous + 2 * electron >> 2 * molecule(Hg)), "0.7973"),
    "H+/H2": (reaction(2 * _H + 2 * electron >> hydrogen), "0"),
    "NO3-/NO": (reaction(_nitrate + 4 * _H + 3 * electron >> nitric_oxide + 2 * water), "0.957"),
    "MnO4-/Mn2+": (
        reaction(_permanganate + 8 * _H + 5 * electron >> ion(Mn, 2) + 4 * water),
        "1.507",
    ),
    "O2/H2O2": (reaction(oxygen + 2 * _H + 2 * electron >> hydrogen_peroxide), "0.695"),
    "H2O2/H2O": (reaction(hydrogen_peroxide + 2 * _H + 2 * electron >> 2 * water), "1.776"),
}

# The names of every couple in the table, for other programs to look up.
couples = tuple(_TABLE)


def half_reaction(couple):
    """The half-reaction of a couple such as "Cu2+/Cu", written as electrons taken up."""
    if couple not in _TABLE:
        raise ChemError(f"{couple} is not in the table; the couples are {', '.join(_TABLE)}")
    return _TABLE[couple][0]


def standard_potential(couple):
    """The standard potential of a couple against hydrogen: measured, except that hydrogen's own is
    zero by definition."""
    # Looking up the half-reaction refuses a couple that is not listed.
    half_reaction(couple)
    volts = _TABLE[couple][1]
    return quantity("0 V") if volts == "0" else _book(volts, "V")


def electrons_taken(couple):
    """How many electrons the half-reaction of a couple takes up."""
    return amount(electron, half_reaction(couple).reactants)


def cell_voltage(taking, giving):
    """The standard voltage of a cell where the first couple takes electrons from the second."""
    # The couple that takes electrons has the higher potential in a cell
    # that runs on its own, so a positive voltage is one that runs.
    return standard_potential(taking) - standard_potential(giving)


def cell_energy(taking, giving):
    """The change in Gibbs energy per mole of that cell's reaction, which moves as many electrons
    as both half-reactions can share."""
    # Delta G = -n F E, with n the electrons moved and F Faraday's constant.
    moved = _lcm(electrons_taken(taking), electrons_taken(giving))
    return _electrochemistry.cell_gibbs_change(moved, cell_voltage(taking, giving))


def voltage_from_gibbs(electrons, gibbs):
    """The voltage of a cell from the Gibbs energy of its reaction (the reverse of
    `cell_gibbs_change` in `electrochemistry`)."""
    _counting.no_truth_values(electrons=electrons)
    if electrons < 1:
        raise ChemError(f"the number of electrons must be at least 1: it is {electrons}")

    # E = -Delta G / (n F), solved from Delta G = -n F E.
    return -gibbs / (electrons * _faraday)


def _listed(metal, acid):
    """Both couples are in the table."""
    return metal in _TABLE and acid in _TABLE


# The couples of the table that are a metal and its ion.
_METALS = (
    "Ag+/Ag",
    "Au3+/Au",
    "Cu2+/Cu",
    "Zn2+/Zn",
    "Fe2+/Fe",
    "Pb2+/Pb",
    "Mg2+/Mg",
    "Al3+/Al",
    "Ni2+/Ni",
    "Cr3+/Cr",
    "Cr2+/Cr",
    "Hg2+/Hg",
    "Cu+/Cu",
    "Hg2^2+/Hg",
)


def _metal_in_acid(metal, acid):
    """The first couple is a metal and its ion, and the second takes up hydrogen ions."""
    return metal in _METALS and acid in _TABLE and amount(_H, _TABLE[acid][0].reactants) > 0


@law(
    when=_metal_in_acid,
    source=(
        "OpenStax Chemistry 2e, §17.3, Electrode and Cell Potentials (spontaneity from "
        "standard potentials)"
    ),
    source=(
        "OpenStax Chemistry 2e, §17.3, Electrode and Cell Potentials (spontaneity from "
        "standard potentials)"
    ),
)
def dissolves_in(metal, acid):
    """A metal dissolves in an acid if the acid's oxidant can take its electrons downhill in energy.

    Approximate: it looks at energy only, at standard concentrations. A coating, such as the
    oxide on aluminium, or a slow step can stop what the energy allows.
    """
    # The acid takes the electrons, the metal gives them; downhill is below
    # zero.
    return cell_energy(acid, metal) < quantity("0 J/mol")


def latimer_voltage(steps):
    """The potential of the couple that a chain of steps adds up to, by adding Gibbs energies."""
    # Each step's Gibbs energy, -n F E, added from zero; then back to volts
    # over all the electrons of the chain.
    one = quantity("0 J/mol")
    gibbs = sum(
        (
            _electrochemistry.cell_gibbs_change(electrons_taken(c), standard_potential(c))
            for c in steps
        ),
        one,
    )
    return voltage_from_gibbs(sum(electrons_taken(c) for c in steps), gibbs)


def _chain(steps, whole):
    """The steps' half-reactions, added up, make the whole half-reaction, or several of it."""
    if not steps or whole not in _TABLE or any(step not in _TABLE for step in steps):
        return False

    # Add the steps, so that what one makes and the next uses cancels.
    total = half_reaction(steps[0])
    for step in steps[1:]:
        total = add_reactions(total, half_reaction(step))

    # The sum must be the whole half-reaction taken n / k times, where n and
    # k are their electrons.
    n, k = amount(electron, total.reactants), electrons_taken(whole)
    half = half_reaction(whole)
    return total == (n // k * half.reactants >> n // k * half.products)


@law(
    when=_chain,
    source=(
        "OpenStax Chemistry 2e, §16.4, Free Energy (a state function); OpenStax Chemistry "
        "2e, §17.4, Potential, Free Energy, and Equilibrium"
    ),
    source=(
        "OpenStax Chemistry 2e, §16.4, Free Energy (a state function); OpenStax Chemistry "
        "2e, §17.4, Potential, Free Energy, and Equilibrium"
    ),
)
def gibbs_energy_adds(steps, whole):
    """Along a chain of steps, Gibbs energies add, not volts (Latimer).

    Exact for the true values, so a table can only agree to the bounds of its numbers, which are
    a few millivolts for the ones here.
    """
    return agrees(latimer_voltage(steps), standard_potential(whole))


def _meets(species, producing, reducing):
    """The first half-reaction makes the species, and the second uses it up."""
    return (
        _listed(producing, reducing)
        and species in half_reaction(producing).products.amounts
        and species in half_reaction(reducing).reactants.amounts
    )


@law(
    when=_meets,
    source=(
        "OpenStax Chemistry 2e, §4.2, Classifying Chemical Reactions "
        "(disproportionation); OpenStax Chemistry 2e, §17.3, Electrode and Cell "
        "Potentials"
    ),
    source=(
        "OpenStax Chemistry 2e, §4.2, Classifying Chemical Reactions "
        "(disproportionation); OpenStax Chemistry 2e, §17.3, Electrode and Cell "
        "Potentials"
    ),
)
def disproportionates(species, producing, reducing):
    """A species splits into a higher and a lower state if it is easier to reduce than to make.

    Approximate: the energy allows it, in acid at standard concentrations; speed is not looked at.
    """
    # Reducing it is downhill by more than making it is uphill.
    return standard_potential(reducing) > standard_potential(producing)


# Oxidation numbers from OpenStax, Chemistry 2e, section 4.2 (https://openstax.org/books/
# chemistry-2e/pages/4-2-classifying-chemical-reactions), examples 4.5 and 4.6 and the exercise
# after them. Manganese +7 follows from the five electrons of its half-reaction in appendix L.
_BOOK = [
    (hydrogen_sulfide, S, -2),
    (_sulfate, S, 6),
    (_nitrate, N, 5),
    (_ammonium, N, -3),
    (_alane, Al, 3),
    (_alane, H, -1),
    (hydrogen_peroxide, O, -1),
    (ethylene, C, -2),
    (carbon_dioxide, C, 4),
    (water, O, -2),
    (oxygen, O, 0),
    (_permanganate, Mn, 7),
]

# Two reactions of OpenStax example 4.6: ethylene burns, and hydrogen
# peroxide splits into oxygen and water.
_ethylene_burns = reaction(ethylene + 3 * oxygen >> 2 * carbon_dioxide + 2 * water)
_peroxide_splits = reaction(2 * hydrogen_peroxide >> oxygen + 2 * water)


@theorem
def no_electrons_and_no_copies_of_a_reaction_are_refused():
    """A cell that moves no electrons has no voltage, and a reaction added 0 times is nothing."""
    # Each of the four must be refused, with a message that says why.
    refused = 0
    for ask in (
        lambda: voltage_from_gibbs(0, quantity("-100 kJ/mol")),
        lambda: voltage_from_gibbs(-2, quantity("-100 kJ/mol")),
        lambda: add_reactions(_ethylene_burns, _peroxide_splits, 0, 1),
        lambda: add_reactions(_ethylene_burns, _peroxide_splits, 1, -1),
    ):
        try:
            ask()
        except ChemError as error:
            refused += "at least 1" in str(error)
    return refused == 4


@theorem
def oxidation_numbers_match_the_textbook_and_wrong_ones_are_false():
    """Twelve numbers from OpenStax come out of the drawings, and carbon at
    +2 in CO2 or sulfur at +4 in sulfate is false."""
    return all(oxidation_number_of(*row) for row in _BOOK) and not (
        oxidation_number_of(carbon_dioxide, C, 2) or oxidation_number_of(_sulfate, S, 4)
    )


@theorem
def oxidation_numbers_need_bonds_and_a_clear_winner():
    """A formula alone has no bonds, and phosphine is a close call for hydrogen."""
    return not (
        oxidation_number_of.applies(molecule(H * 2 + O), O, -2)
        or oxidation_number_of.applies(_phosphine, P, -3)
    )


@theorem
def oxidation_numbers_add_up_to_the_charge():
    """Also for nitric oxide, ozone, and mercury(I); water with all atoms at +1 does not."""
    species = [x for x, _, _ in _BOOK] + [nitric_oxide, ozone, _mercurous]

    # Water has three atoms, so two numbers are outside the law's range.
    return (
        all(numbers_add_up_to_the_charge(x, oxidation_numbers(x)) for x in species)
        and not numbers_add_up_to_the_charge(water, (1, 1, 1))
        and not numbers_add_up_to_the_charge.applies(water, (1, 1))
    )


@theorem
def ozone_as_drawn_has_a_middle_atom_at_plus_one():
    """One Lewis form of ozone gives 0, +1, -1. In the hybrid the ends are -1/2 each."""
    return sorted(oxidation_numbers(ozone)) == [-1, 0, 1] and sum(oxidation_numbers(ozone)) == 0


@theorem
def burning_ethylene_oxidizes_carbon_and_reduces_oxygen():
    """OpenStax example 4.6e: carbon goes from -2 to +4, oxygen from 0 to -2. Twelve electrons."""
    return (
        oxidized(_ethylene_burns) == ("C",)
        and reduced(_ethylene_burns) == ("O",)
        and electrons_transferred(_ethylene_burns) == 12
    )


@theorem
def hydrogen_peroxide_oxidizes_and_reduces_itself():
    """OpenStax example 4.6c: oxygen goes from -1 to 0 and to -2. Two electrons move."""
    return (
        disproportionated(_peroxide_splits) == ("O",)
        and oxidized(_peroxide_splits) == reduced(_peroxide_splits) == ("O",)
        and electrons_transferred(_peroxide_splits) == 2
        and disproportionated(_ethylene_burns) == ()
    )


@theorem
def electrons_lost_equal_electrons_gained_only_when_balanced():
    """Zinc and one silver ion lose 2 and gain 1, so the law fails; a formula
    without bonds cannot be numbered, so it is out of range."""
    unbalanced = molecule(Zn) + ion(Ag, 1) >> ion(Zn, 2) + molecule(Ag)
    formulas = molecule(H * 2) + molecule(O * 2) >> molecule(H * 2 + O * 2)
    return (
        electrons_lost_equal_electrons_gained(_ethylene_burns)
        and electrons_lost_equal_electrons_gained(_peroxide_splits)
        and not electrons_lost_equal_electrons_gained(unbalanced)
        and not electrons_lost_equal_electrons_gained.applies(formulas)
    )


@theorem
def oxidation_numbers_give_the_electrons_of_every_half_reaction():
    """The table's counts come from balancing charge; these come from electronegativity."""
    # For every couple, the electrons that the numbers need are those the
    # half-reaction takes up.
    return all(electrons_transferred(half_reaction(c)) == electrons_taken(c) for c in couples)


@theorem
def the_solver_finds_the_same_five_electrons_for_manganese():
    """`balance` knows nothing of electronegativity."""
    # Balancing atoms and charge alone puts five electrons in, and the
    # oxidation numbers, from +7 to +2, need five too.
    solved = balance(_permanganate + _H + electron >> ion(Mn, 2) + water)
    return amount(electron, solved.reactants) == electrons_transferred(solved) == 5


# Zinc gives electrons (its half-reaction turned around) and copper's ion
# takes them: the Daniell cell. A second cell gives them to silver ions.
_zinc_gives, _copper_takes = half_reaction("Zn2+/Zn").reverse(), half_reaction("Cu2+/Cu")
_daniell = reaction(molecule(Zn) + ion(Cu, 2) >> ion(Zn, 2) + molecule(Cu))
_silver_cell = reaction(molecule(Zn) + 2 * ion(Ag, 1) >> ion(Zn, 2) + 2 * molecule(Ag))


@theorem
def half_reactions_make_the_daniell_cell_and_a_silver_cell():
    """Two electrons for silver need two ions, so the halves are scaled before they add."""
    silver = half_reaction("Ag+/Ag")

    # Copper's half does not make the silver cell, and copper's ion takes
    # electrons rather than giving them, so it cannot be the first half.
    return (
        half_reactions_add_up(_zinc_gives, _copper_takes, _daniell)
        and half_reactions_add_up(_zinc_gives, silver, _silver_cell)
        and not half_reactions_add_up(_zinc_gives, _copper_takes, _silver_cell)
        and not half_reactions_add_up.applies(_copper_takes, silver, _daniell)
    )


@theorem
def a_daniell_cell_agrees_with_electrochemistry():
    """`electrochemistry` has its own potentials, from the same book, and its own cell energy."""
    # The Daniell cell's voltage, and lead's potential, as the two
    # programs give them.
    volts = cell_voltage("Cu2+/Cu", "Zn2+/Zn")
    return agrees(volts, _electrochemistry.standard_voltage(ion(Cu, 2), ion(Zn, 2))) and agrees(
        standard_potential("Pb2+/Pb"), _electrochemistry.potentials[ion(Pb, 2)]
    )


# Gibbs energy of formation of aqueous ions in kJ/mol, from OpenStax, Chemistry 2e, appendix G
# (https://openstax.org/books/chemistry-2e/pages/g-standard-thermodynamic-properties-for-
# selected-substances). They were found from heat and entropy, not from volts. Measured, with one
# unit in the last digit as the uncertainty, as for the potentials.
_FORMATION = {
    "Cu2+/Cu": "65.49",
    "Cu+/Cu": "50.2",
    "Zn2+/Zn": "-147.1",
    "Ag+/Ag": "77.11",
    "Pb2+/Pb": "-24.43",
    "Mg2+/Mg": "-454.8",
    "Al3+/Al": "-485",
    "Ni2+/Ni": "-46.4",
}


def _from_heat(couple, electrons=None):
    """M^n+ + n/2 H2 -> M + n H+ has the formation energy of the ion, turned around."""
    # H2, H+ and the metal all have zero by definition, so only the ion
    # counts. `electrons` can force a wrong count, to show it is caught.
    return voltage_from_gibbs(
        electrons or electrons_taken(couple), -_book(_FORMATION[couple], "kJ/mol")
    )


def _gap(couple):
    """How far the potential from formation energy is from the table's."""
    return abs(_from_heat(couple) - standard_potential(couple))


@theorem
def potentials_follow_from_formation_energies_for_copper_zinc_silver_and_lead():
    """A second route to the same number, and a wrong one: the bounds of both overlap."""
    # The wrong route counts one electron for Cu2+ instead of two.
    close = ("Cu2+/Cu", "Cu+/Cu", "Zn2+/Zn", "Ag+/Ag", "Pb2+/Pb")
    return all(agrees(_from_heat(c), standard_potential(c)) for c in close) and (
        abs(_from_heat("Cu2+/Cu", 1) - standard_potential("Cu2+/Cu")) > quantity("0.3 V")
    )


@theorem
def magnesium_and_nickel_disagree_by_about_15_millivolts():
    """The two tables of one book differ by 15 to 17 mV for these, far beyond their bounds.

    Aluminium differs by 13.5 mV, but its formation energy has three digits, so its bound of
    13 mV is as wide as the gap, and it is left out.
    """
    # The two routes disagree beyond their bounds, by 10 to 25 mV.
    return all(
        not agrees(_from_heat(c), standard_potential(c))
        and quantity("10 mV") < _gap(c) < quantity("25 mV")
        for c in ("Mg2+/Mg", "Ni2+/Ni")
    )


@theorem
def the_daniell_cell_energy_agrees_with_heat():
    """Zn + Cu2+ -> Zn2+ + Cu from formation energies is -147.1 - 65.49 = -212.59 kJ/mol."""
    # The ions' formation energies, from appendix G; the metals' are zero.
    heat = _book("-147.1", "kJ/mol") - _book("65.49", "kJ/mol")
    return agrees(cell_energy("Cu2+/Cu", "Zn2+/Zn"), heat)


# A metal in a bath of acid, and what was seen. H+ is a non-oxidizing acid such as hydrochloric
# or dilute sulfuric, and NO3- is nitric acid. Sources: OpenStax 4.2 (Zn + 2 HCl -> ZnCl2 + H2);
# Wikipedia, Reactivity series (Fe + H2SO4 -> FeSO4 + H2; "Copper and silver will react with
# nitric acid"); Wikipedia, Silver ("not attacked by non-oxidising acids", but "dissolves
# readily in ... dilute or concentrated nitric acid"); Wikipedia, Aqua regia ("neither
# constituent acid can dissolve significant quantities" of gold alone).
_SEEN = [
    ("Zn2+/Zn", "H+/H2", True),
    ("Fe2+/Fe", "H+/H2", True),
    ("Ag+/Ag", "H+/H2", False),
    ("Ag+/Ag", "NO3-/NO", True),
    ("Cu2+/Cu", "NO3-/NO", True),
    ("Au3+/Au", "H+/H2", False),
    ("Au3+/Au", "NO3-/NO", False),
]


@theorem
def the_metals_that_dissolve_are_those_seen_to():
    """Sodium is not in the table, so the law has nothing to say about it.

    Nor has it anything to say if the first couple is not a metal (hydrogen peroxide, or the
    copper ions of Cu2+/Cu+), or if the second takes up no hydrogen ions (Cu2+/Cu).
    """
    # The law gives what was seen for every pair, and is silent outside it.
    return (
        all(dissolves_in(m, a) == seen for m, a, seen in _SEEN)
        and not dissolves_in.applies("Na+/Na", "H+/H2")
        and not dissolves_in.applies("H2O2/H2O", "H+/H2")
        and not dissolves_in.applies("Cu2+/Cu+", "NO3-/NO")
        and not dissolves_in.applies("Zn2+/Zn", "Cu2+/Cu")
    )


@theorem
def copper_and_chromium_steps_add_by_gibbs_energy_but_not_by_volts():
    """Copper's volts add to 0.674, and chromium's plain average is -0.66, not -0.744."""
    # Two steps each: Cu2+ to Cu+ to Cu, and Cr3+ to Cr2+ to Cr. Adding or
    # averaging the volts, the wrong ways, misses by far more than the bounds.
    cu, cr = ("Cu2+/Cu+", "Cu+/Cu"), ("Cr3+/Cr2+", "Cr2+/Cr")
    volts = sum((standard_potential(c) for c in cu), quantity("0 V"))
    average = sum((standard_potential(c) for c in cr), quantity("0 V")) / 2
    return (
        gibbs_energy_adds(cu, "Cu2+/Cu")
        and gibbs_energy_adds(cr, "Cr3+/Cr")
        and abs(volts - standard_potential("Cu2+/Cu")) > quantity("0.3 V")
        and abs(average - standard_potential("Cr3+/Cr")) > quantity("70 mV")
        and not gibbs_energy_adds.applies(cu, "Ag+/Ag")
        and not gibbs_energy_adds.applies(cr, "Cu2+/Cu")
        and not gibbs_energy_adds.applies((), "Cu2+/Cu")
    )


@theorem
def the_mercury_rows_of_the_table_agree_within_their_bounds():
    """Two steps add to 0.8587 V, and the table says 0.851 V. The first step is given as 0.92,
    one unit of 0.01 V, so the 7.6 mV between them is well inside its bound of 30 mV.

    Whether the rows are really inconsistent cannot be told from this table.
    """
    # Hg2+ to Hg2^2+ (two mercury atoms sharing a bond), then to the metal.
    steps = ("Hg2+/Hg2^2+", "Hg2^2+/Hg")
    return gibbs_energy_adds(steps, "Hg2+/Hg") and not gibbs_energy_adds.applies(steps, "Cu2+/Cu")


@theorem
def copper_one_and_hydrogen_peroxide_disproportionate_but_iron_two_does_not():
    """Copper(I) is easier to reduce (0.521 V) than to make (0.153 V), as is hydrogen peroxide.

    Wikipedia, Copper(I) chloride: in water it "slowly undergoes disproportionation"; OpenStax
    example 4.6c does the same for hydrogen peroxide.
    """
    # Each split, written out: one half run backwards makes the species, and
    # the other uses it up. Chromium(II) does not split; zinc and Cu2+ are
    # not what the halves make and use, so they are out of range.
    cuprous = ion(Cu, 1)
    copper = combine(half_reaction("Cu2+/Cu+").reverse(), half_reaction("Cu+/Cu"))
    peroxide = combine(half_reaction("O2/H2O2").reverse(), half_reaction("H2O2/H2O"))
    return (
        disproportionates(cuprous, "Cu2+/Cu+", "Cu+/Cu")
        and disproportionates(hydrogen_peroxide, "O2/H2O2", "H2O2/H2O")
        and copper == reaction(2 * cuprous >> ion(Cu, 2) + molecule(Cu))
        and peroxide == _peroxide_splits
        and disproportionated(copper) == ("Cu",)
        and not disproportionates(ion(Cr, 2), "Cr3+/Cr2+", "Cr2+/Cr")
        and not disproportionates.applies(ion(Zn, 2), "Cr3+/Cr2+", "Cr2+/Cr")
        and not disproportionates.applies(ion(Cu, 2), "Cu2+/Cu+", "Cu2+/Cu")
    )
