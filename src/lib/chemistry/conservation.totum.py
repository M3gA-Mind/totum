"""What a chemical reaction cannot change."""

_interactions = use("interactions")
_particles = use("particles")


@law(
    always="Chemical reactions rearrange existing atoms and keep each element's identity.",
    source=(
        "OpenStax Chemistry 2e, §2.1, Early Ideas in Atomic Theory (conservation of "
        "matter); OpenStax Chemistry 2e, §4.1, Writing and Balancing Chemical Equations"
    ),
    source=(
        "OpenStax Chemistry 2e, §2.1, Early Ideas in Atomic Theory (conservation of "
        "matter); OpenStax Chemistry 2e, §4.1, Writing and Balancing Chemical Equations"
    ),
)
def atoms_are_conserved(r):
    """A chemical reaction rearranges atoms and never makes, destroys, or converts them."""
    left, right = r.reactants.atoms, r.products.atoms
    return all(left[element] == right[element] for element in left | right)


@law(
    always="Every chemical reaction preserves net electric charge.",
    source="OpenStax University Physics Volume 2, §5.1, Electric Charge",
    source="OpenStax University Physics Volume 2, §5.1, Electric Charge",
)
def charge_is_conserved(r):
    """The net charge before a reaction equals the net charge after it."""
    return charge(r.reactants) == charge(r.products)


@law(
    always=(
        "In this chemistry model, atom counts are conserved and masses sum fixed atomic masses; "
        "the mass defect from chemical binding energy is omitted."
    ),
    source=(
        "OpenStax Chemistry 2e, §2.1, Early Ideas in Atomic Theory (conservation of "
        "matter); OpenStax Chemistry 2e, §4.1, Writing and Balancing Chemical Equations"
    ),
    source=(
        "OpenStax Chemistry 2e, §2.1, Early Ideas in Atomic Theory (conservation of "
        "matter); OpenStax Chemistry 2e, §4.1, Writing and Balancing Chemical Equations"
    ),
)
def mass_is_conserved(r):
    """The mass of the reactants equals the mass of the products.

    The mass equivalent of the energy released is neglected, as is usual in chemistry.
    """
    return mass(r.reactants) == mass(r.products)


# Three cases to test the laws on: methane burning in oxygen, which is balanced,
# and hydrogen turning into water with nothing to supply its oxygen, which is
# not.
_hydrogen, _oxygen, _water = molecule(H * 2), molecule(O * 2), molecule(H * 2 + O)
_burn = reaction(molecule(C + H * 4) + 2 * _oxygen >> molecule(C + O * 2) + 2 * _water)
_lopsided = _hydrogen >> _water


@theorem
def burning_methane_obeys_all_three():
    """Methane burning in oxygen, CH4 + 2 O2 -> CO2 + 2 H2O, keeps its atoms,
    charge, and mass."""
    return atoms_are_conserved(_burn) and charge_is_conserved(_burn) and mass_is_conserved(_burn)


@theorem
def atoms_cannot_appear():
    """H2 -> H2O makes an oxygen atom from nothing, which two laws refuse.

    It shows the laws are not empty: they fail on a reaction that cannot happen.
    """
    return not atoms_are_conserved(_lopsided) and not mass_is_conserved(_lopsided)


@theorem
def charge_cannot_appear():
    """An Fe2+ ion cannot turn into Fe3+ on its own: the lost electron must go
    somewhere."""
    return not charge_is_conserved(ion(Fe, +2) >> ion(Fe, +3))


def _pieces(contents):
    """Every proton and electron in a mixture. Neutrons have no charge and are left out."""
    # An atom's number is how many protons it has; an ion's charge is protons
    # minus electrons.
    protons = sum(n * k * a.number for s, n in contents.amounts.items() for a, k in s.atoms.items())
    electrons = protons - sum(n * s.charge for s, n in contents.amounts.items())
    return [_particles.proton] * int(protons) + [_particles.electron] * int(electrons)


@theorem
def protons_and_electrons_only_change_places():
    """A chemical reaction also obeys the laws of `interactions`, piece by piece."""
    before, after = _pieces(_burn.reactants), _pieces(_burn.products)

    # CH4 + 2 O2 holds 6 + 4 + 32 = 42 protons and as many electrons: 84 pieces
    # in all.
    return (
        len(before) == 84
        and _interactions.charge_is_conserved(before, after)
        and _interactions.baryon_number_is_conserved(before, after)
        and _interactions.lepton_number_is_conserved(before, after)
    )


@theorem
def neutralizing_an_acid_moves_charge_but_not_protons():
    """H+ has no electron, and OH- has one more than its protons."""
    # H+ has 1 proton and no electron; OH- has 9 protons and 10 electrons. Water
    # has 10 of each.
    join = reaction(ion(H, 1) + ion(O + H, -1) >> _water)
    before, after = _pieces(join.reactants), _pieces(join.products)

    # The same 10 protons and 10 electrons on both sides, 20 pieces in all.
    return before == after and len(before) == 20
