"""What a chemical reaction cannot change."""

from totum import *

_interactions = use("interactions")
_particles = use("particles")


@law
def atoms_are_conserved(r):
    """A chemical reaction rearranges atoms and never makes, destroys, or converts them."""
    left, right = r.reactants.atoms, r.products.atoms
    return all(left[element] == right[element] for element in left | right)


@law
def charge_is_conserved(r):
    """The net charge before a reaction equals the net charge after it."""
    return charge(r.reactants) == charge(r.products)


@law
def mass_is_conserved(r):
    """The mass of the reactants equals the mass of the products.

    The mass equivalent of the energy released is neglected, as is usual in chemistry.
    """
    return mass(r.reactants) == mass(r.products)


_hydrogen, _oxygen, _water = molecule(H * 2), molecule(O * 2), molecule(H * 2 + O)
_burn = reaction(molecule(C + H * 4) + 2 * _oxygen >> molecule(C + O * 2) + 2 * _water)
_lopsided = _hydrogen >> _water


@theorem
def burning_methane_obeys_all_three():
    return atoms_are_conserved(_burn) and charge_is_conserved(_burn) and mass_is_conserved(_burn)


@theorem
def atoms_cannot_appear():
    return not atoms_are_conserved(_lopsided) and not mass_is_conserved(_lopsided)


@theorem
def charge_cannot_appear():
    return not charge_is_conserved(ion(Fe, +2) >> ion(Fe, +3))


def _pieces(contents):
    """Every proton and electron in a mixture. Neutrons have no charge and are left out."""
    protons = sum(n * k * a.number for s, n in contents.amounts.items() for a, k in s.atoms.items())
    electrons = protons - sum(n * s.charge for s, n in contents.amounts.items())
    return [_particles.proton] * int(protons) + [_particles.electron] * int(electrons)


@theorem
def protons_and_electrons_only_change_places():
    """A chemical reaction also obeys the laws of `interactions`, piece by piece."""
    before, after = _pieces(_burn.reactants), _pieces(_burn.products)
    return (
        len(before) == 84
        and _interactions.charge_is_conserved(before, after)
        and _interactions.baryon_number_is_conserved(before, after)
        and _interactions.lepton_number_is_conserved(before, after)
    )


@theorem
def neutralizing_an_acid_moves_charge_but_not_protons():
    """H+ has no electron, and OH- has one more than its protons."""
    join = reaction(ion(H, 1) + ion(O + H, -1) >> _water)
    before, after = _pieces(join.reactants), _pieces(join.products)
    return before == after and len(before) == 20
