"""Isotopes: atoms of one element with different numbers of neutrons.

Masses are of neutral atoms, electrons included. The numbers come from the `nuclides` table,
which covers every nuclide known. Abundances vary a little from place to place, so they are
written as plain representative numbers.

To find a small difference between masses, subtract `daltons` rather than `mass`. The dalton
has an uncertainty of its own, which would otherwise count once for each mass.
"""

_counting = use("counting")
_dalton = use("constants").dalton
_particles = use("particles")
_nuclides = use("nuclides")

# Each isotope once looked up, so that a later lookup gives back that one.
_found = {}


def atomic_number(atom):
    """How many protons the nucleus of an element has."""
    if len(atom.atoms) != 1:
        raise ChemError(f"{atom} is not one element")
    return next(iter(atom.atoms)).number


# Totum gives every program one name for each element, such as C. Collect
# them all here.
elements = {
    next(iter(x.atoms)).number: x for x in list(vars().values()) if isinstance(x, Structure)
}
"""Each element by its number of protons, such as `elements[6]` for carbon."""


def nucleus(protons, mass_number):
    """Look up an isotope by its protons and its total number of protons and neutrons."""
    _counting.no_truth_values(protons=protons, mass_number=mass_number)
    key = (protons, mass_number)
    if key not in _found:
        known = dict(_nuclides.nuclide(*key).properties)

        # A dalton is a twelfth of the mass of a carbon-12 atom; this gives the
        # mass with its unit.
        if "daltons" in known:
            known["mass"] = known["daltons"] * _dalton
        _found[key] = thing(_nuclides.nuclide(*key).name, **known)
    return _found[key]


def isotope(atom, mass_number):
    """Look up an isotope, such as `isotope(C, 14)`."""
    return nucleus(atomic_number(atom), mass_number)


def isotopes_of(atom):
    """Every known isotope of an element, from the lightest."""
    protons = atomic_number(atom)
    return [nucleus(protons, n.mass_number) for n in _nuclides.nuclides(protons)]


def _has_nucleon_numbers(isotope_):
    """The nucleus has a mass number, protons, and neutrons."""
    return all(name in isotope_.properties for name in ("mass_number", "protons", "neutrons"))


@law(
    when=_has_nucleon_numbers,
    source=("OpenStax University Physics Volume 3, §10.1, Properties of Nuclei"),
)
def mass_number_counts_nucleons(isotope_):
    """The mass number is the number of protons plus neutrons."""
    return isotope_.mass_number == isotope_.protons + isotope_.neutrons


def _natural_isotopes(atom):
    """The isotopes of an element found in nature, and how much of it they make up."""
    # Only isotopes found in nature have an abundance: the share of atoms that
    # are this one.
    found = [i for i in isotopes_of(atom) if "abundance" in i.properties]
    return found, sum(i.abundance for i in found)


def average_weight(atom):
    """The average atomic weight of an element, from its natural isotopes."""
    found, total = _natural_isotopes(atom)
    if abs(total - 1) > exact("0.001"):
        raise ChemError(f"the natural isotopes of {atom} make up only {float(total):.1%} of it")
    return sum(i.daltons * i.abundance for i in found) / total


def _a_natural_mixture(atom, weight):
    """The atom is one element whose natural isotopes make up all of it, to a part in 1000, and the
    weight is above zero.
    """
    return (
        len(atom.atoms) == 1
        and weight > 0 * weight
        and abs(_natural_isotopes(atom)[1] - 1) <= exact("0.001")
    )


@law(
    when=_a_natural_mixture,
    source=("OpenStax Chemistry 2e, §2.3, Atomic Structure and Symbolism, average atomic mass"),
)
def isotopes_give_the_atomic_weight(atom, weight):
    """The weight of an element is the average over its isotopes, by how common each is.

    Good to about one part in 2000, because abundances vary between samples.
    """
    return abs(average_weight(atom) - weight) < weight / 2000


@theorem
def only_a_nucleus_counts_nucleons():
    """A free neutron lists no mass number, so the law refuses it and does not call it wrong."""
    return mass_number_counts_nucleons.applies(isotope(C, 12)) and not (
        mass_number_counts_nucleons.applies(_particles.neutron)
    )


@theorem
def every_isotope_counts_its_nucleons():
    """Every isotope of tin adds up its nucleons.

    Tin is the element with the most stable isotopes.
    """
    return all(mass_number_counts_nucleons(i) for i in isotopes_of(Sn))


@theorem
def an_element_with_no_natural_isotopes_has_no_weight_to_average():
    """Carbon is a natural mixture. Technetium has no isotope in nature, and water is no element."""
    carbon = _natural_isotopes(C)[1]
    return (
        abs(carbon - 1) < exact("0.001")
        and isotopes_give_the_atomic_weight.applies(C, exact("12.011"))
        and not any(
            isotopes_give_the_atomic_weight.applies(*case)
            for case in ((Tc, exact(98)), (C, exact(0)), (water, exact(18)))
        )
    )


@theorem
def isotopes_explain_the_weight_of_every_natural_element():
    """Chlorine weighs 35.45 because it is a mixture. All 84 elements are checked.

    Lithium is the exception: its isotopes are often separated for industry, so samples differ.
    """
    # The elements with at least one isotope found in nature.
    natural = [
        x for x in elements.values() if any("abundance" in i.properties for i in isotopes_of(x))
    ]
    misfits = [x for x in natural if not isotopes_give_the_atomic_weight(x, mass(x))]
    return len(natural) == 84 and misfits == [Li]


@theorem
def an_atom_weighs_less_than_its_parts():
    """The missing mass is the energy that binds the nucleus."""
    helium = isotope(He, 4)

    # Two protons, two neutrons and two electrons, weighed one by one.
    parts = 2 * _particles.proton.mass + 2 * _particles.neutron.mass + 2 * _particles.electron.mass
    return parts * exact("0.992") < helium.mass < parts * exact("0.993")


@theorem
def chlorine_does_not_weigh_a_whole_number():
    """Chlorine is no single isotope of mass 35.

    Its weight is an average of chlorine-35 and chlorine-37.
    """
    return not isotopes_give_the_atomic_weight(Cl, exact(35))
