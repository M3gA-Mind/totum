"""Mix things that nobody told Totum about, and see what it predicts.

Nothing here looks a reaction up. `mix` takes the atoms that go in, tries every mixture of the
molecules on a shelf that has the same atoms, and picks the one with the strongest bonds. Change
the last lines of this file to try your own.

The answer is where the atoms would like to end up, and not what you would see:

- It says nothing about speed. Hydrogen and oxygen wait for years until there is a spark.
- It leaves out entropy, and takes everything as a gas. Both matter when little heat is at stake.
- It only finds molecules that are on the shelf, and cannot warn you of one that is not.
- Bond energies are averages, so it can be wrong, even about the direction. Three of the theorems
  below show that, against measured heats.

If a molecule on the shelf has a bond whose energy is not listed, `mix` names it rather than guess.

`mix` can also weigh molecules by their electrons, if you hand it `reaction_heats`. It does so only
if every molecule that could come out is listed there, and else goes back to bonds. Each answer says
which of the two it rests on. The two are never added: bond energies are for room temperature, and
heats from electrons are at absolute zero. `carbon_monoxide_and_steam` does this, and takes minutes.
"""

from functools import cache

use("sources")

# Library programs: average bond energies, and heats of reaction from heats of
# formation.
bonds = use("molecules")
heats = use("thermodynamics")

# Molecules that are not ready to use, drawn here from their atoms and bonds.
helium = molecule(He)
noble_gases = {molecule(atom) for atom in (He, Ne, Ar, Kr, Xe)}
hydrazine = molecule(N(H * 2) - N(H * 2))
chloromethane = molecule(C(H * 3) - Cl)
hypochlorous_acid = molecule(H - O - Cl)
nitrogen_trifluoride, nitrogen_trichloride = molecule(N(F * 3)), molecule(N(Cl * 3))
cubane = read_smiles("C12C3C4C1C5C2C3C45")  # eight carbons at the corners of a cube

# Every molecule that `mix` may choose from. Nothing else can come out of a
# mixture.
shelf = [
    *(hydrogen, nitrogen, oxygen, ozone, fluorine, chlorine, helium),
    *(water, hydrogen_peroxide, ammonia, hydrazine, hydrogen_fluoride, hydrogen_chloride),
    *(carbon_monoxide, carbon_dioxide, nitric_oxide, nitrogen_dioxide, nitrous_oxide),
    *(methane, ethane, ethylene, acetylene, benzene, cubane),
    *(methanol, ethanol, formaldehyde, acetone, acetic_acid),
    *(chloromethane, hypochlorous_acid, nitrogen_trifluoride, nitrogen_trichloride),
]


def strength(species):
    """The energy to pull a molecule apart into atoms, in kJ/mol.

    Noble gases are single atoms already. Metals are not, so they are refused: what holds a lump of
    sodium together is not listed.
    """
    # A molecule is as strong as all its bonds together, each at its average
    # energy.
    if species in noble_gases:
        return 0
    parts = bonds.bonds_in(1 * species)
    return sum(n * bonds.bond_energy(a, b, order).to("kJ/mol") for n, a, b, order in parts)


# What an answer may rest on. One answer never mixes the two.
by_bonds = "average bonds, at room temperature"
by_electrons = "electrons, at absolute zero"


def mix(start, electrons=None):
    """The mixture of molecules on the shelf that has the same atoms and the least energy.

    That is the one with the strongest bonds. Or hand it the program `reaction_heats` as
    `electrons`, and it takes the one whose electrons have the least energy, if every molecule that
    could come out is listed there. Trust that only for a heat larger than about 15 kJ/mol, as that
    program says.

    `heat` is negative if it is given off, and `rests_on` says where it comes from. `unknown` lists
    what could not be weighed, and `unlisted` what kept it from using electrons.
    """
    # Bond energies say nothing about ions. The atoms that go in are counted
    # element by element.
    if any(charge(species) for species in start.amounts):
        raise ChemError(f"{start} has ions, and bond energies are for neutral molecules")
    elements = list(start.atoms)

    def atoms(species):
        """How many of each element it has, or None if it has others too."""
        found = (1 * species).atoms
        return tuple(found.get(e, 0) for e in elements) if set(found) <= set(elements) else None

    # How strong the bonds are at the start.
    before = sum(n * strength(species) for species, n in start.amounts.items())

    # Keep each molecule that could be made from the atoms there are, with how
    # strong it is. One whose bonds have no listed energy cannot be weighed, and
    # is named instead.
    choices, unknown, possible = [], [], []
    everything = tuple(start.atoms.values())
    for species in dict.fromkeys([*start.amounts, *shelf]):
        needs = atoms(species)
        if needs is None or any(n > have for n, have in zip(needs, everything, strict=True)):
            continue
        possible.append((species, needs))
        try:
            choices.append((species, needs, strength(species)))
        except ChemError:
            unknown.append(species)

    unlisted = []
    if electrons:
        could_be = mixtures(everything, possible)
        unlisted = [
            s for s, _ in possible if not is_listed(s, electrons) and any(s in m for m in could_be)
        ]
        if not unlisted:
            end, heat = lowest(start, could_be, electrons)
            return answer(start, end, heat, by_electrons)

    @cache
    def strongest(left, i):
        """The best way to use up the atoms that are left with the choices from number i on."""
        if not any(left):
            return 0, ()
        if i == len(choices):
            return None

        # Either skip choice i, or use one of it and look again from i, as it
        # may be used again.
        _, needs, worth = choices[i]
        options = [strongest(left, i + 1)]
        if all(have >= n for have, n in zip(left, needs, strict=True)):
            rest = strongest(tuple(h - n for h, n in zip(left, needs, strict=True)), i)
            options.append(rest and (rest[0] + worth, (i, *rest[1])))
        return max((found for found in options if found), key=lambda x: x[0], default=None)

    # Use up every atom in the strongest way. If that is only as strong as the
    # start, nothing happens.
    after, made = strongest(everything, 0)
    if after == before:
        end = start
    else:
        first, *others = (1 * choices[i][0] for i in made)
        end = sum(others, first)

    # Stronger bonds at the end mean heat given off, which is negative.
    heat = (before - after) * quantity("1 kJ/mol")
    return answer(start, end, heat, by_bonds, unknown, unlisted)


def answer(start, end, heat, rests_on, unknown=(), unlisted=()):
    """What `mix` has to say, with what it rests on."""
    return thing(
        f"{start} -> {end}",
        **{"start": start, "end": end, "heat": heat, "rests_on": rests_on},
        **{"unknown": list(unknown), "unlisted": list(unlisted)},
    )


def mixtures(left, possible):
    """Every way to use up these atoms, each as a count of the molecules in it.

    `possible` lists each molecule with the atoms that it needs.
    """
    if not any(left):
        return [{}]
    if not possible:
        return []
    (species, needs), *others = possible
    found, taken = [], 0
    while all(have >= 0 for have in left):
        some = {species: taken} if taken else {}
        found += [some | rest for rest in mixtures(left, others)]
        left, taken = tuple(h - n for h, n in zip(left, needs, strict=True)), taken + 1
    return found


def is_listed(species, electrons):
    """Whether `reaction_heats` knows the shape of this molecule, and how it swings."""
    try:
        electrons.swinging(species)
    except ChemError:
        return False
    return True


def lowest(start, could_be, electrons):
    """The mixture that gives off the most heat from the start, by its electrons, and that heat."""
    end, least = start, 0 * quantity("1 kJ/mol")
    for amounts in could_be:
        first, *others = (n * species for species, n in amounts.items())
        tried = sum(others, first)
        if tried != start and (heat := electrons.heat(reaction(start >> tried))) < least:
            end, least = tried, heat
    return end, least


# Heats of formation as gases: NIST Chemistry WebBook, https://webbook.nist.gov. `mix` never sees
# them. They are not fully independent of it, as the bond energies were averaged over measured
# molecules too, and simple ones such as water are likely among them.
#
# A stated error is taken as the standard uncertainty. The WebBook states none for
# ozone and hydrazine, so 5 kJ/mol is assumed. That is not from the source.
# For hydrazine it also lists two older values, 50 and 150, which do not fit the reviewed one here.
_kj = quantity("1 kJ/mol")
formation = {
    **dict.fromkeys([hydrogen, nitrogen, oxygen, fluorine, chlorine], 0 * _kj),
    ozone: measured("142.67(500) kJ/mol", "nist-webbook"),  # assumed error
    water: measured("-241.826(40) kJ/mol", "nist-webbook"),
    ammonia: measured("-45.94(35) kJ/mol", "nist-webbook"),
    hydrazine: measured("95.35(500) kJ/mol", "nist-webbook"),  # assumed error
    hydrogen_fluoride: measured("-273.30(70) kJ/mol", "nist-webbook"),
    hydrogen_chloride: measured("-92.31(10) kJ/mol", "nist-webbook"),
    carbon_monoxide: measured("-110.53(17) kJ/mol", "nist-webbook"),
    carbon_dioxide: measured("-393.51(13) kJ/mol", "nist-webbook"),
    chloromethane: measured("-81.9(15) kJ/mol", "nist-webbook"),
    methane: measured("-74.6(3) kJ/mol", "nist-webbook"),
    acetylene: measured("227.4(8) kJ/mol", "nist-webbook"),
    benzene: measured("82.9(9) kJ/mol", "nist-webbook"),
    acetic_acid: measured("-433(3) kJ/mol", "nist-webbook"),
    cubane: measured("597.1(50) kJ/mol", "nist-webbook"),
}


def measured_heat(start, end):
    """The heat of going from one mixture to another, from measured heats of formation."""
    return heats.reaction_enthalpy(reaction(start >> end), formation)


# The mixtures tried below. Hydrazine is a rocket fuel. Ammonia and chlorine are
# in cleaners.
fuel_and_fluorine = hydrazine + 2 * fluorine
fuel_and_ozone = 3 * hydrazine + 2 * ozone
fuel_and_both = hydrazine + ozone + fluorine
cleaners = 8 * ammonia + 3 * chlorine
burning_cube = cubane + 10 * oxygen
two_gases = methane + carbon_dioxide


@theorem
def atoms_are_never_lost():
    """Whatever `mix` predicts has the same atoms as what went in."""
    tried = [fuel_and_fluorine, fuel_and_both, cleaners, burning_cube, two_gases]
    return all(conserved(start, mix(start).end) for start in tried)


@theorem
def strange_mixtures_are_predicted_within_12_percent():
    """The products, and the heat whatever the errors of measurement. At face value it is 5%."""
    # Each mixture, and what it is known to become.
    expected = [
        (fuel_and_fluorine, nitrogen + 4 * hydrogen_fluoride),
        (fuel_and_ozone, 3 * nitrogen + 6 * water),
        (fuel_and_both, nitrogen + oxygen + water + 2 * hydrogen_fluoride),
        (cleaners, nitrogen + 6 * hydrogen_chloride + 6 * ammonia),
        (methane + chlorine, chloromethane + hydrogen_chloride),
    ]
    return all(
        mix(start).end == end
        and abs(mix(start).heat / measured_heat(start, end) - 1) < exact("0.12")
        for start, end in expected
    )


@theorem
def fluorine_burns_water_but_chlorine_does_not():
    """The heats have the measured signs: the first would cost energy, the second gives it."""
    calm, wild = 2 * water + 2 * chlorine, 2 * water + 2 * fluorine
    burnt = oxygen + 4 * hydrogen_fluoride
    return (
        mix(calm).end == calm
        and measured_heat(calm, oxygen + 4 * hydrogen_chloride) > 0 * _kj
        and mix(wild).end == burnt
        and measured_heat(wild, burnt) < 0 * _kj
    )


@theorem
def a_cube_of_carbon_burns_hotter_than_predicted():
    """Its products are right, but a third of the heat is missing.

    Bonds in a cube are bent far from where they want to be, and an average bond is not.
    Carbon dioxide is also bound more tightly than average, as `molecules` says.
    """
    found = mix(burning_cube)
    share = found.heat / measured_heat(burning_cube, found.end)
    return found.end == 8 * carbon_dioxide + 4 * water and exact("0.6") < share < exact("0.7")


@theorem
def wrong_about_the_cube():
    """It says that cubane has nothing better to become. Measured, benzene and acetylene are."""
    better = benzene + acetylene
    return mix(1 * cubane).end == 1 * cubane and measured_heat(1 * cubane, better) < -200 * _kj


@theorem
def wrong_about_vinegar():
    """It says that methane and carbon dioxide make acetic acid. Measured, that costs energy."""
    vinegar = 1 * acetic_acid
    return mix(two_gases).end == vinegar and measured_heat(two_gases, vinegar) > 0 * _kj


@theorem
def it_names_what_it_cannot_weigh():
    """Lightning turns air into nitric oxide, whose bond is not listed, so this is no answer."""
    return nitric_oxide in mix(nitrogen + oxygen).unknown


@theorem
def wrong_about_carbon_monoxide_in_steam():
    """Bonds say that nothing happens. Measured, carbon dioxide and hydrogen are lower.

    `carbon_monoxide_and_steam` hands `mix` the electrons instead, and then it gets this right.
    """
    start, better = carbon_monoxide + water, carbon_dioxide + hydrogen
    found = mix(start)
    return (
        found.end == start and found.rests_on == by_bonds and measured_heat(start, better) < 0 * _kj
    )


@theorem
def a_metal_is_refused():
    """Sodium bursts into flame on water, so "nothing happens" would be a bad guess."""
    try:
        mix(2 * molecule(Na) + 2 * water)
    except ChemError:
        return True
    return False


@theorem
def a_balanced_reaction_need_not_happen():
    """`simulate` takes water apart if told to. Only the bonds say that this goes uphill."""
    apart = balance(water >> hydrogen + oxygen)
    return (
        simulate([apart], 2 * water, steps=1) == apart.products
        and mix(2 * water).end == 2 * water
        and bonds.energy_from_bonds(*bonds.bonds_changed(apart)) > 0 * _kj
    )


def show(start):
    """Print what `mix` predicts from average bonds, and the measured heat if it is known."""
    found = mix(start)
    if found.end == start:
        print(f"{start}: nothing better on the shelf")
    else:
        print(f"{found}\n    heat by bonds: {found.heat.to('kJ/mol')} kJ", end="")

        # The heat can be checked only if every molecule on both sides has a
        # measured heat.
        known = all(s in formation for side in (start, found.end) for s in side.amounts)
        if known:
            seen = measured_heat(start, found.end) / _kj
            error = seen.error
            within = -((-error.numerator) // error.denominator)
            print(f", measured: {round(seen.value)} within {within}")
        else:
            print(", measured: not known here")
    if found.unknown:
        print(f"    could not weigh {', '.join(map(str, found.unknown))}")


# Prints:
#
#     N2H4 + 2 F2 -> N2 + 4 HF
#         heat by bonds: -1182 kJ, measured: -1189 within 24
#     N2H4 + O3 + F2 -> N2 + O2 + H2O + 2 HF
#         heat by bonds: -992 kJ, measured: -1026 within 35
#         could not weigh NO, NO2, N2O
#     8 NH3 + 3 Cl2 -> 6 NH3 + N2 + 6 HCl
#         heat by bonds: -469 kJ, measured: -462 within 17
#     C8H8 + 10 O2 -> 4 H2O + 8 CO2
#         heat by bonds: -3128 kJ, measured: -4712 within 19
#     CH4 + CO2 -> C2H4O2
#         heat by bonds: -3 kJ, measured: 35 within 11
#     C8H8: nothing better on the shelf
#     CO + H2O: nothing better on the shelf
#     2 H2O + 2 Cl2: nothing better on the shelf
#     CH4 + Cl2 -> HCl + CH3Cl
#         heat by bonds: -104 kJ, measured: -100 within 6
#     He + H2O: nothing better on the shelf
#     N2 + O2: nothing better on the shelf
#         could not weigh NO, NO2, N2O
#
@main
def try_strange_mixtures():
    """Show what `mix` predicts for each mixture, the right and the wrong."""
    show(fuel_and_fluorine)
    show(fuel_and_both)
    show(cleaners)
    show(burning_cube)
    show(two_gases)  # wrong: see the theorem above
    show(1 * cubane)  # wrong too
    show(carbon_monoxide + water)  # and wrong again
    show(2 * water + 2 * chlorine)
    show(methane + chlorine)
    show(helium + water)
    show(nitrogen + oxygen)
