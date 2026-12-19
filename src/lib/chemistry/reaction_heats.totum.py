"""The heat of a reaction, worked out from nuclei and electrons.

`molecules` adds up average bond energies, which fails where a bond is not average. Here each
molecule is solved on its own: its electrons dodge each other, as in `coupled_clusters`, around
nuclei that stand still. Then `dodging_pairs` says what many more orbitals add. What a reaction
gives off is what its products have less. No energy of any molecule goes in. Two other measured
things do: where the nuclei are, and how fast they swing, as even the coldest molecule swings a
little.

Heats are at absolute zero, for gases. At room temperature they differ by a few kJ/mol.

Approximate. Five reactions among the molecules listed here were compared with measured heats, in
kJ/mol. With `wide=False`, electrons have fewer orbitals to choose from (Pople's 6-31G** instead of
6-31+G(2df,p)), and that was most of the error:

                                  few orbitals   many
    CO + H2O -> CO2 + H2                    15      4
    2 CO + 2 H2 -> CH4 + CO2                22      6
    CO + 3 H2 -> CH4 + H2O                  36     10
    N2 + 3 H2 -> 2 NH3                      50      7
    CO2 + 4 H2 -> CH4 + 2 H2O               51     14

All directions are right, but trust that only of a heat that is larger than about 15. The three with
methane used to be compared less surely: CCCBDB states no error for its heat, and the 5 assumed
then gave these differences a bound of 16 to 17. The Active Thermochemical Tables state one (0.04
kJ/mol), so those bounds are now 1.3 to 2.2, and `off_by` gives each difference with its bound.

The first five reactions helped pick this orbital set from 13 candidates. Five further reactions
had no say in that choice. Here are their measured heats and the signed differences from them
(Totum minus measured, in kJ/mol). `hydrogen_cyanide` is also available as `read_smiles("C#N")`.

                                         measured       few      many     bound on difference
    C2H2 + H2 -> C2H4                     -166.970   -12.341    -4.584            5.8
    C2H4 + 2 H2 -> 2 CH4                  -194.052    -4.562    -0.033            3.9
    CO + H2 -> CH2O                          8.951     7.885    -0.596            2.2
    CH2O + 2 H2 -> CH4 + H2O              -200.573    28.326    10.452            2.3
    HCN + 3 H2 -> CH4 + NH3               -237.857    28.135     6.161           13.9

The bounds in the last column are rounded up. They include the formation heats, whose stated
uncertainty for HCN alone is 4 kJ/mol. The earlier PySCF calculation by the same electronic method
found absolute differences of 5, 0, 1, 10, and 6 with many orbitals, and up to 28 with few.

A bound printed after a calculated heat, as in -71.3 ± 0.5, covers rounding and the measured
swings only. The energies of the electrons are estimates without a bound on model error.

Some theorems below say how far off a heat is. Their limits were set after the results were seen. So
they keep the results from changing unnoticed, and do not predict anything.
"""

from functools import cache as _cache

use("sources")

# Other programs of the library: electrons that dodge each other with care
# (coupled clusters), constants, molecules, orbitals of molecules, and what many
# orbitals add (dodging pairs).
_clusters = use("coupled_clusters")
_constants = use("constants")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_pairs = use("dodging_pairs")

# Energies of electrons come in hartrees for one molecule; this turns one into
# energy per mole.
_PER_MOLE = _orbitals.hartree * _constants.avogadro


def _along(*places):
    """Nuclei on a line, as pairs of an atom and how many angstroms along it."""
    return [(atom, (0, 0, _steps(exact(z)))) for atom, z in places]


def _in_plane(*places):
    """Nuclei in the yz plane, as an atom and its y and z in angstroms."""
    return [(atom, (0, _steps(exact(y)), _steps(exact(z)))) for atom, y, z in places]


def _steps(angstroms):
    """A length in angstroms, in the Bohr radii that place nuclei."""
    return _orbitals.steps(angstroms * _orbitals.angstrom)


def _bent(length, degrees):
    """Water: two hydrogens at an angle."""
    # Each hydrogen is half the angle off the axis, one on either side.
    half = exact(degrees) * pi / 360
    side, up = (_steps(exact(length) * f(half)) for f in (sin, cos))
    return [(O, (0, 0, 0)), (H, (side, 0, up)), (H, (-side, 0, up))]


def _pyramid(length, degrees):
    """Ammonia: three hydrogens, with the same angle between any two of them."""
    # Two hydrogens are 2 L sin(angle / 2) apart. Three on a circle 120 degrees
    # apart are root 3 times its radius apart, so that is how far out from the
    # axis each one is.
    out = exact(length) * 2 * sin(exact(degrees) * pi / 360) / sqrt(3)

    # Each sits high enough above the nitrogen for its bond to be L long.
    up = _steps(sqrt(exact(length) ** 2 - out**2))
    far, near, side = _steps(out), _steps(out / 2), _steps(out * sqrt(3) / 2)
    hydrogens = [(far, 0, up), (-near, side, up), (-near, -side, up)]
    return [(N, (0, 0, 0)), *((H, place) for place in hydrogens)]


def _tetrahedron(length):
    """Methane: four hydrogens at every other corner of a cube."""
    # A corner (1, 1, 1) is root 3 from the centre, so a cube of half-side L /
    # root 3 puts each at L.
    side = _steps(exact(length) / sqrt(3))
    corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    return [(C, (0, 0, 0)), *((H, tuple(side * x for x in corner)) for corner in corners)]


hydrogen_cyanide = read_smiles("C#N")

# Measured shapes, in angstroms and degrees: NIST CCCBDB, release 22, https://cccbdb.nist.gov.
# The Cartesian coordinates and 0 K formation heats for the four additional gases are here:
# https://cccbdb.nist.gov/exp2x.asp?casno=74862 (acetylene)
# https://cccbdb.nist.gov/exp2x.asp?casno=74851 (ethylene)
# https://cccbdb.nist.gov/exp2x.asp?casno=50000 (formaldehyde)
# https://cccbdb.nist.gov/exp2x.asp?casno=74908 (hydrogen cyanide)
_SHAPES = {
    hydrogen: _along((H, "0"), (H, "0.741")),
    nitrogen: _along((N, "0"), (N, "1.098")),
    carbon_monoxide: _along((C, "0"), (O, "1.128")),
    carbon_dioxide: _along((O, "-1.162"), (C, "0"), (O, "1.162")),
    water: _bent("0.958", "104.4776"),
    ammonia: _pyramid("1.012", "106.67"),
    methane: _tetrahedron("1.087"),
    acetylene: _along((C, "0.6013"), (C, "-0.6013"), (H, "1.6644"), (H, "-1.6644")),
    ethylene: _in_plane(
        (C, "0", "0.6695"),
        (C, "0", "-0.6695"),
        (H, "0.9289", "1.2321"),
        (H, "-0.9289", "1.2321"),
        (H, "0.9289", "-1.2321"),
        (H, "-0.9289", "-1.2321"),
    ),
    formaldehyde: _in_plane(
        (O, "0", "1.2050"),
        (C, "0", "0"),
        (H, "0.9429", "-0.5876"),
        (H, "-0.9429", "-0.5876"),
    ),
    hydrogen_cyanide: _along((C, "0"), (H, "1.0640"), (N, "-1.1560")),
}

# How molecules swing, in waves per centimetre: NIST Chemistry WebBook, https://webbook.nist.gov.
# For two atoms, the speed of a small swing and how much wide ones lag (Huber and Herzberg, 1979).
# No error is stated for these, so 1 is assumed for the first.
_TWO_ATOMS = {
    hydrogen: ("4401.213(1000)", "121.336"),
    nitrogen: ("2358.57(100)", "14.324"),
    carbon_monoxide: ("2169.81358(100000)", "13.28831"),
}
# For more atoms, each way to swing with how many there are of it (Shimanouchi, 1972). His ratings
# A through E stand for uncertainties of up to 1, 3, 6, 15, and 30 per centimetre.
# For the four gases linked above, use the selected frequencies in the WebBook's
# vibrational tables (Mask=800), with the same CAS numbers.
#
# For carbon dioxide, 1333 is not a line that anyone saw. That swing is about as fast as two bends
# at once, so the two mix (Fermi resonance) and show up at 1285 and 1388. This is a value between.
_MORE_ATOMS = {
    water: [("3657(1)", 1), ("1595(1)", 1), ("3756(1)", 1)],
    carbon_dioxide: [("1333(6)", 1), ("667(1)", 2), ("2349(1)", 1)],
    ammonia: [("3337(1)", 1), ("950(6)", 1), ("3444(1)", 2), ("1627(1)", 2)],
    methane: [("2917(1)", 1), ("1534(1)", 2), ("3019(1)", 3), ("1306(6)", 3)],
    # Use the selected CH stretch at 3289 once, between its two Fermi resonance lines.
    acetylene: [("3374(6)", 1), ("1974(6)", 1), ("3289(3)", 1), ("612(6)", 2), ("730(1)", 2)],
    # The selected twist at 1023 comes from an overtone or combination band.
    ethylene: [
        ("3026(3)", 1),
        ("1623(15)", 1),
        ("1342(3)", 1),
        ("1023(30)", 1),
        ("3103(3)", 1),
        ("1236(6)", 1),
        ("949(1)", 1),
        ("943(6)", 1),
        ("3106(3)", 1),
        ("826(1)", 1),
        ("2989(1)", 1),
        ("1444(3)", 1),
    ],
    formaldehyde: [
        ("2783(1)", 1),
        ("1746(1)", 1),
        ("1500(1)", 1),
        ("2843(1)", 1),
        ("1249(1)", 1),
        ("1167(1)", 1),
    ],
    hydrogen_cyanide: [("3311(1)", 1), ("712(1)", 2), ("2097(1)", 1)],
}

# The source that each speed of swinging above is marked with.

# Heats of formation at absolute zero, from CCCBDB too. Nothing above uses them. CCCBDB states no
# error for methane, so that one is from the Active Thermochemical Tables of Argonne (version 1.228,
# species Methane, -66.531 +- 0.042 kJ/mol at 0 K). Its limits hold for 95% of cases, so as in
# `benzene`, half of that is the standard uncertainty.
_FORMATION = {
    hydrogen: quantity("0 kJ/mol"),
    nitrogen: quantity("0 kJ/mol"),
    carbon_monoxide: measured("-113.811(170) kJ/mol", "nist-cccbdb-22"),
    carbon_dioxide: measured("-393.145(130) kJ/mol", "nist-cccbdb-22"),
    water: measured("-238.902(29) kJ/mol", "nist-cccbdb-22"),
    ammonia: measured("-38.946(350) kJ/mol", "nist-cccbdb-22"),
    methane: measured("-66.531(21) kJ/mol", "atct-1-228"),
    acetylene: measured("227.96(80) kJ/mol", "nist-cccbdb-22"),
    ethylene: measured("60.99(50) kJ/mol", "nist-cccbdb-22"),
    formaldehyde: measured("-104.86(50) kJ/mol", "nist-cccbdb-22"),
    hydrogen_cyanide: measured("132.38(400) kJ/mol", "nist-cccbdb-22"),
}


def _known(species):
    """The same species, if its shape is listed. This comes before any work on electrons."""
    if species not in _SHAPES:
        known = ", ".join(map(str, _SHAPES))
        raise ChemError(f"the shape of {species} is not listed here, only those of {known}")
    return species


@_cache
def _solved(species, wide, /):
    """A molecule of a listed species, its electrons solved on average, in many
    orbitals or few."""
    shape = _SHAPES[_known(species)]

    # Many orbitals are 6-31+G(2df,p); few are the rich set with p functions on
    # hydrogen, 6-31G**.
    if wide:
        return _orbitals.Molecule(shape, wide=True)
    return _orbitals.Molecule(shape, rich=True, leaning=True)


def still(species, dodging=True, wide=True):
    """The energy of a molecule whose nuclei stand still, in hartrees.

    Without `dodging`, electrons feel each other only on average. Without `wide`, they have few
    orbitals. With both, how they dodge is worked out with care in the few orbitals, and what the
    many add to that for one pair of electrons at a time.
    """
    return _still(species, dodging, wide)


@_cache
def _still(species, dodging, wide, /):
    """The energy that `still` gives, in hartrees, worked out once for each case
    and kept."""
    # Electrons that feel each other only on average.
    if not dodging:
        return _solved(species, wide).energy

    # Electrons that dodge, solved with care in few orbitals, to 1e-4 hartree.
    few = _solved(species, False)
    careful = _clusters.Clusters(few, close=exact("1e-4"))
    if not wide:
        return _clusters.estimate(careful)

    # Then what the many orbitals add to that.
    return _pairs.with_more_orbitals(careful, few, _solved(species, True))


def swinging(species):
    """What the swings of the coldest molecule add, per mole: half a quantum for each.

    For more than two atoms the measured speeds are of whole jumps, which are a little slower. For
    H2 that would leave out 4%. If it were as much for the others, ammonia would lack 3 to 4 kJ/mol,
    and the heat of making two of it 7. The bound does not include this.
    """
    # Two atoms: half the speed of a small swing, less a quarter of how much
    # wide ones lag.
    if _known(species) in _TWO_ATOMS:
        small, lag = _TWO_ATOMS[species]
        waves = measured(small, "nist-webbook") / 2 - exact(lag) / 4

    # More atoms: half of each way to swing, times how many there are of it.
    else:
        waves = sum(n * measured(speed, "nist-webbook") for speed, n in _MORE_ATOMS[species]) / 2

    # One wave per centimetre as an energy: Planck's constant times the speed of
    # light, per cm.
    quantum = _constants.planck * _constants.speed_of_light * quantity("100 m^-1")
    return waves * quantum * _constants.avogadro


def _change(r, worth):
    """The worth of all products less that of all reactants."""
    sides = reaction(r)

    # Refuse any species whose shape is not listed, before any work is done on
    # electrons.
    for species in [*sides.reactants.amounts, *sides.products.amounts]:
        _known(species)

    # Each species counted as many times as the balanced reaction has it.
    return sum(n * worth(s) for s, n in sides.products.amounts.items()) - sum(
        n * worth(s) for s, n in sides.reactants.amounts.items()
    )


def heat_for_still_nuclei(r, dodging=True, wide=True):
    """The heat of a reaction if nuclei did not swing: electrons alone, with no measured energy.

    Its bound covers rounding only. Use `heat` to include the swings of the coldest molecule.
    """
    return _change(r, lambda species: still(species, dodging, wide)) * _PER_MOLE


def heat(r, dodging=True, wide=True):
    """The heat of a reaction between gases at absolute zero. It is negative if given off.

    Every species must be one of the eleven listed gases. The bound covers rounding and measured
    swings only. The central values in the ten comparisons differed by up to about 14 kJ/mol.

    A first calculation can take minutes. For example, acetylene to ethylene took about three
    minutes with many orbitals after the calculation with few, which took about one minute.
    """
    return heat_for_still_nuclei(r, dodging, wide) + _change(r, swinging)


def measured_heat(r):
    """The same from measured heats of formation, to compare with."""
    return _change(r, lambda species: _FORMATION[_known(species)])


def off_by(r, dodging=True, wide=True):
    """How far the heat from electrons is above the measured one, with a bound.

    The bound covers the stated errors of the measured heats and swings, and not the error of the
    method, which is what this number is for. It takes as long as `heat` does.
    """
    return heat(r, dodging, wide) - measured_heat(r)


# Making ammonia from nitrogen and hydrogen: the reaction that the theorems
# below look at.
_make_ammonia = nitrogen + 3 * hydrogen >> 2 * ammonia


@theorem
def few_orbitals_miss_most_of_the_heat_of_ammonia():
    """Measured, it is 78 kJ/mol. With few orbitals, between 45 and 55 of them are missing.

    Ammonia has a lone pair that reaches far out, where those orbitals do not. Electrons that do not
    even dodge come closer there. They leave out more physics, so that is luck.
    """
    seen = measured_heat(_make_ammonia)

    # How far each model is from what was measured: few orbitals, then electrons
    # that do not dodge.
    missing = heat(_make_ammonia, wide=False) - seen
    rough = heat(_make_ammonia, dodging=False, wide=False) - seen
    return quantity("45 kJ/mol") < missing < quantity("55 kJ/mol") and abs(rough) < missing / 2


@theorem
def many_orbitals_find_it():
    """Then 6.8 kJ/mol are missing, with a bound of 2.6, so it is less than 10.

    The bound is three times the stated errors of the measured heat and swings. The limit of 10 was
    set after this was seen.
    """
    missing = heat(_make_ammonia) - measured_heat(_make_ammonia)
    return abs(missing) < quantity("10 kJ/mol")


@theorem
def swings_hold_ammonia_back():
    """Ammonia has more bonds that swing. That takes back 81 of the 152 kJ/mol that the
    electrons give, and 71 are left. The swings may be up to about 7 too low (see `swinging`).
    """
    # The heat with the swings, less the heat with nuclei that stand still.
    lost = heat(_make_ammonia) - heat_for_still_nuclei(_make_ammonia)
    return quantity("79 kJ/mol") < lost < quantity("82 kJ/mol")


@theorem
def hydrogen_must_lean():
    """Without p functions on hydrogen, H2 is 35 kJ/mol higher, and reactions with it are off."""
    # H2 in the rich orbitals, but without the p functions that let hydrogen's
    # cloud lean.
    plain = _orbitals.Molecule(_SHAPES[hydrogen], rich=True)

    # Its careful energy, less that with the p functions, per mole.
    raised = (_clusters.Clusters(plain, inner=0).energy - still(hydrogen, wide=False)) * _PER_MOLE
    return abs(raised - quantity("35 kJ/mol")) < quantity("1 kJ/mol")


@theorem
def only_balanced_reactions_of_known_shapes():
    """Benzene is not listed, and hydrogen alone does not make ammonia."""
    # Each must be refused; one that gives a heat makes the theorem false.
    for wrong in (3 * acetylene >> 1 * benzene, nitrogen + hydrogen >> 1 * ammonia):
        try:
            heat(wrong)
        except ChemError:
            continue
        return False
    return True


def _off_between(r, low, high, widest):
    """Whether `off_by` is surely between `low` and `high` kJ/mol, with a bound under `widest`."""
    missing = off_by(r)
    kj = quantity("1 kJ/mol")
    return low * kj < missing < high * kj and missing.error < widest * kj.value


@theorem
def methane_with_a_sourced_error_tests_the_electrons():
    """Two reactions of methane are 9.9 and 14.2 kJ/mol off, each with a bound under 2.

    With the 5 kJ/mol that was assumed for the heat of methane, the bounds were 16, and the same
    heats would have agreed with anything from 0 to 26. Now the Active Thermochemical Tables give
    the heat of methane an error of 0.04, so the bound is that of the swings. The limits were set
    after the results were seen.
    """
    carbon_monoxide_to_methane = carbon_monoxide + 3 * hydrogen >> methane + water
    carbon_dioxide_to_methane = carbon_dioxide + 4 * hydrogen >> methane + 2 * water
    return _off_between(carbon_monoxide_to_methane, 8, 12, 2) and _off_between(
        carbon_dioxide_to_methane, 12, 16, 2
    )
