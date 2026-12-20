"""A metal ion with ligands around it: why its d orbitals split, and what that does to it.

In crystal field theory the ligands are point charges, and the five d orbitals of the metal feel
them. In an octahedron the orbitals that point at the ligands (e_g) rise and the others (t_2g)
fall; in a tetrahedron it is the other way round and the gap is smaller. The gap sets the colour,
the spin (high or low), the magnetism, and part of the energy of hydration. Ligands such as
carbon monoxide fill the metal up to 18 electrons.

Approximate: ligands are not point charges, so sizes of gaps are taken from measurements here
and not from the model. The model gets the pattern right: how the orbitals split, which filling
wins, and which moments follow. It does not say which ligands split the orbitals most.
"""

use("sources")

_constants = use("constants")
_counting = use("counting")
_isotopes = use("isotopes")
_magnetic = use("magnetic_moments")
_shells = use("shells")

# Raw physics. A charge at distance a pushes an electron at r < a with energy
# k q e / a * sum over l of (r / a)^l P_l(cos g), with P_l a Legendre polynomial. For d orbitals
# only l = 0, 2, 4 survive. The angle parts are means over a sphere of polynomials in x, y, z.
_ORBITALS = {  # real d orbitals as {(a, b, c): factor of x^a y^b z^c}
    "xy": {(1, 1, 0): 1},
    "yz": {(0, 1, 1): 1},
    "zx": {(1, 0, 1): 1},
    "x2-y2": {(2, 0, 0): 1, (0, 2, 0): -1},
    "z2": {(0, 0, 2): 2, (2, 0, 0): -1, (0, 2, 0): -1},
}  # fmt: skip
_NAMES = list(_ORBITALS)

# An octahedron has a ligand at each end of the three axes; a tetrahedron at
# four corners of a cube.
_DIRECTIONS = {  # where the ligands are; the vectors need not have length one
    "octahedral": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
    "tetrahedral": [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)],
}


def _above_zero(**values):
    """Refuse a distance, a radius, or an energy that is zero or less, and say which."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _check_shape(ligand_charge, r2, r4):
    """Refuse a ligand charge that is not above zero, and a mean r^2 whose square is above <r^4>.

    The mean of r^2 squared cannot pass the mean of r^4 (Cauchy-Schwarz), so such numbers are no
    electron.
    """
    if isinstance(ligand_charge, Quantity) or not ligand_charge > 0:
        raise ChemError(
            f"the ligand charge must be above zero, in units of e: it is {ligand_charge}"
        )
    if r2**2 > r4:
        raise ChemError(f"mean r^2 squared cannot be above mean r^4: it is {r2**2} against {r4}")


def _not_below_zero(**values):
    """Refuse a mean radius power that is less than none."""
    for name, value in values.items():
        if value < 0 * value:
            raise ChemError(f"the {name} cannot be below zero: it is {value}")


def _skip(n):
    """The double factorial n!! = n (n - 2) (n - 4) ..., and 1 for n <= 1."""
    return 1 if n <= 1 else n * _skip(n - 2)


def _mean(poly):
    """The mean over a sphere: x^a y^b z^c gives (a-1)!! (b-1)!! (c-1)!! / (a+b+c+1)!!."""
    # A term with an odd power is as often negative as positive on the sphere,
    # so its mean is 0.
    return sum(
        (
            exact(_skip(a - 1) * _skip(b - 1) * _skip(c - 1)) / _skip(a + b + c + 1) * f
            for (a, b, c), f in poly.items()
            if a % 2 == b % 2 == c % 2 == 0
        ),
        exact(0),
    )


def _times(p, q):
    """The product of two polynomials in x, y, and z, each {powers: factor}."""
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            # Multiplying two terms adds their powers of x, y, and z.
            e = tuple(x + y for x, y in zip(e1, e2, strict=True))
            out[e] = out.get(e, 0) + c1 * c2
    return out


def _legendre(order, direction):
    """P_2 or P_4 of the cosine between a point of the sphere and a direction, as a polynomial."""
    # On a sphere of radius one, the cosine to the direction is the dot product
    # over its length.
    line = dict(zip(((1, 0, 0), (0, 1, 0), (0, 0, 1)), direction, strict=True))
    cos2 = {e: c / sum(x * x for x in direction) for e, c in _times(line, line).items()}

    # P_2 is (3 cos^2 - 1) / 2.
    if order == 2:
        return {e: c * exact("3/2") for e, c in cos2.items()} | {(0, 0, 0): exact("-1/2")}

    # P_4 is (35 cos^4 - 30 cos^2 + 3) / 8.
    out = {e: c * exact("35/8") for e, c in _times(cos2, cos2).items()}
    for e, c in cos2.items():
        out[e] = out.get(e, 0) - c * exact("15/4")
    return out | {(0, 0, 0): out.get((0, 0, 0), 0) + exact("3/8")}


# Pushes already worked out, so that each is added up only once.
_pushes = {}


def _push(geometry, order, a, b):
    """The l-th push of all ligands between orbitals a and b, per unit of the size of a."""
    if (geometry, order, a, b) not in _pushes:
        # Average orbital a times orbital b times the Legendre term of each
        # ligand, over the sphere, and divide by the average of a squared, the
        # size of the orbital.
        both = _times(_ORBITALS[a], _ORBITALS[b])
        total = sum(
            (_mean(_times(both, _legendre(order, d))) for d in _DIRECTIONS[geometry]), exact(0)
        )
        _pushes[geometry, order, a, b] = total / _mean(_times(_ORBITALS[a], _ORBITALS[a]))
    return _pushes[geometry, order, a, b]


def _k():
    """Coulomb's constant times the electron's charge squared: k e^2."""
    return _constants.coulomb * _constants.elementary_charge**2


def _add_up_the_charges(geometry, ligand_charge, distance, r2, r4):
    """The gap between the e-type and t-type d orbitals, by adding up the push of each point charge.

    Each ligand carries -ligand_charge elementary charges. `r2` and `r4` are the mean r^2 and r^4
    of the d electron. The l = 0, 2, 4 terms of every ligand go to every orbital. An error is
    raised unless the orbitals do not mix and fall into a set of three and a set of two.
    """
    if geometry not in _DIRECTIONS:
        raise ChemError(f"unknown arrangement {geometry!r}: use 'octahedral' or 'tetrahedral'")
    _above_zero(distance=distance)
    _not_below_zero(mean_r2=r2, mean_r4=r4)
    _check_shape(ligand_charge, r2, r4)
    scale = _k() * ligand_charge / distance
    radial = {2: r2 / distance**2, 4: r4 / distance**4}

    # The l = 0 term lifts every orbital alike, by one bare push per ligand.
    energy = {n: scale * len(_DIRECTIONS[geometry]) for n in _NAMES}
    for n in _NAMES:
        for order, share in radial.items():
            energy[n] += scale * share * _push(geometry, order, n, n)

    # A push between two different orbitals would mix them, and then they are
    # not levels.
    for i, a in enumerate(_NAMES):
        for b in _NAMES[i + 1 :]:
            if any(_push(geometry, order, a, b) != 0 for order in radial):
                raise ChemError(f"{a} and {b} mix in this arrangement")

    # Equal orbitals differ only by the rounding of the bounds, which reaches 1e-9 of the sum when
    # the terms are large (r4 near distance^4). So the sizes are compared with a millionth of the
    # push of the bare charges, which the other terms cannot cancel, and not of t or e.
    tiny, whole = exact("1e-6"), abs(scale) * len(_DIRECTIONS[geometry])

    # xy stands for the t-type set (xy, yz, zx), and z2 for the e-type set
    # (x2-y2, z2).
    t, e = energy["xy"], energy["z2"]
    if (
        any(abs(energy[n] - t) > whole * tiny for n in ("yz", "zx"))
        or abs(energy["x2-y2"] - e) > whole * tiny
    ):
        raise ChemError("the five orbitals do not split into a set of three and a set of two")
    return e - t


def _inside(geometry, ligand_charge, distance, r2, r4):
    """The d electron stays inside the ligands: its mean r^4 is below distance^4, and the numbers
    are those of an electron, with a ligand charge above zero and mean r^2 squared under mean r^4.

    A rough test. The series in r / a holds only for r < a, and a d orbital has a tail beyond it.
    """
    if isinstance(ligand_charge, Quantity) or not ligand_charge > 0:
        return False

    # Cauchy-Schwarz on the left; the series in r / a on the right.
    return r2**2 <= r4 < distance**4


# Each case is a shape, a ligand charge, a distance, <r^2>, and <r^4>. They are
# sizes on the scale of a complex chosen to try the algebra, not measurements;
# the last two put <r^4> just under a^4, where the terms are largest.
@reduction(
    of=_add_up_the_charges,
    when=_inside,
    tried=[
        ("octahedral", 1, quantity("0.2 nm"), quantity("5e-21 m^2"), quantity("4e-41 m^4")),
        ("octahedral", 2, quantity("0.25 nm"), quantity("8e-21 m^2"), quantity("1e-40 m^4")),
        ("tetrahedral", 1, quantity("0.23 nm"), quantity("5e-21 m^2"), quantity("4e-41 m^4")),
        ("tetrahedral", 3, quantity("0.2 nm"), quantity("2e-21 m^2"), quantity("2e-41 m^4")),
        ("octahedral", 1, quantity("0.2 nm"), quantity("2e-20 m^2"), quantity("1.59e-39 m^4")),
        ("tetrahedral", 2, quantity("0.2 nm"), quantity("2e-20 m^2"), quantity("1.59e-39 m^4")),
    ],
    within=exact("1e-6"),  # both sides use the permittivity, good to 1.5e-7
)
def field_splitting(geometry, ligand_charge, distance, r2, r4):
    """The e-type orbitals lie 10 Dq above the t-type: (5/3) z k e^2 <r^4> / a^5 for an octahedron.

    A tetrahedron with the same ligands at the same distance gives -4/9 of that, with the e
    orbitals below. <r^2> drops out in both. A ligand has charge -z e at distance a.

    Both sides expand the same potential of point charges in powers of r / a, so their agreement
    checks the algebra and not the range: it does not show that the series holds for a real d
    orbital, and nothing here compares it with a measured gap. The charge must be above zero, and
    <r^2> squared cannot be above <r^4>.
    """
    _counting.no_truth_values(ligand_charge=ligand_charge)
    if geometry not in _DIRECTIONS:
        raise ChemError(f"unknown arrangement {geometry!r}: use 'octahedral' or 'tetrahedral'")
    _above_zero(distance=distance)
    _not_below_zero(mean_r2=r2, mean_r4=r4)
    _check_shape(ligand_charge, r2, r4)

    # -20/27 is -4/9 of 5/3.
    factor = exact("5/3") if geometry == "octahedral" else exact("-20/27")
    return factor * _k() * ligand_charge * r4 / distance**5


@law(
    always=(
        "The two gaps are two expansions of the same potential in powers of r / a, and the charge, "
        "the distance, and the size of the orbital cancel from their ratio of -4/9."
    ),
    source=(
        "Wikipedia, Crystal field theory, "
        "https://en.wikipedia.org/wiki/Crystal_field_theory, read on 2026-12-20"
    ),
    source=(
        "Wikipedia, Crystal field theory, "
        "https://en.wikipedia.org/wiki/Crystal_field_theory, read on 2026-12-20"
    ),
)
def tetrahedral_is_four_ninths(octahedral_gap, tetrahedral_gap):
    """For the same metal, ligands and distance, the tetrahedral gap is -4/9 of the octahedral."""
    return agrees(tetrahedral_gap, -exact("4/9") * octahedral_gap)


# Filling the orbitals: high and low spin.
_LEVELS = {  # (orbitals below, their energy / gap, orbitals above, their energy / gap)
    "octahedral": (3, exact("-2/5"), 2, exact("3/5")),
    "tetrahedral": (2, exact("-3/5"), 3, exact("2/5")),
}


# The rows that are covered: the d shell is (n - 1, 2) and the s shell (n, 0), by atomic number.
# Calcium and strontium are in, with no d electrons, for the d0 ions next to the d block.
_ROWS = ((20, 30, 4), (38, 48, 5), (72, 80, 6))


def _outer(atom):
    """The s and d electrons of a d-block atom, from its own shells: 3d and 4s, 4d and 5s, or
    5d and 6s. Anything else is refused."""
    number = _isotopes.atomic_number(atom)

    # Find the row of the atom, and count its electrons in the d shell below and
    # the s shell.
    for first, last, n in _ROWS:
        if first <= number <= last:
            filled = _shells.configuration(atom)
            return filled.get((n - 1, 2), 0) + filled.get((n, 0), 0)
    raise ChemError(
        f"{atom} is not in the d block that is covered (Ca to Zn, Sr to Cd, Hf to Hg): "
        "no d electrons are counted for it"
    )


def d_count(atom, charge):
    """The d electrons of an ion of a d-block metal, by its own shells: the s electrons leave first.

    Covered: Ca to Zn, Sr to Cd, and Hf to Hg. The charge is from 0 up and leaves 0 to 10 electrons,
    and a metal of group 12 keeps its full d shell, so its charge is at most 2.
    """
    # An ion loses its s electrons first, so all the electrons it keeps count as
    # d.
    count = _outer(atom) - charge
    if (
        not isinstance(charge, int)
        or isinstance(charge, bool)
        or charge < 0
        or not 0 <= count <= 10
    ):
        raise ChemError(f"{atom} with charge {charge} leaves {count} d electrons: use 0 to 10")

    # Zinc, cadmium, and mercury: group 12.
    if _isotopes.atomic_number(atom) in (30, 48, 80) and charge > 2:
        raise ChemError(f"the charge of {atom} is at most 2, for it keeps a full d shell: {charge}")
    return count


def _unpaired(orbitals, electrons):
    """How many electrons stay unpaired in a set of equal orbitals.

    Each orbital takes one electron before any takes two (Hund's rule). Up to
    one per orbital all are unpaired; past that each new one pairs.
    """
    if (
        not isinstance(electrons, int)
        or isinstance(electrons, bool)
        or not 0 <= electrons <= 2 * orbitals
    ):
        raise ChemError(f"{orbitals} orbitals hold 0 to {2 * orbitals} electrons: not {electrons}")
    return electrons if electrons <= orbitals else 2 * orbitals - electrons


def ground_filling(geometry, d, gap, pairing):
    """The electrons in the lower and upper set at lowest energy.

    An electron costs its level, a share of the gap, and each pair in one orbital costs `pairing`.
    Fillings that the bounds of `gap` and `pairing` cannot tell apart are an error: nothing says
    which is real.
    """
    if geometry not in _LEVELS:
        raise ChemError(f"unknown arrangement {geometry!r}: use 'octahedral' or 'tetrahedral'")
    if not isinstance(d, int) or isinstance(d, bool) or not 0 <= d <= 10:
        raise ChemError(f"d electrons are 0 to 10 in number: not {d}")
    _above_zero(gap=gap)
    _not_below_zero(pairing=pairing)
    few, down, many, up = _LEVELS[geometry]

    # Try every way of sharing the d electrons between the two sets that fits in
    # them. In each set, electrons beyond one per orbital must pair up.
    found = []
    for lower in range(max(0, d - 2 * many), min(d, 2 * few) + 1):
        upper = d - lower
        pairs = max(0, lower - few) + max(0, upper - many)
        found.append((gap * (lower * down + upper * up) + pairing * pairs, lower, upper))

    # Keep the cheapest, and refuse if any other could cost as little.
    best = found[0]
    for item in found[1:]:
        if item[0] < best[0]:
            best = item
    for item in found:
        if item is not best and not item[0] > best[0]:
            raise ChemError("two fillings have the same energy, so the spin is not decided")
    return best[1:]


def unpaired_electrons(geometry, d, gap, pairing):
    """How many electrons are unpaired in the lowest filling."""
    lower, upper = ground_filling(geometry, d, gap, pairing)

    # Count each set by itself: index 0 of a level is how many orbitals are
    # below, 2 above.
    return _unpaired(_LEVELS[geometry][0], lower) + _unpaired(_LEVELS[geometry][2], upper)


def filling_energy(geometry, lower, upper, gap):
    """The energy of `lower` electrons in the lower set and `upper` in the upper, from the field."""
    _counting.no_truth_values(lower=lower, upper=upper)
    _, down, _, up = _LEVELS[geometry]
    return gap * (lower * down + upper * up)


def field_energy(geometry, d, gap, pairing):
    """The energy of the electrons from the field alone, without pairs (the 'stabilisation')."""
    return filling_energy(geometry, *ground_filling(geometry, d, gap, pairing), gap)


def _there_is_a_choice(geometry, d, gap, pairing, seen):
    """The ion is octahedral with 4 to 7 d electrons, the only counts that can fill either way,
    and its gap is not within 10% of the pairing energy, which is no test."""
    if geometry != "octahedral" or not 4 <= d <= 7:
        return False

    # The pairing energies are of free ions, so a gap this near to one cannot
    # decide the spin.
    return abs(gap - pairing) > pairing / 10


@law(
    when=_there_is_a_choice,
    source=(
        "OpenStax Chemistry 2e, §19.3, Spectroscopic and Magnetic Properties of "
        "Coordination Compounds"
    ),
    source=(
        "OpenStax Chemistry 2e, §19.3, Spectroscopic and Magnetic Properties of "
        "Coordination Compounds"
    ),
)
def spin_follows_the_gap(geometry, d, gap, pairing, seen):
    """The unpaired electrons seen are those of the filling with less energy.

    Low spin wins when the gap exceeds the pairing energy. Approximate: it uses the pairing energy
    of the free ion, which is a little high in a complex, so a gap within 10% of it is no test.
    """
    _counting.no_truth_values(seen=seen)
    return unpaired_electrons(geometry, d, gap, pairing) == seen


def spin_only_moment(unpaired):
    """The moment of spins alone, in Bohr magnetons: sqrt(n (n + 2)) = 2 sqrt(S (S + 1))."""
    _counting.no_truth_values(unpaired=unpaired)
    return sqrt(unpaired * (unpaired + 2))


def _orbit_is_quenched(low, high, seen):
    """The ion is octahedral and its t_2g set is empty, half full, or full.

    Then the electrons cannot circle the metal and no orbital moment is left; in e_g they cannot
    anyway. With 1, 2, 4, or 5 electrons in t_2g, an orbital moment may add to the spin.
    """
    return low in (0, 3, 6)


# Neighbouring spin-only moments are at least 1.02 apart up to 5 unpaired electrons (sqrt(35) -
# sqrt(24)). Half of that is the most that the two errors together may add up to, so a wrong count
# of unpaired electrons cannot pass.
_NEIGHBOURS = exact("1/2")


@law(
    when=_orbit_is_quenched,
    source=(
        "Wikipedia, Magnetochemistry (spin-only formula), "
        "https://en.wikipedia.org/wiki/Magnetochemistry, read on 2026-12-20; OpenStax "
        "Chemistry 2e, §19.3, Spectroscopic and Magnetic Properties of Coordination "
        "Compounds"
    ),
    source=(
        "Wikipedia, Magnetochemistry (spin-only formula), "
        "https://en.wikipedia.org/wiki/Magnetochemistry, read on 2026-12-20; OpenStax "
        "Chemistry 2e, §19.3, Spectroscopic and Magnetic Properties of Coordination "
        "Compounds"
    ),
)
def spin_only(low, high, seen):
    """The moment seen, in Bohr magnetons, agrees with the spin-only moment.

    The filling is t_2g^low e_g^high, and its unpaired electrons give the spin-only value.
    Approximate: the errors of the two together may add up to at most half a Bohr magneton, which
    is half of the least step between neighbouring spin-only moments, so a moment seen with a
    wider spread says nothing about the count.
    """
    # t_2g has three orbitals and e_g two.
    unpaired = _unpaired(3, low) + _unpaired(2, high)
    return agrees(spin_only_moment(unpaired), seen, within=_NEIGHBOURS)


# Electrons around a metal, by the neutral method: a ligand gives what it has as a free atom or
# molecule, and the charge is added or taken away at the end.
# Carbon monoxide and water give a lone pair, the ring of cyclopentadienyl
# its five pi electrons, and cyanide one.
_GIVES = {"CO": 2, "C5H5": 5, "CN": 1, "H2O": 2}


def count_electrons(metal, ligands, charge=0, metal_bonds=0):
    """The electrons around a d-block metal: its own s and d electrons, the ligands', and one per
    metal bond. Covered: Ca to Zn, Sr to Cd, and Hf to Hg, counted by their own shells."""
    _counting.no_truth_values(charge=charge, metal_bonds=metal_bonds)
    if not ligands:
        raise ChemError("a complex needs at least one ligand, such as CO")
    for name in ligands:
        if name not in _GIVES:
            raise ChemError(
                f"no electron count for the ligand {name}: use one of {', '.join(_GIVES)}"
            )
    if metal_bonds < 0:
        raise ChemError(f"metal_bonds cannot be below zero: it is {metal_bonds}")
    outer = _outer(metal)

    # A positive charge means electrons have gone, so it is taken away.
    return outer + sum(map(_GIVES.get, ligands)) - charge + metal_bonds


def _only_pi_acids(metal, ligands, charge, metal_bonds):
    """Every ligand is a pi acid, carbon monoxide, cyclopentadienyl, or cyanide, around a d-block
    metal: the rule is a tendency, and V(CO)6, ferrocenium and flat [Ni(CN)4]2- break it."""
    # A metal outside the covered d block is outside the range, not an error.
    try:
        _outer(metal)
    except ChemError:
        return False
    return (
        len(ligands) > 0
        and all(name in ("CO", "C5H5", "CN") for name in ligands)
        and metal_bonds >= 0
    )


@law(
    when=_only_pi_acids,
    source=(
        "Wikipedia, 18-electron rule, https://en.wikipedia.org/wiki/18-electron_rule, "
        "read on 2026-12-20"
    ),
    source=(
        "Wikipedia, 18-electron rule, https://en.wikipedia.org/wiki/18-electron_rule, "
        "read on 2026-12-20"
    ),
)
def eighteen_electrons(metal, ligands, charge, metal_bonds):
    """A metal with only pi-acid ligands has 18 electrons: a full s, p, and d shell.

    Approximate: a tendency. It fails for 16-electron flat d8 ions and for a few 17-electron ones.
    """
    _counting.no_truth_values(charge=charge, metal_bonds=metal_bonds)
    return count_electrons(metal, ligands, charge, metal_bonds) == 18


# Splittings, cm^-1: Shriver, Atkins and Langford, Inorganic Chemistry, 2nd ed., Table 1 of
# https://chem.libretexts.org/Courses/Lafayette_College/CHEM_212_213%3A_Inorganic_Chemistry_(Nataro)/05%3A_Coordination_Chemistry/5.06%3A_Crystal_Field_Theory/5.6.04%3A_Factors_That_Affect_the_Magnitude_of_o
# The table gives no errors and rounds to hundreds, so each has a standard uncertainty of 100
# cm^-1 (one unit in its last place), which is an assumption. Another page (Table 1 of
# https://chem.libretexts.org/Bookshelves/Inorganic_Chemistry/Inorganic_Chemistry_(LibreTexts)/10%3A_Coordination_Chemistry_II_-_Bonding/10.03%3A_Ligand_Field_Theory/10.3.02%3A_Orbital_Splitting_and_Electron_Spin)
# lists 7500 for [Mn(H2O)6]2+ where this one has 8500, so the real spread is larger than that.
# Shriver, Atkins and Langford, via LibreTexts 5.6.04, table of splittings

# A wavenumber: how many waves of the light fit in a centimetre, the usual unit
# of a splitting.
_cm = quantity("1 cm^-1")


def _cm_table(source, **numbers):
    """Each number as a measured wavenumber, with the error of 100 cm^-1."""
    return {k: measured(f"{v}(100) cm^-1", source) for k, v in numbers.items()}


_DELTA = _cm_table(
    "libretexts-crystal-field", V=12600, Cr=13900, Mn=8500, Fe=10400, Co=9300, Ni=8500
)  # M2+ water
_CR = _cm_table("libretexts-crystal-field", Cl=13000, H2O=17400, NH3=21500, CN=26600)  # [CrL6]
_RH = _cm_table("libretexts-crystal-field", Cl=20400, H2O=27000, NH3=34000, CN=45500)  # [RhL6]
_OTHER = _cm_table(  # [Fe(CN)6]4-, [CoF6]3-, tetrahedral [CoX4]2-, and [Ti(H2O)6]3+
    "libretexts-crystal-field",
    FeCN6=32800,
    CoF6=13000,
    CoCl4=3300,
    CoBr4=2900,
    CoI4=2700,
    TiH2O6=20300,
)

# Pairing energies of free ions, cm^-1, the same rounding: Table 4 of
# https://chem.libretexts.org/Bookshelves/Inorganic_Chemistry/Inorganic_Chemistry_(LibreTexts)/10%3A_Coordination_Chemistry_II_-_Bonding/10.03%3A_Ligand_Field_Theory/10.3.02%3A_Orbital_Splitting_and_Electron_Spin
_PAIRING = _cm_table("libretexts-pairing-energies", Mn=25500, Fe=17600, Co=22500, Co3=21000)

# Hydration enthalpies of M2+, kJ/mol: Lancashire, Table 3 of
# https://chem.libretexts.org/Courses/University_of_California_Davis/Chem_124A%3A_Fundamentals_of_Inorganic_Chemistry/09%3A_Crystal_Field_Theory/9.02%3A_Crystal_Field_Stabilization_Energy
# Whole kJ/mol are given without errors, so 1 kJ/mol is taken as the standard uncertainty. Such
# values come from cycles that use other measured numbers, and are not direct measurements.
# Lancashire, UC Davis Chem 124A, table of M2+ hydration
_HYDRATION = {
    name: measured(f"{v}(1) kJ/mol", "lancashire-hydration")
    for name, v in dict(
        Ca=-2469, V=-2777, Cr=-2792, Mn=-2733, Fe=-2840, Co=-2910, Ni=-2993, Zn=-2928
    ).items()
}  # fmt: skip
_ATOMS = {"Ca": Ca, "V": V, "Cr": Cr, "Mn": Mn, "Fe": Fe, "Co": Co, "Ni": Ni, "Zn": Zn}

# h c N: turns a wavenumber into an energy per mole.
_per_mole = _constants.planck * _constants.speed_of_light * _constants.avogadro


@theorem
def counts_and_sizes_that_make_no_sense_are_refused():
    """Eleven d electrons, a negative distance, or an unknown ligand were a lookup or a number."""
    # Sizes that are fine by themselves, so that each request below fails for
    # one reason only.
    nanometre = quantity("0.2 nm")
    r2, r4 = quantity("5e-21 m^2"), quantity("4e-41 m^4")
    gap, pairing = quantity("20000 m^-1"), quantity("15000 m^-1")

    # Seven bad requests: too many or too few d electrons, a gap below zero, a
    # distance below zero, an unknown shape, an unknown ligand, and seven
    # electrons in three orbitals.
    refused = 0
    for ask in (
        lambda: ground_filling("octahedral", 11, gap, pairing),
        lambda: ground_filling("octahedral", -1, gap, pairing),
        lambda: ground_filling("octahedral", 5, -gap, pairing),
        lambda: field_splitting.formula("octahedral", 1, -nanometre, r2, r4),
        lambda: field_splitting.formula("cubic", 1, nanometre, r2, r4),
        lambda: count_electrons(Fe, ["CO", "NH3"]),
        lambda: spin_only_moment(0) and _unpaired(3, 7),
    ):
        try:
            ask()
        except ChemError:
            refused += 1
    return refused == 7


@theorem
def titanium_in_water_absorbs_where_the_gap_says():
    """[Ti(H2O)6]3+ has one d electron, and its band at 20300 cm^-1 is the gap itself.

    That is 243 kJ/mol, as printed in
    https://home.iitk.ac.in/~madhavr/CHM102/Notes_on_Coordination_Compounds.pdf, which also says
    the ion is purple. The conversion is checked with the number as printed. The band, with its
    error, is at a wavelength of 450 to 570 nm, between blue and green, so the ion takes out
    that light. The model explains the absorption; it does not predict the exact hue.
    """
    printed = quantity("20300 cm^-1")

    # The wavelength of the band is one over its wavenumber.
    return (
        d_count(Ti, 3) == 1
        and abs(_per_mole * printed - quantity("243 kJ/mol")) < quantity("0.5 kJ/mol")
        and quantity("450 nm") < 1 / _OTHER["TiH2O6"] < quantity("570 nm")
    )


@theorem
def ligands_rank_the_same_on_two_metals_but_cyanide_breaks_a_product_rule():
    """Cl, water, ammonia, cyanide rise alike on Cr(III) and Rh(III): the spectrochemical series.

    Rh over Cr is the same for chloride, water and ammonia (within their errors, about 3% each),
    and 9% higher for cyanide, beyond them, so a gap is not a metal factor times a ligand factor.
    """
    order = ("Cl", "H2O", "NH3", "CN")

    # If each gap were a metal factor times a ligand factor, this ratio would be
    # one number.
    ratio = {x: _RH[x] / _CR[x] for x in order}
    return (
        _CR["Cl"] < _CR["H2O"] < _CR["NH3"] < _CR["CN"]
        and _RH["Cl"] < _RH["H2O"] < _RH["NH3"] < _RH["CN"]
        and agrees(ratio["H2O"], ratio["Cl"])
        and agrees(ratio["NH3"], ratio["Cl"])
        and not agrees(ratio["CN"], ratio["Cl"])
    )


@theorem
def the_quadrupole_term_cancels_in_both_shapes():
    """Taking the <r^2> term out leaves the gap as it was: it sums to zero over the ligands.

    With <r^2> at 5e-21 m^2 or at nothing, the gap differs by under a millionth. The remaining
    doubt is that of the constants.
    """
    a, r4 = quantity("0.2 nm"), quantity("4e-41 m^4")

    # The raw sum for each shape, once with <r^2> and once without it.
    both = [
        (
            _add_up_the_charges(g, 1, a, quantity("5e-21 m^2"), r4),
            _add_up_the_charges(g, 1, a, quantity("0 m^2"), r4),
        )
        for g in _DIRECTIONS
    ]
    return all(abs(with_r2 - without) < abs(without) / 10**6 for with_r2, without in both)


@theorem
def the_formula_is_silent_when_the_electron_reaches_the_ligands():
    """If <r^4> is above a^4 the series does not hold, so the formula is not asked."""
    case = ("octahedral", 1, quantity("0.2 nm"), quantity("5e-21 m^2"))

    # a^4 is 1.6e-39 m^4: 4e-41 is well inside it, and 2e-39 beyond it.
    return field_splitting.applies(*case, quantity("4e-41 m^4")) and not (
        field_splitting.applies(*case, quantity("2e-39 m^4"))
    )


@theorem
def a_tetrahedron_splits_by_four_ninths_and_upside_down():
    """Same ligands, same distance: the raw sum gives -4/9 of the octahedral gap, not -1/2."""
    args = (1, quantity("0.2 nm"), quantity("5e-21 m^2"), quantity("4e-41 m^4"))
    octa = field_splitting("octahedral", *args)
    tetra = field_splitting("tetrahedral", *args)

    # The raw sums of point charges give the same ratio as the formula.
    raw = _add_up_the_charges("tetrahedral", *args) / _add_up_the_charges("octahedral", *args)
    return (
        tetrahedral_is_four_ninths(octa, tetra)
        and not tetrahedral_is_four_ninths(octa, -octa / 2)
        and abs(raw + exact("4/9")) < exact("1e-6")
    )


@theorem
def tetrahedral_cobalt_is_high_spin_because_its_gap_is_small():
    """[CoCl4]2- (3300 cm^-1), [CoBr4]2- (2900) and [CoI4]2- (2700) lie far under P = 22500.

    The gaps are from the table above. All three have 3 unpaired electrons. They fall in the
    order of the halides in the series, but with errors of 300 cm^-1 each, the table cannot
    tell bromide from iodide, so no order is claimed.
    """
    # Co(II) is d7: four electrons fill the lower pair of orbitals and three sit
    # alone above.
    d, pairing = d_count(Co, 2), _PAIRING["Co"]
    gaps = [_OTHER["CoCl4"], _OTHER["CoBr4"], _OTHER["CoI4"]]
    return {unpaired_electrons("tetrahedral", d, g, pairing) for g in gaps} == {3}


@theorem
def water_leaves_iron_high_spin_and_cyanide_makes_it_low_spin():
    """Fe(II) is d6 with P = 17600 cm^-1. Water (10400) leaves 4 unpaired, cyanide (32800) none.

    [Fe(H2O)6]2+ has 4 unpaired electrons, as in https://en.wikipedia.org/wiki/Spin_states_(d_electrons),
    and [Fe(CN)6]4- is diamagnetic with low-spin iron(II), as in
    https://en.wikipedia.org/wiki/Ferrocyanide. A claim of 0 for the water ion is false.
    """
    d, pairing = d_count(Fe, 2), _PAIRING["Fe"]

    # Water's gap is under the pairing energy, so electrons spread out;
    # cyanide's is over it.
    return (
        spin_follows_the_gap("octahedral", d, _DELTA["Fe"], pairing, 4)
        and spin_follows_the_gap("octahedral", d, _OTHER["FeCN6"], pairing, 0)
        and not spin_follows_the_gap("octahedral", d, _DELTA["Fe"], pairing, 0)
    )


@theorem
def manganese_in_water_and_cobalt_fluoride_are_high_spin():
    """Mn(II) (8500 against P 25500) has 5 unpaired; Co(III) fluoride has 4.

    [Mn(H2O)6]2+ is called high spin in the LibreTexts page 10.3.02 above, and [CoF6]3- is a
    high-spin d6 example in https://en.wikipedia.org/wiki/Spin_states_(d_electrons). Its gap is
    13000 cm^-1 against P = 21000. No sourced low-spin Co(III) case is used: the one that has
    a gap and a pairing energy here, [Co(NH3)6]3+, is within 10% of P, which is no test.
    """
    # Mn(II) is d5 and Co(III) is d6; both gaps lie well under their pairing
    # energies.
    mn, co = d_count(Mn, 2), d_count(Co, 3)
    return (
        (mn, co) == (5, 6)
        and spin_follows_the_gap("octahedral", mn, _DELTA["Mn"], _PAIRING["Mn"], 5)
        and spin_follows_the_gap("octahedral", co, _OTHER["CoF6"], _PAIRING["Co3"], 4)
        and not spin_follows_the_gap("octahedral", co, _OTHER["CoF6"], _PAIRING["Co3"], 0)
    )


@theorem
def the_levels_keep_their_centre_and_one_electron_drops_by_two_fifths_or_three_fifths():
    """A full set of five orbitals has no net shift, and a single d electron lowers by 2/5 or 3/5.

    So 3 x (-2/5) + 2 x (3/5) = 0 in an octahedron and 2 x (-3/5) + 3 x (2/5) = 0 in a
    tetrahedron (the barycentre rule), and the field energy of d1 is -2/5 of the gap in an
    octahedron and -3/5 in a tetrahedron, where the e set is lowest.
    """
    # Any gap and pairing energy will do: the claims hold for all of them.
    gap, pairing = quantity("10000 cm^-1"), quantity("20000 cm^-1")

    # For each shape: orbitals below times their level, plus orbitals above
    # times theirs.
    centres = [sum((n * level for n, level in ((a, b), (c, d)))) for a, b, c, d in _LEVELS.values()]
    return (
        centres == [0, 0]
        and field_energy("octahedral", 1, gap, pairing) == -exact("2/5") * gap
        and field_energy("tetrahedral", 1, gap, pairing) == -exact("3/5") * gap
    )


@theorem
def the_spin_law_is_silent_where_there_is_no_choice():
    """A d3 ion can only fill t_2g, and tetrahedral cases are not covered; d6 octahedral is.
    A gap within 10% of the pairing energy is no test either."""
    gap, pairing = quantity("10000 cm^-1"), quantity("20000 cm^-1")

    # The last two gaps are 5% and 20% above the pairing energy: inside and
    # outside the 10%.
    return (
        not spin_follows_the_gap.applies("octahedral", 3, gap, pairing, 3)
        and not spin_follows_the_gap.applies("tetrahedral", 6, gap, pairing, 4)
        and spin_follows_the_gap.applies("octahedral", 6, gap, pairing, 4)
        and not spin_follows_the_gap.applies("octahedral", 6, pairing * exact("1.05"), pairing, 0)
        and spin_follows_the_gap.applies("octahedral", 6, pairing * exact("1.2"), pairing, 0)
    )


# Moments seen, in Bohr magnetons (ranges over several compounds): Housecroft, Inorganic
# Chemistry, table in
# https://chem.libretexts.org/Bookshelves/Inorganic_Chemistry/Map%3A_Inorganic_Chemistry_(Housecroft)/20%3A_d-Block_Metal_Chemistry_-_Coordination_Complexes/20.10%3A_Magnetic_Properties/20.10A%3A_Magnetic_Susceptibility_and_the_Spin-only_Formula
# A range is not an error, so each is written as its middle, with a bound that covers the whole
# range (the standard uncertainty is a third of the half-width, rounded up). Each is
# (t2g electrons, eg electrons, moment seen).
_SEEN = {
    "Cr3+": (3, 0, measured("3.80(4)", "housecroft-inorganic-chemistry")),  # 3.70 to 3.90
    "Mn2+": (3, 2, measured("5.875(75)", "housecroft-inorganic-chemistry")),  # 5.65 to 6.10
    "Fe3+": (3, 2, measured("5.85(5)", "housecroft-inorganic-chemistry")),  # 5.7 to 6.0
    "Ni2+": (6, 2, measured("3.15(12)", "housecroft-inorganic-chemistry")),  # 2.8 to 3.5
    "Cu2+": (6, 3, measured("1.95(9)", "housecroft-inorganic-chemistry")),  # 1.70 to 2.20
    "Co2+": (5, 2, measured("4.65(12)", "housecroft-inorganic-chemistry")),  # 4.3 to 5.0
    "Fe2+": (4, 2, measured("5.40(10)", "housecroft-inorganic-chemistry")),  # 5.1 to 5.7
    "Cr2+": (3, 1, measured("4.825(25)", "housecroft-inorganic-chemistry")),  # 4.75 to 4.90
}


@theorem
def spin_only_moments_match_where_the_orbit_is_quenched():
    """Cr3+, Cr2+, Mn2+, Fe3+, Ni2+, and Cu2+ agree with the spin-only value, within errors."""
    return all(spin_only(*_SEEN[i]) for i in ("Cr3+", "Cr2+", "Mn2+", "Fe3+", "Ni2+", "Cu2+"))


@theorem
def cobalt_two_and_iron_two_are_above_the_spin_only_value():
    """Co(II) high spin (t_2g^5 e_g^2) has 4.3 to 5.0 where 3.87 is predicted; Fe(II) 5.1 to 5.7.

    Their orbits are not quenched, so the law is not asked. Adding the orbit, with L = 3 for the
    4F ground term of Co2+, gives sqrt(4 S (S + 1) + L (L + 1)) = 5.20, above everything seen.
    """
    cobalt, iron = _SEEN["Co2+"][2], _SEEN["Fe2+"][2]

    # S = 3/2 for three unpaired electrons, and L = 3, so L (L + 1) = 3 x 4.
    with_orbit = sqrt(4 * exact("3/2") * exact("5/2") + 3 * 4)
    return (
        not spin_only.applies(*_SEEN["Co2+"])
        and not spin_only.applies(*_SEEN["Fe2+"])
        and spin_only_moment(3) < cobalt < with_orbit
        and spin_only_moment(4) < iron
    )


@theorem
def a_wrong_count_of_unpaired_electrons_misses_the_moment():
    """Two unpaired electrons for Mn(II) gives 2.83, far under the 5.65 to 6.10 seen: false."""
    # Swap the fillings of Mn(II), t_2g^3 e_g^2, and Ni(II), t_2g^6 e_g^2: each
    # fails for the other.
    return (
        not spin_only(6, 2, _SEEN["Mn2+"][2])
        and spin_only(3, 2, _SEEN["Mn2+"][2])
        and not spin_only(3, 2, _SEEN["Ni2+"][2])
        and spin_only(6, 2, _SEEN["Ni2+"][2])
    )


@theorem
def the_free_electron_g_changes_the_spin_only_moment_by_a_tenth_of_a_percent():
    """`magnetic_moments` has g = 2.0023, 0.12% over the 2 of the formula: far under the errors."""
    five = spin_only_moment(5)
    with_g = _magnetic.electron_g / 2 * five

    # The change must also be under a twentieth of the error of the moment seen
    # for Mn(II).
    return (
        with_g > five
        and with_g / five - 1 < exact("0.0012")
        and (with_g - five) < _SEEN["Mn2+"][2].error / 20
    )


@theorem
def ions_have_the_same_d_count_whatever_the_atom_does():
    """Chromium and copper move an electron from 4s to 3d, yet Cr3+ is d3 and Cu2+ is d9."""
    counts = [d_count(Fe, 2), d_count(Cr, 3), d_count(Cu, 2), d_count(Zn, 2), d_count(Ti, 3)]
    return counts == [6, 3, 9, 10, 1]


@theorem
def eighteen_electrons_is_met_by_the_well_known_carbonyls_and_ferrocene():
    """Cr(CO)6, Fe(CO)5, Ni(CO)4, ferrocene, [Mn(CO)6]+, and Mn2(CO)10 with its Mn-Mn bond.

    The page https://en.wikipedia.org/wiki/18-electron_rule names ferrocene, iron pentacarbonyl,
    chromium carbonyl and nickel carbonyl as well-known examples. The last two are counted here
    in the usual way and are not on that page.
    """
    # Cr has 6 electrons and six CO give 12; Fe 8 + 10; Ni 10 + 8; Fe with two
    # rings 8 + 10; Mn+ 7 + 12 - 1; and each Mn of Mn2(CO)10 has 7 + 10 and one
    # from its bond to the other.
    return (
        eighteen_electrons(Cr, ("CO",) * 6, 0, 0)
        and eighteen_electrons(Fe, ("CO",) * 5, 0, 0)
        and eighteen_electrons(Ni, ("CO",) * 4, 0, 0)
        and eighteen_electrons(Fe, ("C5H5",) * 2, 0, 0)
        and eighteen_electrons(Mn, ("CO",) * 6, 1, 0)
        and eighteen_electrons(Mn, ("CO",) * 5, 0, 1)
    )


@theorem
def the_rule_fails_for_vanadium_carbonyl_ferrocenium_and_flat_nickel_cyanide():
    """V(CO)6 and [Fe(C5H5)2]+ have 17 (the page above lists both); [Ni(CN)4]2- has 16, flat d8.

    The page says that low-spin d8 ions such as Ni(II) are square planar, which leaves 16.
    """
    # V has 5 + 12; ferrocenium is ferrocene less one; Ni has 10, four cyanides
    # 4, and -2 adds 2.
    return (
        not eighteen_electrons(V, ("CO",) * 6, 0, 0)
        and not eighteen_electrons(Fe, ("C5H5",) * 2, 1, 0)
        and not eighteen_electrons(Ni, ("CN",) * 4, -2, 0)
        and count_electrons(V, ("CO",) * 6) == 17
        and count_electrons(Fe, ("C5H5",) * 2, 1) == 17
        and count_electrons(Ni, ("CN",) * 4, -2) == 16
    )


@theorem
def second_and_third_row_metals_are_counted_by_their_own_shells():
    """Rh(3+) is d6 and Pd(2+) d8 (4d, not 3d); Mo(CO)6 and W(CO)6 have 18 electrons.

    Oxygen is no metal, and Zn with a charge of 4 would open a full d shell: both are refused.
    """
    refused = 0
    for ask in (lambda: d_count(O, 2), lambda: d_count(Zn, 4), lambda: count_electrons(Fe, ())):
        try:
            ask()
        except ChemError:
            refused += 1

    # W(6+) has lost all six of its 5d and 6s electrons.
    return (
        (d_count(Rh, 3), d_count(Pd, 2), d_count(W, 6)) == (6, 8, 0)
        and eighteen_electrons(Mo, ("CO",) * 6, 0, 0)
        and eighteen_electrons(W, ("CO",) * 6, 0, 0)
        and not eighteen_electrons.applies(O, ("CO",) * 6, 0, 0)
        and not eighteen_electrons.applies(Fe, (), 0, 0)
        and refused == 3
    )


@theorem
def aqua_ions_are_not_under_the_rule():
    """[Ti(H2O)6]3+ has 13 electrons and water is no pi acid, so the law is not asked."""
    # Ti has 4, six waters give 12, and the charge of 3+ takes 3 away.
    return (
        not eighteen_electrons.applies(Ti, ("H2O",) * 6, 3, 0)
        and count_electrons(Ti, ("H2O",) * 6, 3) == 13
        and eighteen_electrons.applies(Cr, ("CO",) * 6, 0, 0)
    )


def _without_the_field(name):
    """A hydration enthalpy with the crystal field energy of the aqua ion taken out.

    The filling comes from the gap and the pairing energy. Chromium has no pairing energy in
    the tables used, so its filling is the one that its moment gives: [Cr(H2O)6]2+ agrees with
    4 unpaired electrons, t_2g^3 e_g^1 (see `_SEEN`).
    """
    d = d_count(_ATOMS[name], 2)

    # An empty or full d shell gains nothing from the field.
    if d in (0, 10):
        return _HYDRATION[name]

    gap = _DELTA[name]
    if name == "Cr":
        assert spin_only(*_SEEN["Cr2+"]) and d == 4
        field = filling_energy("octahedral", 3, 1, gap)
    else:
        field = field_energy("octahedral", d, gap, _PAIRING.get(name, 0 * _cm))

    # The field energy is zero or below (zero for high-spin d5), so taking it
    # out leaves the enthalpy less negative or as it was.
    return _HYDRATION[name] - _per_mole * field


@theorem
def hydration_has_two_humps_that_the_field_energy_accounts_for():
    """From Ca to Zn the enthalpies rise and fall twice; less the field energy, they fall steadily.

    The enthalpies and the splittings come from different sources. Before the correction, Mn is
    above both Cr and Fe and Zn is above Ni, which are the two humps. After it, each metal is
    below the one before. Distances from the straight line between Ca and Zn are, in kJ/mol,
    170 for V and 157 for Ni before, with errors of about 10, and at most 46 (for Fe) after,
    with errors of about 10. So each of the two is farther from the line before the correction
    than every metal is after it. The correction takes out the humps and most of the distance,
    and not all of it. The rest is not explained here: a straight line is only a guide, and
    nothing says that the other terms, such as the shrinking of the ions across the row, fall on
    one. Ti and Cu are left out because the table has no splitting for them.
    """
    number = {name: _isotopes.atomic_number(_ATOMS[name]) for name in _ATOMS}
    names = list(_ATOMS)

    def away(values):
        """How far each metal lies from the line between calcium and zinc."""
        # Zinc is ten places after calcium, which has atomic number 20.
        low, high = values["Ca"], values["Zn"]
        return {n: abs(values[n] - low - (high - low) * (number[n] - 20) / 10) for n in names}

    before = _HYDRATION
    after = {n: _without_the_field(n) for n in names}
    off_before, off_after = away(before), away(after)
    series = [after[n] for n in names]

    # The humps are there before; after, each metal is below the last; and V and
    # Ni were farther from the line before than any metal is after.
    return (
        before["Mn"] > before["Cr"]
        and before["Mn"] > before["Fe"]
        and before["Zn"] > before["Ni"]
        and all(series[i + 1] < series[i] for i in range(len(series) - 1))
        and all(off_before[n] > off_after[m] for n in ("V", "Ni") for m in names)
    )
