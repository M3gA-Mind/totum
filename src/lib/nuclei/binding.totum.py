"""The energy that holds nuclei together, and what fission and fusion release."""

# The speed of light turns a mass into an energy, by E = mc^2.
_c = use("constants").speed_of_light
_counting = use("counting")
_isotopes = use("isotopes")
_neutron = use("particles").neutron

# A hydrogen atom stands for each proton, so that the electrons of a neutral
# atom are counted on both sides.
_hydrogen = _isotopes.isotope(H, 1)

# Every isotope that does not decay, of every element.
_stable = [i for x in _isotopes.elements.values() for i in _isotopes.isotopes_of(x) if i.stable]


def binding_energy(isotope_):
    """The energy needed to take a nucleus apart, from the mass it lacks."""
    # The atom weighs less than its protons, neutrons and electrons weighed one
    # by one.
    parts = isotope_.protons * _hydrogen.mass + isotope_.neutrons * _neutron.mass
    return (parts - isotope_.mass) * _c**2


def binding_per_nucleon(isotope_):
    """The binding energy shared out over every proton and neutron."""
    return binding_energy(isotope_) / isotope_.mass_number


def energy_released(before, after):
    """The energy freed when nuclei change, from the mass that disappears.

    Each side is a list of isotopes and neutrons. Both sides must hold the same electrons.
    """
    return (sum(x.mass for x in before) - sum(x.mass for x in after)) * _c**2


def _root(x, n):
    """The n-th root of x, such as the cube root when n is 3."""
    return exp(log(x) / n)


# Rohlf, Modern Physics from alpha to Z0 (Wiley, 1994), liquid-drop mass formula.
_ROHLF = "J. W. Rohlf, Modern Physics from alpha to Z0 (1994), measured nuclear masses"
surface_coefficient = exact("17.8")
"""The surface coefficient in MeV, fitted to nuclear masses."""
coulomb_coefficient = exact("0.711")
"""The Coulomb coefficient in MeV, fitted to nuclear masses."""
pairing_coefficient = exact("11.18")
"""The pairing coefficient in MeV, fitted to nuclear masses."""

_a, _z, _surface, _coulomb = (unknown(name) for name in ("A", "Z", "surface", "coulomb"))


def _surface_scaled(mass_number):
    """The positive surface cost in MeV multiplied by the radius factor A^(1/3)."""
    return surface_coefficient * mass_number


def _coulomb_scaled(protons):
    """The positive Coulomb cost in MeV multiplied by the radius factor A^(1/3)."""
    return coulomb_coefficient * protons * (protons - 1)


def _heavy_enough_for_the_fit(mass_number, surface):
    """The nucleus has at least 40 protons and neutrons."""
    return mass_number >= 40


@law(when=_heavy_enough_for_the_fit, over=(_a, _surface), fitted_on=_ROHLF)
def mass_formula_surface(mass_number, surface):
    """The mass formula's surface cost in MeV, multiplied by A^(1/3)."""
    return surface == _surface_scaled(mass_number)


def _charged(protons, coulomb):
    """The nucleus has at least one proton."""
    return protons >= 1


@law(when=_charged, over=(_z, _coulomb), fitted_on=_ROHLF)
def mass_formula_coulomb(protons, coulomb):
    """The mass formula's Coulomb cost in MeV, multiplied by A^(1/3)."""
    return coulomb == _coulomb_scaled(protons)


def estimated_binding(protons, mass_number):
    """The binding energy from the semi-empirical mass formula, with Rohlf's coefficients.

    The volume, surface, Coulomb, asymmetry and pairing coefficients describe measured
    nuclear masses. They are empirical inputs. The comparison below assesses residuals
    against mass data and does not establish an independent prediction.

    It treats the nucleus as a drop of liquid: neighbours attract, the surface has fewer of
    them, protons repel, and equal and even numbers of protons and neutrons are favoured.
    """
    _counting.no_truth_values(protons=protons, mass_number=mass_number)
    a, z = mass_number, protons

    # Paired protons and paired neutrons bind more tightly: +1 when both counts
    # are even, -1 when both are odd, and 0 when the mass number is odd.
    evenness = {(0, 0): 1, (1, 1): -1}.get((z % 2, (a - z) % 2), 0)

    # Five terms, each in megaelectronvolts (MeV): the volume, which grows with
    # every nucleon; the surface, which goes as the area of the drop; the
    # repulsion of the protons; the cost of unequal numbers of protons and
    # neutrons; and the bonus for pairs.
    radius = _root(a, 3)
    megaelectronvolts = (
        exact("15.75") * a
        - (_surface_scaled(a) + _coulomb_scaled(z)) / radius
        - exact("23.7") * (a - 2 * z) ** 2 / a
        + pairing_coefficient * evenness / sqrt(a)
    )
    return megaelectronvolts * quantity("1 MeV")


def _heavy(isotope_):
    """The nucleus has at least 40 protons and neutrons."""
    return isotope_.mass_number >= 40


@law(when=_heavy, fitted_on=_ROHLF)
def liquid_drop(isotope_):
    """A heavy nucleus is bound about as strongly as a drop of liquid would be.

    Approximate: within 2%, and within 1% above mass number 100, for all 2301 nuclides that
    have been weighed in this range. It misses the extra binding of full nuclear shells, which
    `shell_model` explains. Lighter nuclei with lopsided numbers can be far off.
    """
    # The binding from the measured mass, against the estimate from the formula.
    measured_ = binding_energy(isotope_)
    estimate = estimated_binding(isotope_.protons, isotope_.mass_number)
    return abs(measured_ - estimate) < measured_ * exact("0.02")


@theorem
def the_formula_fits_every_stable_heavy_isotope():
    """It also fits the worst cases among heavy unstable ones, tin-100 and tin-132."""
    # Tin-100 and tin-132 sit on full shells, where the drop misses the most.
    heavy = [i for i in _stable if liquid_drop.applies(i)]
    lopsided = [_isotopes.isotope(*x) for x in ((Sn, 100), (Sn, 132))]
    return len(heavy) > 100 and all(liquid_drop(i) for i in heavy + lopsided)


@theorem
def the_pieces_of_the_formula_stop_where_the_fit_does():
    """The surface cost is for 40 nucleons or more, and the Coulomb cost needs a proton."""
    return (
        mass_formula_surface.applies(exact(40), exact(712))
        and not mass_formula_surface.applies(exact(39), exact(694))
        and mass_formula_coulomb.applies(exact(26), exact(462))
        and not mass_formula_coulomb.applies(exact(0), exact(0))
    )


@theorem
def the_formula_does_not_cover_helium():
    """Helium-4 is far too light for the liquid drop, so the law refuses it."""
    return not liquid_drop.applies(_isotopes.isotope(He, 4))


@theorem
def nickel_62_is_bound_most_tightly():
    """Nickel-62 holds each nucleon tighter than any other stable nucleus does.

    So energy is freed by joining nuclei lighter than it, and by splitting
    heavier ones.
    """
    # Hydrogen-1 is a lone proton, with nothing to bind.
    nickel = binding_per_nucleon(_isotopes.isotope(Ni, 62))
    others = [i for i in _stable if i.name not in ("Ni-62", "H-1")]
    return all(binding_per_nucleon(i) < nickel for i in others)


@theorem
def helium_is_held_by_28_3_megaelectronvolts():
    """Pulling helium-4 apart into two protons and two neutrons takes 28.3 MeV.

    That is millions of times the few electronvolts of a chemical bond.
    """
    energy = binding_energy(_isotopes.isotope(He, 4))
    return abs(energy - quantity("28.296 MeV")) < quantity("0.001 MeV")


@theorem
def splitting_uranium_frees_about_173_megaelectronvolts():
    """Uranium-235 that takes in a neutron and splits frees about 173 MeV.

    It splits here into barium-141, krypton-92 and three neutrons, one of many
    ways it can.
    """
    fragments = [_isotopes.isotope(Ba, 141), _isotopes.isotope(Kr, 92), *[_neutron] * 3]
    energy = energy_released([_isotopes.isotope(U, 235), _neutron], fragments)
    return abs(energy - quantity("173.3 MeV")) < quantity("0.1 MeV")


@theorem
def joining_hydrogen_frees_17_6_megaelectronvolts():
    """Deuterium and tritium fuse into helium-4 and a neutron: 17.6 MeV."""
    fuel = [_isotopes.isotope(H, 2), _isotopes.isotope(H, 3)]
    energy = energy_released(fuel, [_isotopes.isotope(He, 4), _neutron])
    return abs(energy - quantity("17.59 MeV")) < quantity("0.01 MeV")


_BMP = (
    "Bohr, Mottelson and Pines, Possible Analogy between the Excitation Spectra of Nuclei and "
    "Those of the Superconducting Metallic State, Phys. Rev. 110, 936-938 (1958), "
    "doi:10.1103/PhysRev.110.936"
)


def pairing_gap_estimate(mass_number):
    """The gap the mass formula implies: its pairing coefficient over the square root of A.

    Adding one nucleon to an even-even nucleus costs about this much, because the new one has no
    partner. The coefficient is the formula's own, fitted to masses by Rohlf, so this is not an
    independent prediction of the gap; it is the same fit read as an energy.
    """
    _counting.no_truth_values(mass_number=mass_number)
    if mass_number < 1:
        raise ChemError(f"the mass number must be at least 1: it is {mass_number}")
    return pairing_coefficient * quantity("1 MeV") / sqrt(mass_number)


def _need_a_chain(lighter, middle, heavier):
    """Refuse three nuclei that are not consecutive isotopes of one element."""
    protons = {lighter.protons, middle.protons, heavier.protons}
    if len(protons) != 1:
        raise ChemError(f"the three nuclei must have the same number of protons: {sorted(protons)}")
    numbers = (lighter.mass_number, middle.mass_number, heavier.mass_number)
    if numbers != (middle.mass_number - 1, middle.mass_number, middle.mass_number + 1):
        raise ChemError(f"the mass numbers must be consecutive and in order: they are {numbers}")


def three_point_gap(lighter, middle, heavier):
    """The odd-even staggering of the measured masses, around the middle nucleus.

    Half the second difference of the three masses, in energy, with the sign that makes it positive
    when the middle nucleus is the more tightly bound of the pattern. It is the spectroscopic gap of
    Bohr, Mottelson and Pines: an unpaired nucleon costs about one gap, so masses along a chain
    zigzag instead of lying on a smooth curve.

    Only the three atomic masses enter. In the second difference the protons and the neutrons each
    cancel, so neither the neutron mass nor the hydrogen mass is needed, and the small uncertainty
    that is left is the uncertainty of the three measurements alone. Taking it through
    `binding_energy` instead would add those two masses three times over and leave a bound of about
    a megaelectronvolt, far wider than the gap itself.
    """
    _need_a_chain(lighter, middle, heavier)
    second = heavier.mass - 2 * middle.mass + lighter.mass
    neutrons = middle.mass_number - middle.protons
    return (1 if neutrons % 2 == 0 else -1) * second * _c**2 / 2


def _a_chain_that_is_not_odd_odd_self_conjugate(lighter, middle, heavier):
    """The three nuclei are consecutive isotopes of one element, the middle one has at least 16
    nucleons, and it is not an odd-odd nucleus with as many neutrons as protons.
    """
    protons = middle.protons
    return (
        lighter.protons == protons
        and heavier.protons == protons
        and lighter.mass_number == middle.mass_number - 1
        and heavier.mass_number == middle.mass_number + 1
        and middle.mass_number >= 16
        and not (middle.mass_number == 2 * protons and protons % 2 == 1)
    )


@law(when=_a_chain_that_is_not_odd_odd_self_conjugate, source=_BMP)
def odd_even_staggering(lighter, middle, heavier):
    """Nucleons pair up, so a nucleus with an even number of them is bound more tightly than the
    average of its two neighbours.

    The claim is the sign alone, with no tolerance: the gap taken from the measured masses is above
    zero. It is decided at the low end of the measurement, so a chain whose masses are too poorly
    known to settle the sign fails the claim rather than passing it by accident. Of the 2123 chains
    in the library's mass table with a middle nucleus of at least 16 nucleons, 2076 are decided
    positive, 43 are undecided because the masses are not precise enough, and 4 are decided
    negative. All 4 are odd-odd nuclei with as many neutrons as protons, which the range excludes:
    there a proton and a neutron in the same orbit pair with each other, and that binding grows
    until it cancels the staggering and then reverses it. The excluded class is one kind of nucleus,
    not a list of exceptions, and the whole of it is shown in
    `the_self_conjugate_odd_odd_nuclei_turn_the_staggering_round`.
    """
    return three_point_gap(lighter, middle, heavier).least > 0


def _chain(protons, mass_number):
    """The three nuclei around one isotope, lightest first."""
    return [_isotopes.nucleus(protons, mass_number + n) for n in (-1, 0, 1)]


@theorem
def tin_and_lead_stagger_whichever_parity_the_neutrons_have():
    """Tin-110, tin-111 and lead-184 each stagger by more than a megaelectronvolt.

    Tin-110 has 60 neutrons and tin-111 has 61, so the two sit on opposite sides of the zigzag, and
    both come out positive: 1.558 MeV and 1.310 MeV. Lead-184 gives 1.491 MeV. The sign does not
    depend on which parity the middle nucleus has, because the definition carries the sign of the
    neutron number; what the law claims is that pairing always costs energy to break.

    Those three figures are quoted, not claimed. The theorem asserts the sign, which the theory
    predicts, and nothing about the size, because any threshold in megaelectronvolts would be a
    number read off these very chains. How big the gap is, is asked in
    `the_mass_formula_misses_the_size_of_the_gap_in_heavy_nuclei`, where the measurement is held
    against the mass formula instead of against a number chosen here.
    """
    tin_110, tin_111 = _chain(50, 110), _chain(50, 111)
    lead_184 = _chain(82, 184)
    neutrons = [chain[1].mass_number - chain[1].protons for chain in (tin_110, tin_111)]
    return (
        odd_even_staggering(*tin_110)
        and odd_even_staggering(*tin_111)
        and odd_even_staggering(*lead_184)
        and neutrons == [60, 61]
    )


@theorem
def the_self_conjugate_odd_odd_nuclei_turn_the_staggering_round():
    """Vanadium-46, gallium-62, arsenic-66 and rubidium-74 stagger the wrong way.

    These are every nucleus in the library's table with an odd number of protons, as many neutrons
    as protons, and neighbours on both sides: the gap comes out at -0.129, -0.146, -0.263 and
    -0.301 MeV. They are the only four chains anywhere in the table that are decided negative, and
    the range refuses all four. Their lighter relatives of the same kind are positive but already
    small and falling - fluorine-18 gives 0.641 MeV, scandium-42 0.294, copper-58 0.166 - so this is
    one trend crossing zero near 46 nucleons, not four separate accidents. Bromine-70, the fifth of
    the kind above vanadium, sits at -0.045 MeV, which its masses cannot tell from zero.
    """
    broken = [_chain(23, 46), _chain(31, 62), _chain(33, 66), _chain(37, 74)]
    small = [_chain(9, 18), _chain(21, 42), _chain(29, 58)]
    return (
        all(three_point_gap(*chain).most < 0 for chain in broken)
        and not any(odd_even_staggering.applies(*chain) for chain in broken)
        and all(three_point_gap(*chain).least > 0 for chain in small)
        and all(not odd_even_staggering.applies(*chain) for chain in small)
        and odd_even_staggering.applies(*_chain(50, 110))
    )


@theorem
def the_mass_formula_misses_the_size_of_the_gap_in_heavy_nuclei():
    """The formula's pairing term is 0.824 MeV at lead-184, where the masses show 1.491 MeV.

    The gap the mass formula implies falls as one over the square root of A, which is the right
    shape for light nuclei and too small for heavy ones: at lead-184 the measured staggering is
    nearly twice it. Near a closed shell it fails the other way. Lead-207 sits beside doubly magic
    lead-208, and its second difference is dominated by the shell closure at 126 neutrons rather
    than by pairing, leaving 0.315 MeV against the formula's 0.777. The claim here is only the
    direction of each failure, which the measurements decide on their own; no band is fitted to
    them, and the pairing coefficient is Rohlf's, fitted to the same masses.
    """
    lead_184, lead_207 = _chain(82, 184), _chain(82, 207)
    measured_184 = three_point_gap(*lead_184) / quantity("1 MeV")
    measured_207 = three_point_gap(*lead_207) / quantity("1 MeV")
    estimate_184 = pairing_gap_estimate(184) / quantity("1 MeV")
    estimate_207 = pairing_gap_estimate(207) / quantity("1 MeV")
    return (
        measured_184.least > estimate_184.most
        and measured_207.most < estimate_207.least
        and pairing_gap_estimate(4) == pairing_coefficient * quantity("0.5 MeV")
    )
