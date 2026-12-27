"""Neighbours that point in opposite ways (antiferromagnets), and the magnetism of free electrons.

In an antiferromagnet each spin has a lower energy when its neighbours point the other way, so
below the Neel temperature T_N the crystal splits into two sublattices of opposite spins, and its
net moment is zero. Mean field, which lets each spin feel only the average of its neighbours,
gives a Neel temperature T_N = theta and above it a Curie-Weiss law C / (T + theta), with a minus
sign where a ferromagnet has one. Real crystals have a theta larger than T_N: a sheet of Ising
spins has 1.76, MnF2 about 1.7, and MnO about 5. Mean field leaves out that spins keep
fluctuating, and for MnO that the neighbours of the second shell matter as much as the first.
Below T_N the spins tip from the axis in waves, whose energy z J S sqrt(1 - gamma_k^2) goes
to zero at the centre of the zone and at the wavevector of the order.

A metal has no spins on its atoms, and is still weakly magnetic. A gas of free electrons has a
spin susceptibility that comes from the few electrons near the Fermi energy that can turn
(Pauli), and a diamagnetism a third as large and of the other sign from their orbits (Landau).
Both are for electrons that do not push each other. For sodium and potassium the sum is 62% and
73% of the measured susceptibility, and the spin part of sodium alone is about 1.4 times the
free value: the electrons help each other to line up (exchange), which the free gas leaves
out, and the ion cores add a diamagnetism that this program does not separate.

Susceptibilities are in SI: per volume without a unit, or per mole in m^3/mol. A table in cgs, as
CRC gives, is multiplied by 4 pi. Where the measured numbers come from is named at each one.
"""

use("sources")

_constants = use("constants")
_counting = use("counting")
_k, _avogadro = _constants.boltzmann, _constants.avogadro
_mu0, _hbar = _constants.vacuum_permeability, _constants.reduced_planck
_mu_b = use("magnetic_moments").bohr_magneton
_materials = use("magnetic_materials")
_ising = use("lined_up_spins")
_electron_gas = use("electron_gas")
_identical = use("identical_particles")
_solids = use("solids")
_electron_mass = use("particles").electron.mass

_half = exact("1/2")
_CGS = 4 * pi  # a cgs molar susceptibility, times this, is the SI one

_CRC = "crc-magnetic-susceptibility"

# What a law leaves out, as a bound on its answer. For the Curie-Weiss law: the filled shells add a
# diamagnetic part of about 1% (as in `magnetic_materials`).
_MODEL = Quantity.bounded(exact(1), pi.dimension, exact("0.01"))

# The moment of the electron is 1.00116 Bohr magnetons, not 1: its square is 0.23% more.
_FREE = Quantity.bounded(exact(1), pi.dimension, exact("0.003"))

# The crystals were measured at 5 K and the susceptibilities at room temperature, where sodium and
# potassium have grown by 6% and 7% in volume (linear expansion 71 and 83 millionths per kelvin,
# CRC Handbook). The molar susceptibility goes as the volume to 2/3, so this is under 5%.
_WARM = Quantity.bounded(exact(1), pi.dimension, exact("0.05"))

# The crystal of sodium was measured at 5 K, and the resonance at 77 K. Between them it grew by
# less than the room-temperature rate (71 millionths per kelvin, CRC Handbook) times 72 K, 0.52%
# in length, and the Pauli value goes as the length to -1: a bound of 0.6%.
_COLD = Quantity.bounded(exact(1), pi.dimension, exact("0.006"))

# The 5 to 292.5 K range of room temperature, as in `magnetic_materials`.
_room = quantity("292.5 K") * Quantity.bounded(exact(1), pi.dimension, exact("1/39"))


def _printed(text):
    """A number as it was printed in this file's text: half a unit of its last digit either way."""
    half = exact("0.5") / 10 ** len(text.partition(".")[2])
    return Quantity(exact(text), pi.dimension, half, measured=True)


def _reads(value, text):
    """The value is the number printed in `text`, to the error of its sources and the rounding.

    The sum of the two is what `agrees` is told to allow, so a value with a wide error is held to
    the digits and not turned away for being wide.
    """
    printed = _printed(text)
    return agrees(value, printed, within=value.error + printed.error)


def _table(text, source_key):
    """A measured molar susceptibility from a table in cgs, in SI."""
    return measured(text + " cm^3/mol", source_key) * _CGS


# ---------------------------------------------------------------------------------------------
# Neighbours that point in opposite ways
# ---------------------------------------------------------------------------------------------


def weiss_scale(coupling, neighbours, spin):
    """z J S (S + 1) / (3 k): mean field's theta, for the energy J S_i . S_j on each of z pairs.

    It is both the Neel temperature and the number in C / (T + theta). `coupling` must be above
    zero (J below zero would line the spins up) and the neighbours at least 1.
    """
    _counting.no_truth_values(neighbours=neighbours)
    if not (coupling > 0 * coupling and neighbours >= 1):
        raise ChemError(
            f"an antiferromagnet needs a coupling above zero and one neighbour or more: "
            f"{coupling}, {neighbours}"
        )
    if not (spin >= _half and 2 * spin == int(2 * spin)):
        raise ChemError(f"the spin must be 1/2, 1, 3/2, ... : it is {spin}")
    return neighbours * coupling * spin * (spin + 1) / (3 * _k)


def _pulls_apart(t_neel, coupling, neighbours, spin):
    """The coupling is above zero, there is a neighbour, and the spin is 1/2, 1, 3/2, ..."""
    return (
        coupling > 0 * coupling and neighbours >= 1 and spin >= _half and 2 * spin == int(2 * spin)
    )


@law(
    when=_pulls_apart,
    source="Neel, Ann. Phys. 10, 5 (1932), doi:10.1051/anphys/193210180005",
)
def mean_field_neel_point(t_neel, coupling, neighbours, spin):
    """Two sublattices of z neighbours each order at T_N = z J S (S + 1) / (3 k) (Neel, 1932).

    Approximate, and too high. For a square sheet of Ising spins, whose answer is exact (Onsager),
    it is 1.76 times too high, and for MnO, with the two shells of neighbours that neutron
    scattering
    finds, it is 1.6 times too high (192 K against 120 K, from table II of Pavizhakumari and
    Olsen, arXiv:2503.01283). It is a law for what mean field solves, and is not a prediction.
    """
    _counting.no_truth_values(neighbours=neighbours)
    return agrees(t_neel, weiss_scale(coupling, neighbours, spin))


def _warm_above(chi, density, g, spin, temperature, weiss):
    """The Weiss temperature is above zero, and the sample is at five times it or warmer."""
    return weiss > 0 * weiss and temperature >= 5 * weiss


@law(
    when=_warm_above,
    source="Neel, Ann. Phys. 12, 137 (1948), doi:10.1051/anphys/194812030137",
)
def curie_weiss_antiferromagnet(chi, density, g, spin, temperature, weiss):
    """Spins that prefer opposite neighbours give C / (T + theta), with theta above zero (Neel).

    Approximate: to 1%, as for the other laws of `magnetic_materials`, plus the gap of the formula
    to counted spins, which is under 0.9% from 5 theta upward (see
    `antiferromagnet_susceptibility`).
    It is for a weak field. Nearer than 5 theta the gap grows to 2.3% at 3 theta, for the sheet
    that was counted.
    Theta is the Weiss temperature found from
    warm samples, and is not the Neel temperature: in a real crystal it is 1.7 to 5 times as much.
    """
    return agrees(chi, _materials.curie_constant(density, g, spin) / (temperature + weiss) * _MODEL)


def _sheet_states():
    """Go through all 65,536 states of a 4 by 4 sheet that wraps around, and count each case.

    The case is the number of pairs of neighbours that agree and the total spin, which is the number
    of spins up less the number down. Each spin is one bit, four bits to a row.
    """
    cases = {}
    for state in range(1 << 16):
        unlike = (state ^ (state >> 4 | (state & 15) << 12)).bit_count()
        for row in range(4):
            line = state >> (4 * row) & 15
            unlike += (line ^ (line >> 1 | (line & 1) << 3)).bit_count()
        case = (32 - unlike, 16 - 2 * state.bit_count())
        cases[case] = cases.get(case, 0) + 1
    return cases


# The counts, made once.
_SHEET = _sheet_states()


def _counted_sheet(density, moment_, temperature, weiss):
    """Go through all 65,536 states of a 4 by 4 sheet that wraps around, unlike ones preferred.

    Each of the 16 spins has moment `moment_` up or down and 4 neighbours, so a pair has energy +J
    if it agrees and -J if not, with J = k theta / 4. With no field, the susceptibility is
    mu0 n m^2 <s^2> / (k T 16), with s the total spin and its mean taken over the Boltzmann weights.
    """
    ratio = weiss / (4 * temperature)

    # Weigh each case by exp(-J (agreeing - unlike) / kT), with 32 pairs in all.
    weight = total = 0
    for (like, spin_total), count in _SHEET.items():
        w = count * exp(ratio * exact(32 - 2 * like))
        weight += w
        total += w * spin_total**2
    return _mu0 * density * moment_**2 * total / weight / (_k * temperature * 16)


def _far_above(density, moment_, temperature, weiss):
    """The temperature is at least five times the Weiss temperature, and all are above zero."""
    return (
        weiss > 0 * weiss
        and temperature >= 5 * weiss
        and density > 0 * density
        and moment_ > 0 * moment_
    )


@reduction(
    of=_counted_sheet,
    when=_far_above,
    tried=[
        (quantity("1e28 m^-3"), _mu_b, quantity("500 K"), quantity("100 K")),
        (quantity("1e28 m^-3"), _mu_b, quantity("1500 K"), quantity("300 K")),
        (quantity("5e27 m^-3"), _mu_b, quantity("5000 K"), quantity("100 K")),
        (quantity("2e28 m^-3"), _mu_b, quantity("620 K"), quantity("120 K")),
    ],
    within=exact("0.01"),
)
def antiferromagnet_susceptibility(density, moment_, temperature, weiss):
    """Spins that prefer opposite neighbours give mu0 n m^2 / (k (T + theta)) (Neel, Weiss).

    Approximate: a counted 4 by 4 sheet, with 4 neighbours each, is within 0.9% from 5 theta
    upward, and 1.3% at 4 theta, 2.3% at 3 theta, and 4.8% at 2 theta. Only z = 4 and spin 1/2 with
    an up or down moment were counted, and the sheet that wraps around is small (its loops of four
    spins are not those of a large sheet), so the range is for what was counted.
    """
    return _mu0 * density * moment_**2 / (_k * (temperature + weiss))


def susceptibility_across_the_axis(density, g, spin, weiss):
    """C / (2 theta): below T_N, a field across the spins turns them and gets the value at T_N.

    In mean field it does not depend on temperature. A field along the spins gets 0 at zero
    temperature, as the two sublattices cannot both gain. A powder has a third along the axis and
    two thirds across it, so at zero temperature it has 2/3 of the value at T_N.
    """
    return _materials.curie_constant(density, g, spin) / (2 * weiss)


# ---------------------------------------------------------------------------------------------
# Free electrons
# ---------------------------------------------------------------------------------------------


def fermi_energy(density):
    """The highest filled energy of electrons with spins in pairs (see `identical_particles`)."""
    return _identical.fermi_energy(density, _electron_mass)


def states_at_fermi_energy(density):
    """The states per volume and energy at the top of the filled ones, both spins: 3 n / (2 E_F)."""
    return 3 * density / (2 * fermi_energy(density))


def pauli_susceptibility(density):
    """mu0 mu_B^2 times the states at the top: only electrons near it can turn (Pauli)."""
    return _mu0 * _mu_b**2 * states_at_fermi_energy(density)


def molar_volume(cell, atoms_in_cell):
    """The volume of a mole of atoms in a crystal whose cell has this edge, as a cube."""
    _counting.no_truth_values(atoms_in_cell=atoms_in_cell)
    return _avogadro * cell**3 / atoms_in_cell


def _degenerate(chi, density, temperature):
    """The electrons are degenerate: kT is at most a hundredth of the Fermi energy."""
    return (
        density > 0 * density
        and temperature > 0 * temperature
        and _k * temperature * 100 <= fermi_energy(density)
    )


@law(
    when=_degenerate,
    source=(
        "Pauli, Z. Phys. 41, 81 (1927), doi:10.1007/BF01391920; Arovas, Thermodynamics and "
        "Statistical Mechanics, §5.8, The Ideal Fermi Gas"
    ),
)
def pauli_paramagnetism(chi, density, temperature):
    """Electrons that do not push each other have chi = mu0 mu_B^2 g(E_F) = 3 mu0 mu_B^2 n / 2 E_F.

    Approximate: to 0.3% for electrons that do not push each other, since the moment is 1.00116
    magnetons, and the warmth of the gas takes away (pi^2 / 12)(kT / E_F)^2, which is under
    0.01% in range. It does not hold for a metal: the electrons help each other to line up, which
    makes the spin of sodium about 1.4 times as strong as this (see the theorems).
    """
    return agrees(chi, pauli_susceptibility(density) * _FREE)


@law(
    when=_degenerate,
    source=(
        "Landau, Z. Phys. 64, 629 (1930), doi:10.1007/BF01397213; Arovas, Thermodynamics and "
        "Statistical Mechanics, §5.8, The Ideal Fermi Gas"
    ),
)
def landau_diamagnetism_of_free_electrons(chi, density, temperature):
    """The orbits of the electrons give -1/3 of the Pauli value (Landau, 1930), for the free mass.

    Approximate: to 0.3%, for electrons with the mass of a free one and no lattice. In a metal the
    mass of the electron in its band changes it by (m / m*)^2, and no table here separates the
    orbits from the ion cores' own diamagnetism. It is not compared with counted levels: at zero
    temperature they oscillate with the field (de Haas and van Alphen) more than the Landau term.
    """
    return agrees(chi, -pauli_susceptibility(density) / 3 * _FREE)


def _split_spheres(density, field):
    """Fill one sphere of waves for each spin, up to E_F + mu_B B and E_F - mu_B B, and count.

    A wave with its moment along the field has the lower energy, so that sphere is the larger. Each
    sphere holds n = (2 m E)^(3/2) / (6 pi^2 hbar^3) electrons. The moment is mu_B times the
    surplus. The energy E_F is of the gas without a field, from `identical_particles`.
    """
    top = fermi_energy(density)
    shift = _mu_b * field

    def held(energy):
        """The electrons of one spin, below this energy."""
        two_m_e = 2 * _electron_mass * energy
        return two_m_e * sqrt(two_m_e) / (6 * pi**2 * _hbar**3)

    return _mu_b * (held(top + shift) - held(top - shift))


def _weak_for_electrons(density, field):
    """The magnetic energy mu_B B is from 1e-5 to 1e-3 of the Fermi energy."""
    if not density > 0 * density:
        return False
    push = abs(_mu_b * field)
    return push * 100000 >= fermi_energy(density) and push * 1000 <= fermi_energy(density)


@reduction(
    of=_split_spheres,
    when=_weak_for_electrons,
    tried=[
        (quantity("2.54e28 m^-3"), quantity("1 T")),
        (quantity("2.54e28 m^-3"), quantity("50 T")),
        (quantity("2.54e28 m^-3"), quantity("-10 T")),
        (quantity("1.32e28 m^-3"), quantity("1 T")),
        (quantity("8.5e28 m^-3"), quantity("100 T")),
    ],
    within=exact("0.001"),
)
def pauli_magnetization(density, field):
    """The magnetic moment per volume of free electrons in a weak field: chi B / mu0 (Pauli).

    Approximate: the split spheres agree to 0.1% in the range. The true gap is far smaller (about
    1e-7 at the strong end, from the next term of the powers of 3/2), but the difference of two
    nearly equal sphere counts loses digits below a hundred-thousandth, so the range stops there
    and `within` holds the loss of digits that is left.
    """
    return pauli_susceptibility(density) * field / _mu0


# ---------------------------------------------------------------------------------------------
# What was measured
# ---------------------------------------------------------------------------------------------

# The moment of Mn2+, five unpaired electrons: spin 5/2.
_MN_SPIN = exact("5/2")


@theorem
def a_sheet_of_unlike_neighbours_orders_where_a_sheet_of_like_ones_does():
    """Turning every spin of one sublattice maps one onto the other: the same count of states.

    The count of the 65,536 states by agreeing pairs is the count by unlike pairs of a sheet that
    wants to line up, so the partition function is the same and Onsager's critical point is the
    Neel point. It is the work of `lined_up_spins`, as for any lattice that splits into two.
    """
    # The count by number of agreeing pairs, over all the total spins.
    by_pairs = [0] * 33
    for (like, _total), count in _SHEET.items():
        by_pairs[like] += count
    return (
        by_pairs == _ising.sheet_counts(4, 4)[::-1]
        and sum(by_pairs) == 2**16
        # The total spin of a state with a spin up for every one down is 0, and the
        # counts are symmetric in it.
        and all(_SHEET.get((like, -s), 0) == count for (like, s), count in _SHEET.items())
    )


@theorem
def mean_field_puts_the_neel_point_far_too_high():
    """For a square sheet, mean field gives theta = T_N = 4 J / k. The sheet has T_N = 0.57 of that.

    Onsager's critical point is 2 J / (k ln(1 + sqrt 2)), and the Curie-Weiss law above it has
    theta = 4 J / k at high temperature, from the first correction of the counting: the ratio of the
    two is 2 ln(1 + sqrt 2) = 1.763. Mean field says 1.
    """
    j = quantity("10 meV")
    exact_neel = _ising.critical_temperature(j)
    mean_field = weiss_scale(j, 4, _half) * 4  # S (S + 1) = 3/4, so the Ising J is 4 J_heisenberg
    # A Heisenberg J of 4 J_ising for a spin 1/2 has z J S (S+1) / 3k = z J_ising / k.
    ratio = mean_field / exact_neel
    return (
        agrees(ratio, 2 * log(1 + sqrt(2)))
        and exact("1.76") < ratio < exact("1.77")
        and mean_field_neel_point(mean_field, j * 4, 4, _half)
        and not mean_field_neel_point(exact_neel, j * 4, 4, _half)
        and not mean_field_neel_point.applies(mean_field, quantity("-1 meV"), 4, _half)
    )


@theorem
def counted_spins_that_prefer_opposite_neighbours_follow_curie_weiss_with_a_plus():
    """At T = 5 theta, C / (T + theta) is 5/6 of Curie's law, and 65,536 counted states agree to 1%.

    The count is the raw physics of the reduction and does not use the formula. The wrong sign of
    theta (a ferromagnet's C / (T - theta)) and Curie's law both fail it.
    """
    n, t, theta = quantity("1e28 m^-3"), quantity("1500 K"), quantity("300 K")
    counted = antiferromagnet_susceptibility.raw(n, _mu_b, t, theta)
    return (
        curie_weiss_antiferromagnet(counted, n, 2, _half, t, theta)
        and not _materials.curie_law(counted, n, 2, _half, quantity("0.1 T"), t)
        and not agrees(counted, _materials.curie_constant(n, 2, _half) / (t - theta) * _MODEL)
        # Near theta the formula and the count part: the range stops at five.
        and antiferromagnet_susceptibility.gap(n, _mu_b, theta * 3, theta) > exact("0.02")
        and not antiferromagnet_susceptibility.applies(n, _mu_b, theta * 3, theta)
        and not curie_weiss_antiferromagnet.applies(counted, n, 2, _half, theta * 3, theta)
    )


@theorem
def below_the_neel_point_a_powder_has_two_thirds_of_its_peak():
    """In mean field the susceptibility peaks at T_N, at C / (2 T_N), and falls to 2/3 of that.

    It is a result of mean field only, and is not compared with counted spins. Above T_N the law
    falls as T grows, and at T_N it is C / (T_N + theta) = C / (2 theta).
    """
    n, theta = quantity("1e28 m^-3"), quantity("100 K")
    peak = _materials.curie_constant(n, 2, _half) / (theta + theta)
    across = susceptibility_across_the_axis(n, 2, _half, theta)
    powder_at_zero = (0 + 2 * across) / 3
    warm = _materials.curie_constant(n, 2, _half) / (theta * 2 + theta)
    return (
        agrees(across, peak)
        and agrees(powder_at_zero, peak * 2 / 3)
        # Above T_N it falls as the sample warms.
        and warm < peak
    )


@theorem
def manganese_oxide_and_fluoride_have_a_larger_theta_than_their_neel_point():
    """The Weiss temperature that a room value needs is 5.2 times T_N for MnO and 1.7 for MnF2.

    The claims are the two that mean field's theta = T_N cannot make: the needed theta is more than
    T_N, and mean field's susceptibility is more than the measured one, each by more than the
    errors of the sources (three standard uncertainties, the library's bound). The numbers below
    are what the arithmetic gave, and are checked to the digits printed here (half a unit of the
    last one) and to the sources' errors, which is no more than a record of them.

    Both have Mn2+, spin 5/2, as `magnetic_materials` finds. The CRC gives 4850 and 10700 millionths
    of a cm^3/mol at room temperature (285 to 300 K), printed to a unit of its last
    digit. The ratios
    are 5.2 (0.25) and 1.7 (0.30). Mean field says theta = T_N, which puts the susceptibility at 2.2
    (0.07) times that measured for MnO and 1.14 (0.06) times for MnF2. The needed theta comes from
    one temperature, and 292 K is under 5 theta, out of the
    range of `curie_weiss_antiferromagnet`: it is the Weiss temperature of this point, which a fit
    to warmer samples would put elsewhere. The Neel points are 118 K (arXiv:1702.03879) and 67.3 K
    (arXiv:1607.07677, read in full; MnF2 by neutron Bragg scattering), measured by neutrons.
    """
    mno = _table("4850(10)e-6", _CRC)
    mnf2 = _table("10700(100)e-6", _CRC)
    t_mno = measured("118(1) K", "mno-neutron-diffraction")
    t_mnf2 = measured("67.3(1) K", "tseng-1607-07677")
    curie = _materials.curie_constant(_avogadro, 2, _MN_SPIN)

    # theta that fits one temperature, and what mean field would have given for
    # the susceptibility.
    needs_mno, needs_mnf2 = curie / mno - _room, curie / mnf2 - _room
    mean_field_mno, mean_field_mnf2 = curie / (_room + t_mno), curie / (_room + t_mnf2)
    return (
        needs_mno > t_mno
        and needs_mnf2 > t_mnf2
        and mean_field_mno > mno
        and mean_field_mnf2 > mnf2
        # The digits printed above.
        and _reads(needs_mno / t_mno, "5.2")
        and _reads(needs_mnf2 / t_mnf2, "1.7")
        and _reads(mean_field_mno / mno, "2.2")
        and _reads(mean_field_mnf2 / mnf2, "1.14")
        # Neither is in the range of the law at room temperature.
        and not curie_weiss_antiferromagnet.applies(mno, _avogadro, 2, _MN_SPIN, _room, t_mno)
        and not curie_weiss_antiferromagnet.applies(mnf2, _avogadro, 2, _MN_SPIN, _room, t_mnf2)
        # The law with theta = T_N does not give either value, and with the theta
        # that fits it does (by construction, so it is not a test).
        and not agrees(mno, curie / (_room + t_mno) * _MODEL)
        and not agrees(mnf2, curie / (_room + t_mnf2) * _MODEL)
    )


@theorem
def a_sheet_of_free_electrons_follows_the_split_spheres():
    """Counting the electrons of each spin, with a sphere of waves for each, gives Pauli's value.

    The sum is of two spheres, at E_F plus and minus mu_B B. It does not use the density of states,
    so it holds the factor 3/2 and the idea that only electrons near the top turn. A field
    of 50 T on sodium is far from the range.
    """
    n = quantity("2.54e28 m^-3")
    field = quantity("10 T")
    # The Fermi energy here is 5/3 of the energy of motion of `electron_gas`.
    gas_energy = _electron_gas.motion(_electron_gas.spacing_in(n)) * _electron_gas.hartree
    counted = _mu0 * pauli_magnetization.raw(n, field) / field
    return (
        agrees(fermi_energy(n), gas_energy * 5 / 3)
        and pauli_paramagnetism(counted, n, quantity("300 K"))
        # The simple guesses fail: all electrons turning as Curie's law (moment mu_B,
        # at 300 K), and half the states at the top.
        and not agrees(counted, _mu0 * n * _mu_b**2 / (_k * quantity("300 K")))
        and not agrees(counted, pauli_susceptibility(n) / 2)
        # A hot gas is out of range, and so is a field that is too strong.
        and not pauli_paramagnetism.applies(counted, n, quantity("40000 K"))
        and not pauli_magnetization.applies(n, quantity("2000 T"))
        and not pauli_magnetization.applies(n, quantity("0.001 T"))
    )


@theorem
def free_electrons_in_sodium_and_potassium_fall_short_of_what_is_measured():
    """The free-electron susceptibility, Pauli plus Landau, is 62% of sodium's, 73% of potassium's.

    The CRC gives +16 and +20.8 millionths of a cm^3/mol at room temperature, printed to a unit of
    its
    last digit. The electrons are those of one per atom, in the cube of 4.225 and 5.225 angstroms
    that the crystal repeats, each cell with two atoms (Barrett, 1956). The measured number holds
    the ion core as well, which is diamagnetic and which no table here separates from the Landau
    term of the electrons, so the sign of the gap is one sum of three things: the electrons help
    each other to line up (up), they have the mass of a band and not of a free electron, and the
    core (down). The spin alone, by resonance (below), has no core in it.

    The claim is that both ratios are below 1 (these are not free-electron gases), by more than the
    errors of the sources, with the crystal's growth from 5 K to room temperature (`_WARM`, under
    5%) counted. The 62% and 73% are what the arithmetic gave, checked to the digits printed here
    and to the errors, which is a record and not a prediction. Sodium's is wide: 62% to 19% either
    way, from the CRC's 16(1) with the library's three-sigma bound.
    """
    na, k = _table("16(1)e-6", _CRC), _table("20.8(1)e-6", _CRC)
    cells = [
        (na, measured("4.225(1)e-10 m", "barrett-1956")),
        (k, measured("5.225(2)e-10 m", "barrett-1956")),
    ]
    ratios = []
    for chi, cell in cells:
        n = _solids.body_centred / cell**3
        # One electron per atom: the electrons are as many as the atoms.
        both = (pauli_susceptibility(n) - pauli_susceptibility(n) / 3) * molar_volume(
            cell, _solids.body_centred
        )
        ratios.append(both * _WARM / chi)
    na_ratio, k_ratio = ratios
    return (
        # Neither agrees: sodium and potassium are not free-electron gases.
        na_ratio < 1
        and k_ratio < 1
        # The digits printed in the docstring.
        and _reads(na_ratio, "0.62")
        and _reads(k_ratio, "0.73")
    )


@theorem
def the_spin_of_the_electrons_of_sodium_is_above_the_free_value():
    """Resonance of the electrons gives 1.12 (5) millionths for sodium, and Pauli 0.66: 1.7 times.

    The claim is that the ratio is more than 1: the free value is excluded by the errors of the
    sources (three standard uncertainties) and by the growth of the crystal from 5 K to 77 K
    (`_COLD`). The ratio is 1.70 (0.23) in that budget, so its lower end, 1.47, is below one and a
    half: the first version of this theorem said "over one and a half" and held it to 1.2 to 2.2,
    limits that were set after the ratio was seen.

    Schumacher and Vehse (1961 conference, printed in J. Phys. Soc. Japan 17, suppl. B-I, 460,
    1962), read in full: 1.12 (5) at 77 K and 1.13 (5) at 20 K, in cgs per volume, so times 4 pi in
    SI. They remeasured the sodium of Schumacher and Slichter (Phys. Rev. 101, 58, 1956), whose
    paper could not be read here (its abstract is behind a paywall), so its value is not used. The
    crystal is that of 5 K (Barrett, 1956); at 77 K it is a few tenths of a percent larger, under
    the error. The error, as the library bounds it (three times the printed one), is 13% on the
    resonance.
    The electrons help each other to line up (exchange), which the gas of `electron_gas` has in
    its exchange term but not here.
    """
    spin = measured("1.12(5)e-6", "schumacher-vehse-1962") * _CGS
    cell = measured("4.225(1)e-10 m", "barrett-1956")
    n = _solids.body_centred / cell**3
    free = pauli_susceptibility(n) * _COLD
    return (
        pauli_paramagnetism(free, n, quantity("77 K"))
        and spin > free
        and _reads(spin / free, "1.7")
    )


@theorem
def free_electrons_have_a_third_as_much_diamagnetism_as_paramagnetism():
    """Landau's value has the opposite sign and a third of Pauli's, so the sum is 2/3 of it."""
    n = quantity("2.54e28 m^-3")
    pauli = pauli_susceptibility(n)
    return (
        landau_diamagnetism_of_free_electrons(-pauli / 3, n, quantity("300 K"))
        and not landau_diamagnetism_of_free_electrons(pauli / 3, n, quantity("300 K"))
        and not landau_diamagnetism_of_free_electrons(-pauli, n, quantity("300 K"))
        and not landau_diamagnetism_of_free_electrons.applies(-pauli / 3, n, quantity("1e5 K"))
        and agrees(pauli + (-pauli / 3), pauli * 2 / 3)
    )


# Spin waves. Mean field lets each spin feel only the average of its neighbours; below T_N the
# spins also tip a little from the axis, and the tips travel through the crystal as waves. For
# the energy J S_i . S_j on each pair of neighbours, with every neighbour of a spin on the other
# sublattice, a small tip is a boson on each sublattice (Holstein and Primakoff). Each wave mixes
# a boson of one sublattice with one of the other, as a condensate pairs atoms of opposite
# momenta (Bogoliubov), and its energy is z J S sqrt(1 - gamma_k^2) (Anderson 1952), where
# gamma_k is the average over the z neighbours of cos(k . d).


def neighbour_average(wavevector, neighbours):
    """gamma_k: the average of cos(k . d) over the vectors d to the `neighbours`, for a
    `wavevector` given as a tuple of the same length as each d, in the same units inverted."""
    terms = [cos(sum(k * d for k, d in zip(wavevector, step, strict=True))) for step in neighbours]
    return sum(terms) / len(terms)


def spin_wave_energy(coupling, neighbours, spin, gamma):
    """The energy of a spin wave with neighbour average `gamma`: z J S sqrt(1 - gamma^2)."""
    return neighbours * coupling * spin * sqrt(1 - gamma**2)


def _small_tips(energy, coupling, neighbours, spin, gamma):
    """The coupling is above zero, the neighbours a whole number from 1 up, the spin 1/2, 1,
    3/2, ..., and the neighbour average from -1 to 1."""
    return (
        coupling > 0 * coupling
        and isinstance(neighbours, int)
        and neighbours >= 1
        and spin >= _half
        and 2 * spin == int(2 * spin)
        and -1 <= gamma <= 1
    )


@law(
    when=_small_tips,
    source=(
        "Anderson, An approximate quantum theory of the antiferromagnetic ground state, Phys. "
        "Rev. 86, 694 (1952), doi:10.1103/PhysRev.86.694; in the form of Igarashi and Nagao, "
        "Phys. Rev. B 72, 014403 (2005), eqs. 2.13 to 2.16, arXiv:cond-mat/0502318"
    ),
)
def linear_spin_waves(energy, coupling, neighbours, spin, gamma):
    """The energy of a spin wave in an antiferromagnet whose every bond joins the two
    sublattices agrees with `spin_wave_energy`, z J S sqrt(1 - gamma_k^2).

    Approximate: it keeps the tips to first order in 1/S, so it is best for large spins and
    for many neighbours. For spin 1/2 the waves of a square sheet are about 18% faster than
    it says (Igarashi and Nagao, table II), and along a chain the true top of the band is pi/2
    times its (des Cloizeaux and Pearson 1962). It leaves out any anisotropy, which opens a
    gap at k = 0.
    """
    return agrees(energy, spin_wave_energy(coupling, neighbours, spin, gamma))


_SQUARE = ((1, 0), (-1, 0), (0, 1), (0, -1))


@theorem
def a_spin_wave_is_a_bogoliubov_pair_of_the_two_sublattices():
    """With z J S (1 - gamma) as the free energy and z J S gamma as the push between the two
    sublattices, the energy is the Bogoliubov form sqrt(e (e + 2 g n)) of a condensate."""
    j, spin = quantity("1 meV"), _half
    pair = use("paired_excitations")
    for gamma in (exact("1/4"), exact("1/2"), exact("9/10")):
        scale = 4 * j * spin
        mixed = pair.excitation_energy(scale * (1 - gamma), scale * gamma)
        if not linear_spin_waves(mixed, j, 4, spin, gamma):
            return False
    return True


@theorem
def the_waves_cost_nothing_at_the_centre_and_at_the_ordering_wavevector():
    """At k = 0 and at k = (pi, pi) on a square sheet, the neighbour average is 1 or -1 and a
    spin wave costs nothing: turning every spin together, or each sublattice against the other,
    is free. At (pi, 0) and at (pi/2, pi/2) it costs the most, z J S = 4 J S."""
    j, spin = quantity("1 meV"), _half

    def energy(kx, ky):
        return spin_wave_energy(j, 4, spin, neighbour_average((kx, ky), _SQUARE))

    top = 4 * j * spin
    zero = 0 * j
    return (
        neighbour_average((0, 0), _SQUARE) == 1
        and agrees(neighbour_average((pi, pi), _SQUARE), -1)
        and agrees(spin_wave_energy(j, 4, spin, 1), zero)
        and agrees(spin_wave_energy(j, 4, spin, -1), zero)
        and agrees(energy(pi, 0), top)
        and agrees(energy(pi / 2, pi / 2), top)
    )


@theorem
def along_a_chain_the_waves_reach_two_thirds_of_the_true_top():
    """For a chain of spins 1/2 the waves are J |sin k| here, with a top of J; the exact
    answer of des Cloizeaux and Pearson is (pi/2) J |sin k|, so the top is 2/pi of the true one,
    0.64."""
    j, spin = quantity("1 meV"), _half
    chain = ((1,), (-1,))
    top = spin_wave_energy(j, 2, spin, neighbour_average((pi / 2,), chain))
    return agrees(top, j) and exact("0.63") < top / (pi / 2 * j) < exact("0.64")


@theorem
def a_neighbour_average_past_one_is_refused():
    """The average of cosines lies from -1 to 1; beyond that there is no wave."""
    law = linear_spin_waves
    j = quantity("1 meV")
    return law.applies(j, j, 4, _half, exact("1/2")) and not law.applies(
        j, j, 4, _half, exact("3/2")
    )


# ---------------------------------------------------------------------------------------------
# Spins coupled through the electrons of a metal (RKKY)
# ---------------------------------------------------------------------------------------------

_contact_unit = quantity("1 J m^3")


def rkky_coupling(contact, wavenumber, distance, mass_=_electron_mass):
    """The energy J(r) of two spins S_a . S_b that the electrons of a metal couple, by RKKY.

    Each spin turns the electrons near it through a contact of strength `contact` (an energy
    times a volume), and the electrons, whose Fermi wavenumber is `wavenumber`, carry the turn
    to the other spin. To second order in the contact, for free electrons of this mass:
    J(r) = contact^2 / (64 pi^3 zeta r^4) (2 k_F r cos 2 k_F r - sin 2 k_F r), with
    zeta = hbar^2 / 2m. Below zero the spins line up, above zero they point opposite ways.
    """
    for name, value, unit in (
        ("wavenumber", wavenumber, quantity("1 m^-1")),
        ("distance", distance, quantity("1 m")),
        ("mass", mass_, quantity("1 kg")),
    ):
        if not value > 0 * unit:
            raise ChemError(f"the {name} must be above zero: it is {value}")
    zeta = _hbar**2 / (2 * mass_)
    x = 2 * wavenumber * distance
    return contact**2 / (64 * pi**3 * zeta * distance**4) * (x * cos(x) - sin(x))


def _two_spins_in_a_metal(energy, contact, wavenumber, distance):
    """The contact is not zero, and the Fermi wavenumber and the distance are above zero."""
    return (
        contact != 0 * _contact_unit
        and wavenumber > 0 * quantity("1 m^-1")
        and distance > 0 * quantity("1 m")
    )


@law(
    when=_two_spins_in_a_metal,
    source=(
        "Ruderman and Kittel, Phys. Rev. 96, 99 (1954), doi:10.1103/PhysRev.96.99; in the form "
        "of Rusin and Zawadzki, Phys. Rev. B 101, 205201 (2020), eq. 4, "
        "doi:10.1103/PhysRevB.101.205201, arXiv:2001.09813"
    ),
)
def rkky_interaction(energy, contact, wavenumber, distance):
    """Two spins in a metal of free electrons couple with the energy of `rkky_coupling`.

    Approximate: the electrons are free, with a round Fermi surface and the mass of an electron,
    at no temperature, and the contact is weak enough for second order. The coupling swings
    between lining up and pointing opposite ways with a period of half the Fermi wavelength,
    pi / k_F, and fades as r^-3. Real metals have Fermi surfaces that are not round, which
    changes the period, and a mean free path cuts the reach.
    """
    return agrees(energy, rkky_coupling(contact, wavenumber, distance))


# A Fermi wavenumber and a contact for the theorems: round figures of the size of those in a
# metal, not the measured values of one.
_K_F, _CONTACT = quantity("1e10 m^-1"), quantity("1e-49 J m^3")


@theorem
def close_spins_line_up_and_turn_opposite_past_four_and_a_half():
    """Near each other the spins line up; past 2 k_F r = 4.4934, where tan x = x, they do not.

    Below that root x cos x - sin x is below zero, as it starts as -x^3 / 3, so the coupling is
    below zero: the spins line up. At 2 k_F r = 4 it is still below zero, and at 5 above.
    """
    at = [exact(x) / (2 * _K_F) for x in ("1/2", "4", "5")]
    close, before, after = (rkky_coupling(_CONTACT, _K_F, r) for r in at)
    return close < 0 * close and before < 0 * before and after > 0 * after


@theorem
def twice_as_far_at_the_same_phase_is_an_eighth():
    """Far away the coupling fades as r^-3: at 2 k_F r = 20 pi and 40 pi, where the sine is 0
    and the cosine 1, the second is an eighth of the first.
    """
    near = 10 * pi / _K_F
    far = 2 * near
    ratio = rkky_coupling(_CONTACT, _K_F, far) / rkky_coupling(_CONTACT, _K_F, near)
    return abs(ratio - exact("1/8")) < exact("1e-9")


@theorem
def the_coupling_needs_a_contact_and_a_place():
    """No contact couples nothing and is refused, and so are spins on the same spot."""
    r = 1 / _K_F
    energy = rkky_coupling(_CONTACT, _K_F, r)
    return (
        rkky_interaction(energy, _CONTACT, _K_F, r)
        and rkky_interaction(energy, -_CONTACT, _K_F, r)
        and not rkky_interaction(-energy, _CONTACT, _K_F, r)
        and not rkky_interaction.applies(energy, 0 * _CONTACT, _K_F, r)
        and not rkky_interaction.applies(energy, _CONTACT, _K_F, 0 * r)
    )
