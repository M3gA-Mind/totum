"""The force that holds quarks together (quantum chromodynamics).

Quarks carry one of three colors, and gluons change them. The rules are those of the rotations
of three complex numbers, called SU(3), and everything about color follows from eight matrices.
Because gluons carry color themselves, the force grows weaker up close and never lets a quark
go free.
"""

use("sources")

_constants = use("constants")
_counting = use("counting")
_alpha = _constants.fine_structure
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck
_hadrons = use("hadrons")
_m = use("matrices")
_moments = use("magnetic_moments")
_momentum = use("angular_momentum")
_particles = use("particles")

# A gigaelectronvolt, about the rest energy
# of a proton, and i, the square root of -1.
_GEV = quantity("1 GeV")
_half = exact("1/2")
_i = amplitude(0, 1)

# Every quark comes in three colors, often called red, green, and blue.
COLORS = 3

# The strength of the force at the mass of the Z boson.
strength_at_z = measured("0.1180(9)", "pdg-2025")

# The rest energy of the Z boson, where that strength was measured.
z_energy = _particles.z_boson.mass * _c**2

# How strongly a pion answers to the weak force (Flavour Lattice Averaging Group 2021), in the
# convention where it is 92 MeV.
pion_constant = measured("130.2(8) MeV", "flag-2021") / sqrt(2)


def _pair(a, b, value):
    """A matrix that links two colors."""
    rows = [[amplitude(0)] * 3 for _ in range(3)]

    # The matrix must equal its own conjugate
    # transpose, so the mirror entry is the conjugate.
    rows[a][b], rows[b][a] = value, value.conjugate
    return _m.Matrix(rows)


# One, as an amplitude, for the entries of the matrices.
_one = amplitude(1)

# The eight matrices of Gell-Mann, halved. Each is a way for a gluon to change color.
generators = tuple(
    matrix / 2
    for matrix in (
        _pair(0, 1, _one),
        _pair(0, 1, -_i),
        _m.diagonal(_one, -_one, 0 * _one),
        _pair(0, 2, _one),
        _pair(0, 2, -_i),
        _pair(1, 2, _one),
        _pair(1, 2, -_i),
        _m.diagonal(_one, _one, -2 * _one) / sqrt(3),
    )
)


def color_pull(charge_whole, charge_a, charge_b):
    """How two colors pull on each other, from the squared charge of each and of the whole.

    Negative means that they attract. It stands where the product of charges does in
    electricity.
    """
    return (charge_whole - charge_a - charge_b) / 2


QUARK_CHARGE, GLUON_CHARGE = exact("4/3"), exact(3)
"""The squared color charge of a quark and of a gluon."""


def slope_terms(flavors):
    """How fast the strength changes with energy: the one-loop and the two-loop terms.

    The 33 comes from gluons, and wins as long as there are at most 16 kinds of quark.
    """
    _counting.no_truth_values(flavors=flavors)
    # Gluons make the force weaker up close, and
    # quarks make it stronger, as in electricity.
    return (33 - 2 * flavors) / (12 * pi), (153 - 19 * flavors) / (24 * pi**2)


def strength(energy, start=strength_at_z, at=z_energy, flavors=5):
    """The strength at another energy, with this many kinds of quark light enough to matter.

    This solves ds / d(ln E^2) = -b0 s^2 - b1 s^3 by halving a range that holds the answer. The
    range is from 0.01 to 1.5, and a strength outside it is refused with a ChemError, since the
    bound on the answer needs the true value to lie inside. The error includes what halving
    leaves out.
    """
    _counting.no_truth_values(flavors=flavors)
    # With both terms there is no formula for
    # the strength itself, only for a "clock" of it.
    first, second = slope_terms(flavors)
    ratio = second / first

    def clock(s):
        """The reading of the clock for the strength s."""
        # Along the solution this grows by b0 for each unit of ln E^2.
        return 1 / s + ratio * log(ratio * s / (1 + ratio * s))

    def solve(begin, span):
        """The strength after `span` units of ln
        E^2 from `begin`, with a bound on its error.
        """
        target = clock(begin) + first * span
        low, high = exact("0.01"), exact("1.5")

        # Refuse a target that the range cannot
        # hold, then halve the range 24 times.
        if not clock(high) < target:
            raise ChemError("the force is too strong here for this method")
        if not clock(low) > target:
            raise ChemError("the force is too weak here for this method: it is below 0.01")
        for _ in range(24):
            middle = (low + high) / 2
            found = clock(middle)
            if found.value > target.value:
                low = middle
            else:
                high = middle

        # The clock falls from above the target at `low` to below it at `high`, so the answer
        # lies in between, and so does `middle`, which is one of the two. Between them the
        # clock has the slope -1 / (s^2 (1 + r s)), by the derivative of each term. Its size is
        # at least 1 / (high^2 (1 + max(r, 0) high)), so the distance from `middle` to the
        # answer is at most the miss of the clock times that factor.
        steepest = high**2 * (1 + max(ratio.most, exact(0)) * high)
        miss = abs(clock(middle) - target).most * steepest
        return middle * Quantity.bounded(exact(1), (0,) * 7, miss / middle)

    # How far the energy is from the start, in units of ln E^2.
    span = log(energy / at) * 2

    # The errors of the start and of the energy are followed separately, from each end.
    lowest = solve(start.least, span)
    highest = solve(start.most, span)
    middle, reach = (lowest.least + highest.most) / 2, (highest.most - lowest.least) / 2
    return Quantity.bounded(middle, (0,) * 7, reach)


def _many(ratio, energy, flavors):
    """The energy is between 5 and 40 GeV, well below the Z boson, so that only photons matter."""
    return 5 * _GEV < energy < 40 * _GEV


@law(
    when=_many,
    source=(
        "PDG 2025, Quantum Chromodynamics, R_EW = N_c sum e_q^2, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-qcd.pdf"
    ),
)
def quarks_come_in_three_colors(ratio, energy, flavors):
    """Electrons and positrons make quarks more often than muons by the sum of 3 charge^2.

    The strong force adds a little. Approximate: to 4%, away from particles that pairs of heavy
    quarks form.
    """
    # Each quark comes in three colors, and pairs
    # of each are made in proportion to charge^2.
    squares = sum(q.charge**2 for q in flavors)
    expected = COLORS * squares * (1 + strength(energy) / pi)
    return abs(ratio - expected) < expected * exact("0.04")


def confining_energy(distance, pull, tension):
    """The energy between a heavy quark and its antiquark (the Cornell potential).

    Up close it looks like electricity. Further out it grows with distance without end, like a
    stretched string, so it is cheaper to make a new pair than to pull the two apart.
    """
    return -QUARK_CHARGE * pull * _hbar * _c / distance + tension * distance


def neutral_pion_width(colors=COLORS):
    """How fast a neutral pion turns into two photons. It goes as the number of colors squared."""
    _counting.no_truth_values(colors=colors)
    energy = _particles.neutral_pion.mass * _c**2

    # The pion's rest energy. Both photons come
    # from a loop of quarks of every color.
    return _alpha**2 * energy**3 / (64 * pi**3 * pion_constant**2) * exact(colors**2) / 9


def nucleon_moment(pair_charge, odd_charge):
    """The magnetic moment of three quarks at rest, two of them alike, in quark units.

    The two alike must have spins that add up to 1, and that 1 joins the spin of the third to
    make 1/2. Each quark pulls in proportion to its charge.
    """
    one = exact(1)
    total = exact(0)

    # Add up the two ways the spins can combine, each weighted by its chance.
    for m_pair, m_odd in ((one, -_half), (exact(0), _half)):
        chance = _momentum.coupling(one, m_pair, _half, m_odd, _half, _half) ** 2
        total = total + chance * 2 * (pair_charge * m_pair + odd_charge * m_odd)
    return total


@theorem
def the_eight_matrices_are_the_whole_group():
    """Each is an observable with no trace, and they are independent of one another."""
    return all(_m.observable(t) and agrees(t.trace.re, 0) for t in generators) and all(
        agrees((a @ b).trace.re, _half if j == k else 0)
        for j, a in enumerate(generators)
        for k, b in enumerate(generators)
    )


@theorem
def gluons_do_not_commute():
    """So gluons act on each other, as photons never do. [t1, t2] = i t3 is one such rule."""
    t = generators
    return _m.same(_m.commutator(t[0], t[1]), t[2] * _i) and not _m.same(
        _m.commutator(t[3], t[4]), t[0] * 0
    )


@theorem
def a_quark_has_a_color_charge_of_four_thirds():
    """The squares of the eight matrices add up to 4/3 times one."""
    # Every quark color has the same charge, so the sum is a multiple of one.
    squares = [t @ t for t in generators]
    total = squares[0]
    for s in squares[1:]:
        total = total + s
    return _m.same(total, _m.identity(3) * QUARK_CHARGE)


@theorem
def a_gluon_has_a_color_charge_of_three():
    """For any two gluons, the sum over the others of the squared structure constants is 3."""
    t = generators

    def structure(a, b, c):
        """The structure constant f_abc: how much
        of gluon c two gluons a and b make together.
        """
        # From [t_a, t_b] = i f t_c, and the trace of t_c squared, which is 1/2.
        return (_m.commutator(t[a], t[b]) @ t[c]).trace.im * 2

    total = sum(structure(0, b, c) ** 2 for b in range(8) for c in range(8))
    return agrees(total, GLUON_CHARGE)


@theorem
def quarks_attract_only_if_the_whole_has_no_color():
    """A quark and an antiquark attract with 4/3 as a colorless pair, and repel as an octet.

    Three quarks attract in pairs, half as strongly, and the three colors then cancel.
    """
    q = QUARK_CHARGE
    return (
        color_pull(0, q, q) == exact("-4/3")
        and color_pull(GLUON_CHARGE, q, q) == exact("1/6")
        and color_pull(q, q, q) == exact("-2/3")
    )


@theorem
def the_force_fades_at_high_energy():
    """Gross, Wilczek, and Politzer, 1973. With 17 kinds of quark it would grow instead."""
    # The strength at 10 GeV and at 1000 GeV.
    strong, weak = strength(10 * _GEV), strength(1000 * _GEV)
    return (
        exact("0.17") < strong < exact("0.19")
        and exact("0.08") < weak < exact("0.09")
        and slope_terms(16)[0] > 0
        and slope_terms(17)[0] < 0
    )


@theorem
def electricity_fades_the_other_way():
    """Photons carry no charge, so only the pairs are left, which hide the charge from afar."""
    electric = use("quantum_electrodynamics")
    return electric.strength_at(z_energy) > _alpha and strength(1000 * _GEV) < strength_at_z


@theorem
def collisions_count_the_colors():
    """Without color the sums would be 10/9 and 11/9, a third of what is seen.

    CLEO found 3.56 at 10.52 GeV, below the bottom quark (PRD 57, 1350, 1998), and MAC found
    3.96 at 29 GeV, above it (PRD 31, 1537, 1985).
    """
    p = _particles

    # The quarks light enough to be made below the bottom quark, and above it.
    four = (p.up, p.down, p.strange, p.charm)
    five = (*four, p.bottom)
    return (
        sum(q.charge**2 for q in five) == exact("11/9")
        and quarks_come_in_three_colors(exact("3.56"), exact("10.52") * _GEV, four)
        and quarks_come_in_three_colors(exact("3.96"), 29 * _GEV, five)
        and not quarks_come_in_three_colors(exact("1.3"), 29 * _GEV, five)
    )


@theorem
def at_the_z_boson_the_count_of_colors_is_outside_the_rule():
    """At 2 GeV and at 91 GeV the rule does not
    apply: too near the resonances, or the Z boson.
    """
    quarks = (_particles.up, _particles.down)
    return not any(quarks_come_in_three_colors.applies(1, x * _GEV, quarks) for x in (2, 91))


@theorem
def the_neutral_pion_counts_the_colors_too():
    """Measured: 7.81 eV. With one color it would be 0.86 eV."""
    seen = _particles.neutral_pion

    # The width, worked out with three colors,
    # and the lifetime that follows from it.
    found = neutral_pion_width()
    life = _hbar / found
    return (
        abs(found - quantity("7.8 eV")) < quantity("0.5 eV")
        and (neutral_pion_width(1) < quantity("1 eV"))
        and abs(life / seen.lifetime - 1) < exact("0.15")
    )


@theorem
def quark_spins_explain_the_magnets_of_the_nucleons():
    """The neutron's moment should be -2/3 of the proton's. Measured: -0.685."""
    p = _particles

    # A proton is two up quarks and a down. A
    # neutron is two down quarks and an up.
    proton = nucleon_moment(p.up.charge, p.down.charge)
    neutron = nucleon_moment(p.down.charge, p.up.charge)
    seen = _moments.neutron_g / _moments.proton_g
    return agrees(neutron / proton, exact("-2/3")) and exact("-0.686") < seen < exact("-0.684")


@theorem
def pulling_quarks_apart_never_gets_easier():
    """With a tension of 0.9 GeV for each femtometre, it is a pull of 14 tonnes."""
    # The pull of the string between the quarks,
    # and a strength of 0.4 for the part up close.
    tension = quantity("0.9 GeV") / quantity("1 fm")
    near, mid, far = (
        confining_energy(quantity(d), exact("0.4"), tension) for d in ("0.1 fm", "1 fm", "2 fm")
    )

    # The weight of a tonne at the surface of the Earth.
    tonne = quantity("1000 kg") * _constants.standard_gravity
    return near < 0 * _GEV < mid < far and 14 < tension / tonne < 15


@theorem
def most_of_the_mass_around_us_is_the_energy_of_this_force():
    """The quarks in a proton weigh 9 MeV, and the proton 938."""
    proton = _hadrons.hadron(2212)
    quarks = sum(q.mass for q in proton.quarks)
    return quarks / proton.mass < exact("0.02")
