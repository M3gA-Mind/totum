"""One force behind electricity and the weak force, and where masses come from.

At high energy there are two forces with four carriers. A field that fills all of space, the
Higgs field, stops three of them and lets one mixture through, which is light. The same field
gives mass to every quark and charged lepton. (Glashow, Weinberg, and Salam.)
"""

use("sources")

_calculus = use("calculus")
_constants = use("constants")
_counting = use("counting")
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck
_m = use("matrices")
_particles = use("particles")
_electric = use("quantum_electrodynamics")
_strong = use("strong_force")
_weak = use("weak_force")

# Spins come in halves, and quark charges in thirds of the elementary charge.
_half, _third = exact("1/2"), exact("1/3")


def energy(particle):
    """The rest energy of a particle."""
    return particle.mass * _c**2


# The rest energies of the W, Z, and Higgs
# bosons, from their masses in `particles`.
_w, _z, _higgs = (energy(p) for p in (_particles.w_boson, _particles.z_boson, _particles.higgs))

# From the strength of the weak force at low energy: v^2 = 1 / (sqrt(2) G).
field_strength = sqrt(1 / (sqrt(2) * _weak.fermi_constant))
"""How strong the Higgs field is everywhere: 246 GeV."""

mixing = measured("0.23122(6)", "pdg-2025")
"""The share of the hidden carrier in light, sin^2 of the mixing angle, at the Z boson."""


def carrier_masses(weak_pull, hidden_pull, strength):
    """The squared masses of the two neutral carriers as a matrix, from how the field pulls."""
    # The field gives the carrier of the weak force
    # and the hidden carrier masses that mix them.
    g, h = weak_pull * amplitude(1), hidden_pull * amplitude(1)
    return _m.Matrix([[g * g, -g * h], [-g * h, h * h]]) * (strength**2 / 4)


def height(push, stiffness, first, second):
    """The energy of the Higgs field, for two of its four parts. It is lowest off the middle."""
    # A push down near the middle and a stiffness
    # that wins far out make a valley in a ring.
    size = first**2 + second**2
    return -push * size / 2 + stiffness * size**2 / 4


def family():
    """Every left-handed particle in one family: name, weak spin, hidden charge, and copies.

    Right-handed particles are listed as their left-handed antiparticles.
    """
    return (
        # Quarks come in three colors, so each counts three times.
        ("up", _half, exact("1/6"), 3),
        ("down", -_half, exact("1/6"), 3),
        ("neutrino", _half, -_half, 1),
        ("electron", -_half, -_half, 1),
        ("anti-up", exact(0), exact("-2/3"), 3),
        ("anti-down", exact(0), _third, 3),
        ("positron", exact(0), exact(1), 1),
    )


def z_rate(spin, charge_, colors=1):
    """The width of the Z boson for one kind of pair.

    It answers to the weak spin of left-handed particles, less a part that goes with charge.
    Quarks get a little more, from the strong force.
    """
    _counting.no_truth_values(charge_=charge_, colors=colors)
    # The left-handed part feels the weak spin less the share
    # that goes with charge, and the right-handed part only
    # that share. The strong force adds a little for quarks.
    push = (spin - 2 * charge_ * mixing) ** 2 + spin**2
    strong = 1 + _strong.strength_at_z / pi if colors > 1 else 1
    return colors * _weak.fermi_constant * _z**3 / (6 * sqrt(2) * pi) * push * strong


def w_rate():
    """The width of the W boson: three pairs of leptons, and two of quarks in three colors."""
    # The width for each pair. Quarks come in three
    # colors, and the strong force adds a little.
    one = _weak.fermi_constant * _w**3 / (6 * sqrt(2) * pi)
    return one * (3 + 6 * (1 + _strong.strength_at_z / pi))


def grip(particle):
    """How firmly the Higgs field holds a particle. Its mass is this times 174 GeV."""
    return sqrt(2) * energy(particle) / field_strength


@law(
    always=(
        "Weak hypercharge is defined so that electric charge is weak spin plus hidden charge, for "
        "every particle of the standard model."
    ),
    source=(
        "PDG 2025, Electroweak Model and Constraints on New Physics, the "
        "Gell-Mann-Nishijima relation Q = T3 + Y/2, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-standard-model.pdf"
    ),
)
def charge_is_a_mixture(charge_, spin, hidden):
    """Electric charge is weak spin plus hidden charge, for every particle."""
    _counting.no_truth_values(charge_=charge_)
    return charge_ == spin + hidden


_light_mass_divisor = 25


def _light_fermions(width, spin, charge_, colors, mass_):
    """The fermion mass is nonnegative and at most one twenty-fifth of the Z mass."""
    return quantity("0 kg") <= mass_ <= _particles.z_boson.mass / _light_mass_divisor


@law(
    when=_light_fermions,
    source=(
        "PDG 2025, Electroweak Model and Constraints on New Physics, partial widths of "
        "weak gauge bosons, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-standard-model.pdf"
    ),
)
def z_boson_pairs(width, spin, charge_, colors, mass_):
    """Compare the width for a fermion pair with the light-fermion prediction, to 2%.

    Give the mass of one fermion as a mass quantity. At up to 1/25 of the Z mass,
    the tree-level mass correction is below 1% for any vector and axial couplings.
    The comparison also includes the effects of radiative corrections on the given width.
    """
    return abs(width / z_rate(spin, charge_, colors) - 1) < exact("0.02")


@theorem
def the_field_fills_space_with_246_gigaelectronvolts():
    """It follows from how long a muon lives."""
    return quantity("246.21 GeV") < field_strength < quantity("246.23 GeV")


@theorem
def one_carrier_stays_without_mass():
    """The photon: for any two pulls, here 3 and 4, a mixture of the carriers is not held back.

    The other mixture, the Z, gets the mass that the two pulls give together.
    """
    masses = carrier_masses(exact(3), exact(4), exact(2))
    light = _m.column(amplitude(4), amplitude(3)) / 5
    heavy = _m.column(amplitude(3), amplitude(-4)) / 5
    return _m.is_eigenstate(masses, light, 0) and _m.is_eigenstate(masses, heavy, 25)


@theorem
def the_w_is_lighter_than_the_z_by_the_mixing_angle():
    """(W / Z)^2 = 1 - sin^2. It holds to 1%, and heavy top quarks explain most of the rest."""
    square = (_w / _z) ** 2
    plain = 1 - mixing
    heavy = 3 * _weak.fermi_constant * energy(_particles.top) ** 2 / (8 * sqrt(2) * pi**2)
    return (
        exact("0.009") < heavy < exact("0.0097")
        and square / plain - 1 > exact("0.005")
        and abs(square / (plain * (1 + heavy)) - 1) < exact("0.003")
    )


@theorem
def the_mass_of_the_w_follows_from_three_numbers():
    """The strength of light, the life of the muon, and the mass of the Z give 80.4 GeV.

    The strength of light is taken at the energy of the Z. Without that and the top quark, the
    answer would be 80.9.
    """

    def found(strength, heavy):
        """The W mass from the strength of light,
        the muon, the Z, and the top's share `heavy`.
        """
        square = pi * strength / (sqrt(2) * _weak.fermi_constant)
        z = _z**2 * (1 + heavy)
        return sqrt(z / 2 * (1 + sqrt(1 - 4 * square / z)))

    heavy = 3 * _weak.fermi_constant * energy(_particles.top) ** 2 / (8 * sqrt(2) * pi**2)
    best = found(_electric.strength_at(_z), heavy)
    return abs(best / _w - 1) < exact("0.003") and quantity("80.8 GeV") < found(
        _constants.fine_structure, 0
    ) < quantity("81.0 GeV")


@theorem
def charges_follow_from_spin_and_hidden_charge():
    """Each particle's charge is its weak spin plus
    its hidden charge, in every row of a family.
    """
    p = _particles
    charges = {
        "up": p.up.charge,
        "down": p.down.charge,
        "neutrino": p.electron_neutrino.charge,
        "electron": p.electron.charge,
        "anti-up": -p.up.charge,
        "anti-down": -p.down.charge,
        "positron": -p.electron.charge,
    }
    return all(charge_is_a_mixture(charges[name], t, y) for name, t, y, _ in family())


@theorem
def quarks_and_leptons_need_each_other():
    """Four sums must vanish, or the theory would contradict itself. Neither kind does it alone.

    This is also why an atom has exactly no charge: the proton and the electron must match.
    """

    def sums(members):
        """The four sums: over all, of cubes, over
        those with weak spin, and over quarks.
        """
        return (
            sum(n * y for _, _, y, n in members),
            sum(n * y**3 for _, _, y, n in members),
            sum(n * y for _, t, y, n in members if t != 0),
            sum(y for _, _, y, n in members if n == 3),
        )

    leptons = [x for x in family() if x[3] == 1]
    return sums(family()) == (0, 0, 0, 0) and sums(leptons)[1] != 0


@theorem
def the_z_counts_three_families():
    """Pairs of neutrinos leave no trace, and they take 499.3 MeV of the width of the Z.

    Each kind takes 166, so there are three kinds of light neutrinos, and not four.
    """
    # The part of the Z's width that leaves
    # no trace, from the Particle Data Group.
    unseen = measured("499.3(15) MeV", "pdg-2025")
    kinds = unseen / z_rate(_half, exact(0))

    # Three kinds, and the measured width of the Z
    # into a charged lepton and its antiparticle.
    return abs(kinds - 3) < exact("0.05") and z_boson_pairs(
        measured("83.984(86) MeV", "pdg-2025"), -_half, -1, 1, _particles.electron.mass
    )


@theorem
def the_light_mass_range_keeps_the_tree_level_correction_below_one_percent():
    """The pure axial width gives the largest suppression at a given mass."""
    # Baur et al., hep-ph/0108274, Eq. (A2): for r = (m/M_Z)^2 the two factors
    # are sqrt(1 - 4r) times (1 + 2r) or (1 - 4r). The vector factor is at
    # least the axial factor and at most 1 (its square is 1 - 12r^2 - 16r^3).
    # The axial factor decreases with r, and the full factor is a weighted mean.
    r = exact(1) / _light_mass_divisor**2
    # These exact masses bracket the cutoff even with the Z mass uncertainty.
    inside, outside = (
        quantity(energy_) / _c**2 / _light_mass_divisor for energy_ in ("91 GeV", "92 GeV")
    )
    case = (quantity("84 MeV"), -_half, -1, 1)
    return (
        (1 - 4 * r) ** 3 > exact("0.99") ** 2
        and z_boson_pairs.applies(*case, quantity("0 kg"))
        and z_boson_pairs.applies(*case, inside)
        and not z_boson_pairs.applies(*case, outside)
        and not z_boson_pairs.applies(*case, _particles.top.mass)
        and not z_boson_pairs.applies(*case, -inside)
    )


@theorem
def the_widths_of_both_carriers_add_up():
    """Z: 2.4955 GeV measured. W: 2.14, where the best theory says 2.09."""
    # The Z is too light for top quarks, so it makes pairs of two
    # kinds of up quark, three of down, and three families of leptons.
    ups, downs = z_rate(_half, 2 * _third, 3), z_rate(-_half, -_third, 3)
    leptons = z_rate(-_half, -1) + z_rate(_half, 0)
    whole = 2 * ups + 3 * downs + 3 * leptons
    z, w = _particles.z_boson, _particles.w_boson
    return (
        abs(whole / (_hbar / z.lifetime) - 1) < exact("0.02")
        and quantity("2.07 GeV") < w_rate() < quantity("2.11 GeV")
        and agrees(w_rate(), _hbar / w.lifetime)
    )


@theorem
def the_higgs_particle_is_a_ripple_across_the_valley():
    """At the bottom the energy is level. Along the valley it costs nothing to move.

    Across it, the curve gives the squared mass of the Higgs, 2 x stiffness x v^2. The three
    level directions are what the W and Z took up to become heavy.
    """
    # Simple numbers for the shape of the valley,
    # and derivatives of the energy at its bottom.
    push, stiffness = exact(2), exact("1/2")
    bottom = exact(2)  # Where push = stiffness x size^2.
    a, b = _calculus.variables(bottom, exact(0), order=2)
    shape = height(push, stiffness, a, b)
    slope, across, along = (_calculus.derivative(shape, *by).value for by in ((0,), (0, 0), (1, 1)))
    middle = height(push, stiffness, exact(0), exact(0))
    return (
        slope == 0
        and along == 0
        and across == 2 * stiffness * bottom**2
        and height(push, stiffness, bottom, exact(0)) < middle
    )


@theorem
def the_higgs_mass_fixes_the_shape_of_the_valley():
    """The stiffness is 0.129. Theory alone does not give this number."""
    # The curve across the valley is the Higgs
    # mass squared, 2 x stiffness x v^2.
    stiffness = _higgs**2 / (2 * field_strength**2)
    return exact("0.128") < stiffness < exact("0.131")


@theorem
def the_top_quark_is_held_with_full_strength():
    """The electron is held 340 thousand times more weakly, and nobody knows why."""
    # The top quark's grip is very nearly 1; the electron's is very nearly 0.
    top, electron = grip(_particles.top), grip(_particles.electron)
    return exact("0.98") < top < exact("1.00") and 330000 < top / electron < 345000


@theorem
def most_mass_does_not_come_from_the_higgs_field():
    """It makes the quarks of a proton weigh 1% of it. The strong force makes the rest."""
    proton = _particles.proton
    return sum(q.mass for q in proton.quarks) / proton.mass < exact("0.02")
