"""The force that changes one kind of particle into another.

It turns quarks and leptons into their partners, and it acts only on left-handed particles, so
its mirror image does not happen in nature. At low energy it is a contact between four
particles with one strength, the Fermi constant. `electroweak` says what lies behind it.
"""

use("sources")

_beta = use("beta_spectrum")
_constants = use("constants")
_alpha = _constants.fine_structure
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck
_dirac = use("dirac")
_m = use("matrices")
_particles = use("particles")
_half = exact("1/2")

# The strength of the weak force at low energy,
# the same one that `beta_spectrum` uses.
fermi_constant = _beta.fermi_constant

# How quarks mix: three angles, as sines, and one angle that tells matter from antimatter.
_S12, _S13, _S23 = (
    measured("0.22501(68)", "pdg-2025"),
    measured("0.003732(90)", "pdg-2025"),
    measured("0.04183(79)", "pdg-2025"),
)

# The phase, in radians: without it, matter
# and antimatter would behave the same.
_PHASE = measured("1.147(26)", "pdg-2025")


def mixing_matrix(s12, s13, s23, delta):
    """Three kinds mixed into three others, from three sines and a phase.

    It is three turns in a row, with the phase in the middle one. Quarks and neutrinos both
    mix in this way.
    """
    # The cosine of each angle, from its sine.
    c12, c13, c23 = (sqrt(1 - s**2) for s in (s12, s13, s23))
    one, zero = amplitude(1), amplitude(0)
    first = _m.Matrix(
        [[one, zero, zero], [zero, one * c23, one * s23], [zero, -one * s23, one * c23]]
    )
    middle = _m.Matrix(
        [
            [one * c13, zero, phase(-delta) * s13],
            [zero, one, zero],
            [-phase(delta) * s13, zero, one * c13],
        ]
    )
    last = _m.Matrix(
        [[one * c12, one * s12, zero], [-one * s12, one * c12, zero], [zero, zero, one]]
    )
    return first @ middle @ last


quark_mixing = mixing_matrix(_S12, _S13, _S23, _PHASE)
"""Rows are up, charm, and top. Columns are down, strange, and bottom."""


def matter_bias(matrix):
    """One number for how differently matter and antimatter behave (Jarlskog).

    It is zero if every phase could be removed, and the same whichever corner it is read from.
    """
    v = matrix.rows

    # The imaginary part of a product of four
    # entries, which no choice of phases can change.
    return (v[0][1] * v[1][2] * v[0][2].conjugate * v[1][1].conjugate).im


def spread(ratio):
    """What the mass of the charged product costs a decay: 1 if it has none."""
    # A heavier product leaves less energy
    # to share, so fewer decays go this way.
    x = ratio**2
    return 1 - 8 * x + 8 * x**3 - x**4 - 12 * x**2 * log(x)


def lepton_rate(parent, child):
    """How often a charged lepton turns into a lighter one and two neutrinos.

    This is the golden rule with the Fermi constant, and the first correction from photons.
    """
    energy = parent.mass * _c**2

    # The rate grows as the fifth power of the rest energy, then
    # the product's mass and the photons take a little off.
    photons = 1 + _alpha / (2 * pi) * (exact("25/4") - pi**2)
    plain = fermi_constant**2 * energy**5 / (192 * pi**3) / _hbar
    return plain * spread(child.mass / parent.mass) * photons


def _a_lepton_that_decays(lifetime, parent, child, share):
    """The lifetime is above zero, the child is lighter than the parent, and the share is above 0
    and at most 1.
    """
    return lifetime > 0 * lifetime and child.mass < parent.mass and 0 < share <= 1


@law(
    when=_a_lepton_that_decays,
    source=(
        "PDG 2025, Electroweak Model and Constraints on New Physics, Eq. (10.22), the "
        "muon lifetime, https://pdg.lbl.gov/2025/reviews/rpp2025-rev-standard-model.pdf"
    ),
)
def lepton_lifetime(lifetime, parent, child, share):
    """The rate grows as the fifth power of the mass, for every lepton alike.

    `share` is the part of all decays that go this way. Approximate: to a part in 1000.
    """
    expected = share / lepton_rate(parent, child)
    return abs(lifetime / expected - 1) < exact("0.02")


def pion_ratio():
    """How rarely a pion makes an electron instead of a muon.

    The pion has no spin, so the lepton must come out with the handedness that the weak force
    dislikes. It can only do so because it has mass, and the electron has very little. The last
    factor is what photons change (Marciano and Sirlin, 1993).
    """
    pion, muon, electron = (
        x.mass for x in (_particles.charged_pion, _particles.muon, _particles.electron)
    )

    # The lighter electron has more room, but
    # its tiny mass squared costs far more.
    room = (pion**2 - electron**2) / (pion**2 - muon**2)
    return (electron / muon) ** 2 * room**2 * (1 - exact("0.0374"))


# These pick out the left-handed and right-handed halves of an electron's
# state. The weak force acts only on the left-handed half.
left = (_m.identity(4) * amplitude(1) - _dirac.chirality) / 2
right = (_m.identity(4) * amplitude(1) + _dirac.chirality) / 2


def swings(heavier, time, lifetime):
    """The chance that a neutral meson is found as its own antiparticle, among those left.

    `heavier` is the energy between its two mixtures of definite mass.
    """
    # It swings between the two as the two mixtures
    # drift out of step, and decays meanwhile.
    return exp(-time / lifetime) * sin(heavier * time / (2 * _hbar)) ** 2


@theorem
def the_muon_lives_2_197_microseconds():
    """The measured life is 2.1969811 us. This is where the Fermi constant is read off."""
    muon = _particles.muon

    # The muon nearly always decays into an electron and two neutrinos.
    found = 1 / lepton_rate(muon, _particles.electron)
    return abs(found - quantity("2.19698 us")) < quantity("0.00003 us") and abs(
        muon.lifetime / found - 1
    ) < exact("2e-5")


@theorem
def a_lepton_decays_into_a_lighter_one_by_a_share_of_its_decays():
    """A decay into a heavier lepton, or by none or all more than all of the decays, is refused."""
    tau, muon = _particles.tau, _particles.muon
    case = tau.lifetime, tau, muon
    return lepton_lifetime.applies(*case, exact("0.17")) and not any(
        lepton_lifetime.applies(*other)
        for other in (
            (muon.lifetime, muon, tau, exact("0.17")),
            (*case, exact(0)),
            (*case, exact("1.5")),
        )
    )


@theorem
def the_tau_obeys_the_same_strength():
    """It is 17 times heavier than the muon and lives 7.6 million times shorter.

    17.85% of tau leptons turn into an electron, and 17.37% into a muon.
    """
    tau = _particles.tau

    # The share of tau leptons that turn into each
    # lighter lepton, from the Particle Data Group.
    shares = (
        (_particles.electron, measured("0.1785(4)", "pdg-2025")),
        (_particles.muon, measured("0.1737(4)", "pdg-2025")),
    )
    return all(lepton_lifetime(tau.lifetime, tau, child, share) for child, share in shares)


@theorem
def a_pion_almost_never_makes_an_electron():
    """One in 8100, though an electron leaves far more energy to spare."""
    # The measured share of pion decays that
    # give an electron rather than a muon.
    seen = measured("1.2327(23)e-4", "pdg-2025")
    return abs(pion_ratio() / seen - 1) < exact("0.01")


@theorem
def the_weak_force_is_not_its_own_mirror_image():
    """The two halves split every state, and a mirror, which is gamma_0, swaps them."""
    # Each half is a projection: applying it twice changes
    # nothing more, and the two halves have nothing in common.
    nothing = left * 0
    mirror = _dirac.gamma[0]
    return (
        _m.same(left @ left, left)
        and _m.same(left @ right, nothing)
        and _m.same(left + right, _m.identity(4))
        and _m.same(mirror @ left @ mirror, right)
    )


@theorem
def a_fast_electron_of_the_wrong_spin_hardly_feels_it():
    """For spin along the motion, the left-handed share is (1 - v) / 2. This one has v = 12/13."""
    # Momentum 12 and mass 5 give an energy
    # of 13, in units where c is 1, so v = 12/13.
    state = _dirac.electron_state((exact(0), exact(0), exact(12)), exact(5), (1, 0))
    whole = _m.average(_m.identity(4) * amplitude(1), state)
    return agrees(_m.average(left, state) / whole, (1 - exact("12/13")) / 2)


@theorem
def quarks_mix_without_loss():
    """The matrix keeps chances, and its sizes match the table of the Particle Data Group."""
    # The sizes of the nine mixings as the Particle Data Group lists them.
    table = (
        ("0.97435", "0.22501", "0.003732"),
        ("0.22487", "0.97349", "0.04183"),
        ("0.00858", "0.04111", "0.999118"),
    )
    close = all(
        abs(sqrt(x.probability) - exact(y)).least < exact("0.0001")
        for row, seen in zip(quark_mixing.rows, table, strict=True)
        for x, y in zip(row, seen, strict=True)
    )
    return _m.unitary(quark_mixing) and close


@theorem
def matter_and_antimatter_differ_a_little():
    """The bias is 3.1e-5, and it is zero without the phase, or if one angle is zero."""
    bias = matter_bias(quark_mixing)

    # The same matrix without the phase, and with the angle
    # between the first and third families set to zero.
    real = matter_bias(mixing_matrix(_S12, _S13, _S23, exact(0)))
    two_kinds = matter_bias(mixing_matrix(_S12, exact(0), _S23, _PHASE))
    seen = agrees(bias, exact("3.12e-5"), within=exact("0.8e-5"))
    return bias > 0 and seen and agrees(real, 0) and agrees(two_kinds, 0)


@theorem
def beta_decay_is_the_same_force():
    """The neutron decays with the muon's strength, times the mixing of up and down."""
    up_down = sqrt(quark_mixing.rows[0][0].probability)
    return abs(up_down / _beta.up_down_mixing - 1) < exact("0.005")


@theorem
def strange_b_mesons_swing_to_antimatter_and_back():
    """They do so 2.8 million million times a second, about 4 times in an average life."""
    # How fast a strange B meson swings to its
    # antiparticle, as an energy, and its lifetime.
    heavier = quantity("17.765e12 s^-1") * _hbar
    life = quantity("1.516e-12 s")

    # At this time the swing to the antiparticle is complete.
    halfway = pi * _hbar / heavier
    turns = life / (2 * halfway)
    return exact("4.2") < turns < exact("4.4") and agrees(
        swings(heavier, halfway, life), exp(-halfway / life)
    )
