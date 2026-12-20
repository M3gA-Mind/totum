"""The particles of the Standard Model, and some made of quarks.

Each has a mass, a charge in units of the elementary charge, a spin in units of the reduced
Planck constant, and the numbers that reactions conserve: the baryon number, and one lepton
number for each family. An unstable one has a lifetime, worked out from its measured width.
CODATA rest energies for the proton, neutron, and deuteron are available for nuclear calculations.

Quarks are never found alone, so their masses depend on how they are defined. These are the
values that the Particle Data Group lists. The electron, muon, proton, and neutron masses, and the
rest energies above, come from CODATA.
"""

from itertools import pairwise as _pairwise

_constants = use("constants")
_c = _constants.speed_of_light

# Where the measured numbers below come from: CODATA for the electron, muon,
# proton, and neutron masses, and the Particle Data Group for the rest.
# https://pdg.lbl.gov/2025/mcdata/mass_width_2025.txt
_CODATA = use("sources").codata_2022


def _particle(name, mass_, charge_, spin, width=None, **numbers):
    """A particle with these properties, and
    zero for each conserved number not given.

    A width, the spread of its mass in energy,
    becomes a lifetime: hbar divided by the width.
    """
    known = {"baryon_number": 0, "electron_number": 0, "muon_number": 0, "tau_number": 0}
    known |= numbers
    if width is not None:
        known["lifetime"] = _constants.reduced_planck / measured(width, "pdg-2025")
    return thing(name, mass=mass_, charge=charge_, spin=spin, **known)


def _pdg(energy):
    """A mass that the Particle Data Group gives
    as an energy, turned into a mass by E = m c^2.
    """
    return measured(energy, "pdg-2025") / _c**2


# Spins come in halves, and quark charges in thirds of the elementary charge.
_half, _third = exact("1/2"), exact("1/3")
_massless = quantity("0 kg")

# Leptons.
# Leptons are the particles that the strong force does
# not touch. The two numbers after each charge and spin
# are its mass and, for one that decays, its width.
electron = _particle(
    "electron", measured("9.1093837139(28)e-31 kg", _CODATA), -1, _half, electron_number=1
)
muon = _particle(
    "muon",
    measured("1.883531627(42)e-28 kg", _CODATA),
    -1,
    _half,
    "2.9959836(30)e-19 GeV",
    muon_number=1,
)
tau = _particle("tau", _pdg("1.77693(9) GeV"), -1, _half, "2.267(4)e-12 GeV", tau_number=1)

# Nobody knows these masses. KATRIN (Science 388, 180, 2025) puts them below 0.45 eV at 90%
# confidence, so the mass is written as anything from zero to that.
_neutrino_mass = quantity("0.225 eV") * Quantity.bounded(exact(1), (0,) * 7, exact(1)) / _c**2
electron_neutrino = _particle("electron neutrino", _neutrino_mass, 0, _half, electron_number=1)
muon_neutrino = _particle("muon neutrino", _neutrino_mass, 0, _half, muon_number=1)
tau_neutrino = _particle("tau neutrino", _neutrino_mass, 0, _half, tau_number=1)

# Quarks.
# Each quark has a third of a baryon number,
# so three make a proton or a neutron.
up = _particle("up quark", _pdg("2.16(7) MeV"), 2 * _third, _half, baryon_number=_third)
down = _particle("down quark", _pdg("4.70(7) MeV"), -_third, _half, baryon_number=_third)
strange = _particle("strange quark", _pdg("93.5(8) MeV"), -_third, _half, baryon_number=_third)
charm = _particle("charm quark", _pdg("1.273(5) GeV"), 2 * _third, _half, baryon_number=_third)
bottom = _particle("bottom quark", _pdg("4.183(7) GeV"), -_third, _half, baryon_number=_third)
top = _particle(
    "top quark", _pdg("172.56(31) GeV"), 2 * _third, _half, "1.42(19) GeV", baryon_number=_third
)

# Force carriers and the Higgs boson.
# The photon and gluon have no mass. The W and
# Z bosons carry the weak force and decay.
photon = _particle("photon", _massless, 0, 1)
gluon = _particle("gluon", _massless, 0, 1)
w_boson = _particle("W boson", _pdg("80.369(13) GeV"), 1, 1, "2.14(5) GeV")
z_boson = _particle("Z boson", _pdg("91.1880(20) GeV"), 0, 1, "2.4955(23) GeV")
higgs = _particle("Higgs boson", _pdg("125.20(11) GeV"), 0, 0)


def antiparticle(particle):
    """The antiparticle: the same mass, spin, and lifetime, with every charge reversed."""
    # Every charge-like number changes sign. Mass and spin do not.
    reversed_ = {"charge", "baryon_number", "electron_number", "muon_number", "tau_number"}
    properties = {
        key: -value if key in reversed_ else value for key, value in particle.properties.items()
    }

    # A hadron's antiparticle is made of the antiquarks of its quarks.
    if "quarks" in properties:
        properties["quarks"] = tuple(antiparticle(quark) for quark in particle.quarks)
    name = particle.name
    name = name.removeprefix("anti-") if name.startswith("anti-") else f"anti-{name}"
    return thing(name, **properties)


# The positron, the antiparticle of the electron, with charge +1.
positron = antiparticle(electron)


def _hadron(name, mass_, charge_, spin, quarks, width=None):
    """A particle made of quarks: three make
    a baryon, and a quark and an antiquark a meson.
    """
    baryon_number = 1 if len(quarks) == 3 else 0
    made_of = {"quarks": quarks, "baryon_number": baryon_number}
    return _particle(name, mass_, charge_, spin, width, **made_of)


# The antiquarks that the mesons below are made of.
_anti_up, _anti_down, _anti_strange = (antiparticle(q) for q in (up, down, strange))

# Hadrons: the proton is stable, and each other
# one has a measured width, and so a lifetime.
proton = _hadron("proton", measured("1.67262192595(52)e-27 kg", _CODATA), 1, _half, (up, up, down))
# The energy equivalent of the proton's mass, also from CODATA 2022.
# NIST entries mpc2mev, mnc2mev, and mdc2mev.
proton_rest_energy = measured("938.27208943(29) MeV", _CODATA)
neutron_rest_energy = measured("939.56542194(48) MeV", _CODATA)
deuteron_rest_energy = measured("1875.61294500(58) MeV", _CODATA)
neutron = _hadron(
    "neutron",
    measured("1.67492750056(85)e-27 kg", _CODATA),
    0,
    _half,
    (up, down, down),
    "7.493(4)e-28 GeV",
)
lambda_baryon = _hadron(
    "lambda", _pdg("1.115683(6) GeV"), 0, _half, (up, down, strange), "2.515(10)e-15 GeV"
)
omega_baryon = _hadron(
    "omega", _pdg("1.67245(29) GeV"), -1, 3 * _half, (strange,) * 3, "8.02(10)e-15 GeV"
)
charged_pion = _hadron(
    "charged pion", _pdg("139.57039(18) MeV"), 1, 0, (up, _anti_down), "2.5284(5)e-17 GeV"
)

# A mixture of up with anti-up and down with anti-down; either pair gives its numbers.
neutral_pion = _hadron(
    "neutral pion", _pdg("134.9768(5) MeV"), 0, 0, (up, _anti_up), "7.81(12)e-9 GeV"
)
charged_kaon = _hadron(
    "charged kaon", _pdg("493.677(15) MeV"), 1, 0, (up, _anti_strange), "5.317(9)e-17 GeV"
)

# Every hadron in this program, for the theorems below to look at.
hadrons = (
    proton,
    neutron,
    lambda_baryon,
    omega_baryon,
    charged_pion,
    neutral_pion,
    charged_kaon,
)


def _a_hadron(hadron):
    """The particle lists its quarks."""
    return "quarks" in hadron.properties


@law(
    when=_a_hadron,
    source=("PDG 2025, Quark Model, https://pdg.lbl.gov/2025/reviews/rpp2025-rev-quark-model.pdf"),
)
def quarks_give_a_hadron_its_charge(hadron):
    """The charge of a hadron is the sum of the charges of its quarks."""
    return sum(quark.charge for quark in hadron.quarks) == hadron.charge


@law(
    when=_a_hadron,
    source=(
        "PDG 2025, Quark Model, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-quark-model.pdf, baryon number 1/3 "
        "for a quark"
    ),
)
def quarks_give_a_hadron_its_baryon_number(hadron):
    """The baryon number of a hadron is the sum over its quarks, a third for each."""
    return sum(quark.baryon_number for quark in hadron.quarks) == hadron.baryon_number


@theorem
def only_a_hadron_has_quarks_to_add_up():
    """An electron lists no quarks, so the laws of quarks refuse it and do not call it a failure."""
    return quarks_give_a_hadron_its_charge.applies(proton) and not any(
        law.applies(electron)
        for law in (quarks_give_a_hadron_its_charge, quarks_give_a_hadron_its_baryon_number)
    )


@theorem
def every_hadron_matches_its_quarks():
    """Each hadron here, and each antihadron, has
    the charge and baryon number of its quarks.
    """
    return all(
        quarks_give_a_hadron_its_charge(h) and quarks_give_a_hadron_its_baryon_number(h)
        for h in (*hadrons, *(antiparticle(h) for h in hadrons))
    )


@theorem
def atoms_are_neutral():
    """A proton and an electron have equal and
    opposite charges, so a hydrogen atom is neutral.
    """
    return proton.charge + electron.charge == 0


@theorem
def a_proton_outweighs_1836_electrons():
    """Compared with the ratio that CODATA 2022 lists."""
    return agrees(proton.mass / electron.mass, exact("1836.152673426"))


@theorem
def most_of_a_protons_mass_is_not_in_its_quarks():
    """The rest is the energy that binds them."""
    return sum(quark.mass for quark in proton.quarks) * 50 < proton.mass


@theorem
def a_muon_lives_about_2_2_microseconds():
    """The lifetime that follows from the muon's
    measured width is 2.197 microseconds.
    """
    return abs(muon.lifetime - quantity("2.197 us")) < quantity("0.001 us")


@theorem
def a_free_neutron_lives_about_a_quarter_of_an_hour():
    """A neutron outside a nucleus decays, on
    average after 878 seconds, within 2 seconds.
    """
    return abs(neutron.lifetime - quantity("878 s")) < quantity("2 s")


@theorem
def an_antiparticle_of_an_antiparticle_is_the_particle():
    """Reversing every charge twice gives back
    the electron, and the positron has charge +1.
    """
    return antiparticle(positron).charge == electron.charge and positron.charge == 1


@theorem
def the_three_families_repeat():
    """Each family has the same charges and baryon numbers, and only the masses differ."""
    return all(
        (a.charge, a.baryon_number, a.spin) == (b.charge, b.baryon_number, b.spin)
        for family in ((up, charm, top), (down, strange, bottom), (electron, muon, tau))
        for a, b in _pairwise(family)
    )


@theorem
def three_strange_quarks_can_all_spin_the_same_way():
    """The spin of the omega is three halves, which led physicists to the idea of color."""
    return omega_baryon.spin == exact("3/2") and omega_baryon.quarks == (strange,) * 3
