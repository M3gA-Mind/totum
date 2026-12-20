"""What particles may turn into.

A decay or collision is a list of particles before and a list after. The conservation laws
say what cannot happen. They do not say how likely the rest is.
"""

_c = use("constants").speed_of_light
_particles = use("particles")


def _total(particles, number):
    """The sum of one conserved number, such
    as the charge, over a list of particles.
    """
    return sum(particle.properties[number] for particle in particles)


@law(
    always="Electric charge is conserved in every interaction, with no exception seen.",
    source=(
        "PDG 2025, Tests of Conservation Laws, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf §4, Electric "
        "charge"
    ),
)
def charge_is_conserved(before, after):
    """The total electric charge never changes."""
    return _total(before, "charge") == _total(after, "charge")


@law(
    always="Baryon number is conserved in every interaction, with no exception seen.",
    source=(
        "PDG 2025, Tests of Conservation Laws, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf §6, Baryon "
        "and Lepton Number"
    ),
)
def baryon_number_is_conserved(before, after):
    """Baryons minus antibaryons never changes. No exception has been seen."""
    return _total(before, "baryon_number") == _total(after, "baryon_number")


@law(
    always="Total lepton number is conserved in every interaction, with no exception seen.",
    source=(
        "PDG 2025, Tests of Conservation Laws, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf §6, Baryon "
        "and Lepton Number"
    ),
)
def lepton_number_is_conserved(before, after):
    """Leptons minus antileptons never changes. No exception has been seen."""
    families = ("electron_number", "muon_number", "tau_number")

    # An electron may turn into a muon here, as long
    # as the count of all leptons stays the same.
    return sum(_total(before, f) for f in families) == sum(_total(after, f) for f in families)


@law(
    always=(
        "Every interaction conserves each family number. Neutrinos change family between "
        "interactions, as they travel, and this law takes one interaction."
    ),
    source=(
        "PDG 2025, Tests of Conservation Laws, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf §5, Lepton "
        "family numbers"
    ),
)
def lepton_families_are_conserved(before, after):
    """Each family of leptons keeps its own number.

    Approximate: neutrinos change family as they travel, so this holds only where they are
    made or caught.
    """
    families = ("electron_number", "muon_number", "tau_number")

    # Stricter: the electron, muon, and tau numbers must each stay the same.
    return all(_total(before, f) == _total(after, f) for f in families)


@law(
    always=(
        "Energy and momentum are conserved in every interaction, because the laws do not change "
        "with time or place."
    ),
    source="Emmy Noether, Invariant Variation Problems (1918), arXiv:physics/0503066",
)
def energy_and_momentum_are_conserved(before, after):
    """The total energy and the total momentum along a line never change.

    Each side is a list of pairs: the energy and the momentum of one particle.
    """
    return all(
        agrees(sum(pair[i] for pair in before), sum(pair[i] for pair in after)) for i in (0, 1)
    )


def energy_released(before, after):
    """The energy freed when particles at rest change, from the mass that disappears."""
    return (sum(p.mass for p in before) - sum(p.mass for p in after)) * _c**2


def can_decay(particle, products):
    """Whether the conservation laws let a particle at rest decay this way by itself.

    A decay has at least two products. One product alone would take all the energy and no
    momentum, which only a particle at rest can do, and a particle that is the same
    as the one that decayed is no decay. So fewer than two products is never a decay.
    """
    before = [particle]

    # It must keep every conserved number, and
    # the products must weigh less than the particle.
    return (
        len(products) >= 2
        and charge_is_conserved(before, products)
        and baryon_number_is_conserved(before, products)
        and lepton_families_are_conserved(before, products)
        and energy_released(before, products) > quantity("0 J")
    )


def momentum_of_two_products(particle, first, second):
    """The momentum of each product when a particle at rest splits in two.

    The particle must weigh at least as much as its two products together, or it cannot split
    this way and `ChemError` says so. At exactly that weight the products are left at rest, and
    the momentum is 0. Masses are measured, and when their errors leave open whether the
    particle is heavy enough, `ChemError` is raised too, for the numbers cannot say.
    A particle with no mass is never at rest, so it cannot be split here at all.
    """
    if particle.mass <= quantity("0 kg"):
        raise ChemError(f"{particle.name} has no mass, so it is never at rest and cannot split")
    if particle.mass < first.mass + second.mass:
        raise ChemError(
            f"{particle.name} is lighter than {first.name} and {second.name} together, "
            "so it cannot split into them at rest"
        )

    # Each mass times c is a rest energy over c. Both products
    # share one momentum, in opposite directions, and energy
    # is conserved: this is the one momentum that does both.
    whole, a, b = (p.mass * _c for p in (particle, first, second))
    return sqrt((whole**2 - (a + b) ** 2) * (whole**2 - (a - b) ** 2)) / (2 * whole)


# A neutron becomes a proton, an electron, and an antineutrino: beta decay.
_p = _particles
_anti = _particles.antiparticle
_neutron_decay = [_p.proton, _p.electron, _anti(_p.electron_neutrino)]


@theorem
def a_free_neutron_decays_into_a_proton():
    """A neutron on its own may decay into
    a proton, an electron, and an antineutrino.
    """
    return can_decay(_p.neutron, _neutron_decay)


@theorem
def neutron_decay_frees_about_782_kiloelectronvolts():
    """The mass that disappears when a neutron
    decays frees 782.3 keV, shared by its products.
    """
    released = energy_released([_p.neutron], _neutron_decay)
    return abs(released - quantity("782.3 keV")) < quantity("0.1 keV")


@theorem
def a_free_proton_cannot_become_a_neutron():
    """A proton at rest is lighter than a neutron,
    so it cannot decay into one by itself.
    """
    return not can_decay(_p.proton, [_p.neutron, _p.positron, _p.electron_neutrino])


@theorem
def a_proton_cannot_decay_into_a_positron_and_a_pion():
    """Experiments have looked for exactly this decay, and have never seen it."""
    products = [_p.positron, _p.neutral_pion]
    return energy_released([_p.proton], products) > quantity("0 J") and not can_decay(
        _p.proton, products
    )


@theorem
def a_muon_needs_two_neutrinos_to_decay():
    """A muon decays into an electron and two
    neutrinos, never into an electron and a photon.

    The neutrinos carry away its muon number and the electron's opposite.
    """
    allowed = [_p.electron, _anti(_p.electron_neutrino), _p.muon_neutrino]
    return can_decay(_p.muon, allowed) and not can_decay(_p.muon, [_p.electron, _p.photon])


@theorem
def a_decay_needs_two_products_to_share_energy_and_momentum():
    """Alone, a photon would carry all the energy of the pion, and no momentum to balance it."""
    return not can_decay(_p.neutral_pion, [_p.photon]) and can_decay(
        _p.neutral_pion, [_p.photon, _p.photon]
    )


@theorem
def an_electron_cannot_split_into_a_muon_and_a_photon():
    """The muon alone is over 200 times heavier than the electron."""
    try:
        momentum_of_two_products(_p.electron, _p.muon, _p.photon)
    except ChemError:
        return True
    return False


@theorem
def a_pion_at_rest_gives_a_muon_about_29_8_megaelectronvolts_of_momentum():
    """A charged pion at rest splits into a muon
    and a neutrino, each with 29.79 MeV/c.
    """
    push = momentum_of_two_products(_p.charged_pion, _anti(_p.muon), _p.muon_neutrino)
    return abs(push * _c - quantity("29.79 MeV")) < quantity("0.01 MeV")


@theorem
def an_electron_and_a_positron_make_two_photons():
    """One photon alone could not carry the energy without carrying momentum too."""
    # The electron and positron sit still. Two photons
    # fly apart with equal and opposite momenta.
    still = quantity("0 kg m/s")
    energy = _p.electron.mass * _c**2
    pair = [(energy, still), (energy, still)]
    two_photons = [(energy, energy / _c), (energy, -energy / _c)]
    one_photon = [(2 * energy, 2 * energy / _c)]
    return energy_and_momentum_are_conserved(
        pair, two_photons
    ) and not energy_and_momentum_are_conserved(pair, one_photon)


@theorem
def a_lambda_gives_its_products_101_megaelectronvolts_of_momentum():
    """The Particle Data Group lists 101 MeV/c for a proton and a pion."""
    pion = _anti(_p.charged_pion)
    found = momentum_of_two_products(_p.lambda_baryon, _p.proton, pion) * _c
    return abs(found - quantity("101 MeV")) < quantity("1 MeV")
