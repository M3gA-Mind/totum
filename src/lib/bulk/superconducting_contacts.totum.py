"""A normal metal pressed against a superconductor: Andreev reflection and the BTK conductance.

An electron from the metal that meets the superconductor below the gap cannot go in alone. With
no barrier it comes back as a hole and a pair goes on, so twice its charge crosses: a clean
contact conducts twice as well as in the normal state there. A barrier at the interface, of
strength Z = V_0 / (hbar v_F) for a potential V_0 delta(x), turns some of these back as electrons;
as Z grows the contact becomes a tunnel junction, which carries nothing below the gap.

Blonder, Tinkham and Klapwijk (1982) worked out the chance A(E) of Andreev reflection and B(E)
of ordinary reflection for an electron of energy E above the Fermi level. At zero temperature
the conductance at a bias of E / e, over that of the same contact in the normal state, is
(1 + A - B)(1 + Z^2). The model has one gap Delta for all directions and the same Fermi speed on
both sides; it leaves out heat, broadening of the levels, and any spin polarization.

Put a second superconductor behind the metal and the reflected holes come back again, so the
pair of interfaces traps states below the gap. In a junction far shorter than the coherence
length each conducting channel holds one such Andreev level, and its energy depends only on how
well that channel transmits and on the phase across the junction. Those levels carry the whole
Josephson current of a short junction.

Reach away from a single interface instead and the metal keeps some pairing of its own: the
proximity effect. In a dirty metal the pairs stay in step over a length set by the diffusion
constant and the energy, and at a temperature T the energy that matters is 2 pi k T.
"""

_BTK = (
    "Blonder, Tinkham and Klapwijk, Transition from metallic to tunneling regimes in"
    " superconducting microconstrictions, Phys. Rev. B 25, 4515 (1982)"
)
_BEENAKKER = (
    "Beenakker, Three universal mesoscopic Josephson effects, in Transport Phenomena in"
    " Mesoscopic Systems (Springer, 1992), equation (34), arXiv:cond-mat/0406127,"
    " doi:10.1007/978-3-642-84818-6_22"
)
_COURTOIS = (
    "Courtois, Gandit, Pannetier and Mailly, Long-range coherence and mesoscopic transport in"
    " N-S metallic structures, Superlattices and Microstructures 25, 721 (1999), equations (3)"
    " and (5) with section 2.1, doi:10.1006/spmi.1999.0711"
)

_constants = use("constants")
_hbar, _k = _constants.reduced_planck, _constants.boltzmann


def _check(energy, gap, barrier):
    """Refuse a gap that is not above zero, an energy below zero, or a negative barrier."""
    if not gap > 0 * gap:
        raise ChemError(f"the gap must be above zero: it is {gap}")
    if energy < 0 * gap:
        raise ChemError(
            f"the energy is measured up from the Fermi level, so not below zero: {energy}"
        )
    if barrier < 0:
        raise ChemError(f"the barrier strength Z is not below zero: it is {barrier}")


def _pair_weights(energy, gap):
    """u^2 and v^2 = (1 +- sqrt(E^2 - Delta^2) / E) / 2, for E at or above the gap."""
    part = sqrt(1 - (gap / energy) ** 2) / 2
    return exact("1/2") + part, exact("1/2") - part


def reflections(energy, gap, barrier):
    """A(E) and B(E): the chances of Andreev and of ordinary reflection.

    Below the gap A = Delta^2 / (E^2 + (Delta^2 - E^2)(1 + 2 Z^2)^2) and B = 1 - A. Above it,
    A = u^2 v^2 / gamma^2 and B = (u^2 - v^2)^2 Z^2 (1 + Z^2) / gamma^2, with
    gamma = u^2 + Z^2 (u^2 - v^2).
    """
    _check(energy, gap, barrier)
    if energy < gap:
        andreev = gap**2 / (energy**2 + (gap**2 - energy**2) * (1 + 2 * barrier**2) ** 2)
        return andreev, 1 - andreev
    u2, v2 = _pair_weights(energy, gap)
    gamma = u2 + barrier**2 * (u2 - v2)
    return u2 * v2 / gamma**2, (u2 - v2) ** 2 * barrier**2 * (1 + barrier**2) / gamma**2


def conductance_ratio(energy, gap, barrier):
    """G_NS / G_N at zero temperature and a bias of E / e: (1 + A - B)(1 + Z^2)."""
    andreev, normal = reflections(energy, gap, barrier)
    return (1 + andreev - normal) * (1 + barrier**2)


def _contact(ratio, energy, gap, barrier):
    """The gap is above zero, the energy and the barrier strength are not below zero."""
    return not isinstance(barrier, bool) and gap > 0 * gap and energy >= 0 * gap and barrier >= 0


@law(when=_contact, source=_BTK)
def btk_conductance(ratio, energy, gap, barrier):
    """At zero temperature, a contact with barrier Z conducts (1 + A - B)(1 + Z^2) times as well
    as in the normal state at a bias of E / e, with A and B of Blonder, Tinkham and Klapwijk.

    It holds for one isotropic gap, equal Fermi speeds on both sides, and no spin polarization;
    at a finite temperature the ratio must be averaged over the Fermi function.
    """
    return agrees(ratio, conductance_ratio(energy, gap, barrier))


def andreev_level_squared(gap, transparency, phase):
    """The square of the Andreev level of a short junction: Delta^2 (1 - tau sin^2(phi/2)).

    Beenakker's equation (34) gives the level itself as Delta sqrt(1 - tau sin^2(phi/2)), the
    positive root, so the level sits between zero and the gap. The square root is irrational for
    almost every transparency and phase, so this states the square, which says the same thing
    and stays exact. One level belongs to each conducting channel, with that channel's own
    transparency tau.
    """
    if not gap > 0 * gap:
        raise ChemError(f"the gap must be above zero: it is {gap}")
    if not 0 <= transparency <= 1:
        raise ChemError(
            f"a transparency is a chance, so between zero and one: it is {transparency}"
        )
    return gap**2 * (1 - transparency * sin(phase / 2) ** 2)


def _a_short_junction(level, gap, transparency, phase, thouless):
    """The junction is far shorter than the coherence length, which shows as a gap far below the
    correlation energy hbar / dwell time, and the transparency is a chance.

    Beenakker gives the condition as L << xi, "equivalent to Delta << E_c". A hundredfold is this
    program's reading of that "much less than"; the source states only the inequality.
    """
    return (
        not isinstance(transparency, bool)
        and gap > 0 * gap
        and 0 <= transparency <= 1
        and gap * 100 <= thouless
    )


@law(when=_a_short_junction, source=_BEENAKKER)
def a_short_junction_holds_one_andreev_level_for_each_channel(
    level, gap, transparency, phase, thouless
):
    """Each channel of a junction shorter than the coherence length holds one bound state at
    Delta sqrt(1 - tau sin^2(phi/2)), set by that channel's transparency and the phase alone.

    It holds in the short-junction limit, where the gap is far below the correlation energy, and
    for excitation energies well below the Fermi energy. A long junction is refused: there the
    dwell time, not the gap, sets the level spacing, and a channel holds several levels whose
    energies depend on the length. The levels are the positive roots, and the continuum above the
    gap carries no current in this limit.
    """
    return agrees(level**2, andreev_level_squared(gap, transparency, phase))


def thouless_energy(length, diffusion):
    """hbar D / L^2, the energy of a pair that just crosses a dirty sample of length L.

    Equation (5) of Courtois and colleagues. It is the inverse of the time L^2 / D that diffusion
    takes to carry an electron across.
    """
    _check_metal(length, diffusion)
    return _hbar * diffusion / length**2


def thermal_energy(temperature):
    """2 pi k T, the energy whose reach is the thermal length.

    Section 2.1 of Courtois and colleagues: "the coherence length L_epsilon coincides with the
    thermal length L_T at the energy epsilon = 2 pi k_B T". The 2 pi is not a rounding; it comes
    from the lowest Matsubara frequency.
    """
    if not temperature > 0 * temperature:
        raise ChemError(f"the temperature must be above zero: it is {temperature}")
    return 2 * pi * _k * temperature


def _check_metal(length, diffusion):
    """Refuse a length or a diffusion constant that is not above zero."""
    if not length > 0 * length:
        raise ChemError(f"the length must be above zero: it is {length}")
    if not diffusion > 0 * diffusion:
        raise ChemError(f"the diffusion constant must be above zero: it is {diffusion}")


def pair_reach_squared(diffusion, energy):
    """L_epsilon^2 = hbar D / epsilon, the square of how far a pair of energy epsilon stays in step.

    Equation (3) of Courtois and colleagues. Squared for the same reason as the Andreev level:
    the length itself is a square root that is almost never exact.
    """
    if not diffusion > 0 * diffusion:
        raise ChemError(f"the diffusion constant must be above zero: it is {diffusion}")
    if not energy > 0 * energy:
        raise ChemError(f"the energy must be above zero: it is {energy}")
    return _hbar * diffusion / energy


def _a_dirty_metal(length, diffusion, temperature, path):
    """The pairs stay in step farther than an electron flies between collisions.

    The source gives the dirty limit as valid "when the coherence length of electron pairs is
    much larger than the elastic mean free path". Its own samples sit at six to ten times the
    mean free path, so this asks only that the reach exceed the path and invents no factor.
    """
    return (
        length > path > 0 * path
        and diffusion > 0 * diffusion
        and temperature > 0 * temperature
        and length > 0 * length
    )


@law(when=_a_dirty_metal, source=_COURTOIS)
def pairs_reach_the_thermal_length_in_a_dirty_metal(length, diffusion, temperature, path):
    """In a dirty normal metal against a superconductor, pair correlations stay in step over
    L_T, with L_T^2 * 2 pi k T = hbar D: the thermal length of equation (3) at 2 pi k T.

    It holds in the diffusive limit, where the reach is longer than the elastic mean free path,
    and no farther than the single-electron phase memory length, which finally cuts the
    proximity effect off. A ballistic contact, whose mean free path is longer than the reach, is
    refused: there the pairs follow straight lines, the diffusion constant does not describe
    them, and the length is set by the Fermi speed instead. The clean-limit form is not stated
    here, because neither source read for this law prints it.
    """
    return agrees(length**2, pair_reach_squared(diffusion, thermal_energy(temperature)))


@theorem
def a_clean_contact_conducts_twice_as_well_below_the_gap():
    """With Z = 0, A = 1 and B = 0 below the gap, so G_NS = 2 G_N, at any energy there."""
    gap = quantity("1.5 meV")
    return all(
        reflections(energy, gap, 0) == (1, 0) and conductance_ratio(energy, gap, 0) == 2
        for energy in (0 * gap, gap / 3, gap * exact("0.99"))
    ) and btk_conductance(2, gap / 2, gap, 0)


@theorem
def at_the_gap_edge_every_electron_comes_back_as_a_hole():
    """At E = Delta, A = 1 whatever Z is, and the ratio is 2 (1 + Z^2): the peak of the
    tunnelling curve. The formulas below and above the gap give the same A there."""
    gap = quantity("1 meV")
    return all(
        reflections(gap, gap, z) == (1, 0) and conductance_ratio(gap, gap, z) == 2 * (1 + z**2)
        for z in (0, exact("1/2"), 1, 5)
    )


@theorem
def a_strong_barrier_shuts_the_gap_and_far_above_it_the_contact_is_normal():
    """At Z = 5, deep in the gap, the ratio is 2 (1 + Z^2) / (1 + 2 Z^2)^2, under one in
    fifty; above the gap it follows the BCS density of states E / sqrt(E^2 - Delta^2) within
    one percent. Far above the gap any contact conducts as in the normal state."""
    gap = quantity("1 meV")
    deep = conductance_ratio(0 * gap, gap, 5)
    above = 2 * gap
    density = 2 / sqrt(exact(3))
    return (
        deep == exact(2) * 26 / 51**2
        and deep < exact("0.02")
        and abs(conductance_ratio(above, gap, 5) - density) < density / 100
        and abs(conductance_ratio(100 * gap, gap, 1) - 1) < exact("0.001")
        and abs(conductance_ratio(100 * gap, gap, 0) - 1) < exact("0.001")
        and not btk_conductance(1, gap / 2, gap, 0)
        and not btk_conductance.applies(2, gap / 2, 0 * gap, 0)
        and not btk_conductance.applies(2, gap / 2, gap, -1)
    )


@theorem
def no_more_than_every_electron_is_reflected():
    """A and B are chances: neither below zero and their sum not above one, below and above
    the gap and for weak and strong barriers."""
    gap = quantity("1 meV")
    cases = [(e, z) for e in (gap / 2, gap, 2 * gap, 10 * gap) for z in (0, exact("1/2"), 3)]
    for energy, z in cases:
        andreev, normal = reflections(energy, gap, z)
        if andreev < 0 or normal < 0 or andreev + normal > 1 + exact("1e-12"):
            return False
    return True


@theorem
def a_shut_channel_keeps_its_level_at_the_gap_edge_and_an_open_one_reaches_the_fermi_level():
    """The two ends of Beenakker's equation (34). A channel that transmits nothing holds its
    level exactly at the gap, whatever the phase, so it carries no current; so does any channel
    at zero phase. A perfectly open channel at a phase of pi brings its level all the way down to
    the Fermi level, which is why a clean point contact has no gap left in its spectrum.

    A long junction is refused: there the correlation energy is no larger than the gap, the dwell
    time sets the spacing, and one transparency no longer fixes the energies.
    """
    gap = quantity("1.5 meV")
    short = 1000 * gap
    shut = all(
        andreev_level_squared(gap, 0, phase) == gap**2 for phase in (exact(0), pi / 3, pi, 2 * pi)
    )
    at_zero_phase = all(
        andreev_level_squared(gap, tau, exact(0)) == gap**2
        for tau in (exact(0), exact("1/2"), exact("9/10"), 1)
    )
    gapless = andreev_level_squared(gap, 1, pi) < gap**2 * exact("1e-30")
    return (
        shut
        and at_zero_phase
        and gapless
        and a_short_junction_holds_one_andreev_level_for_each_channel(gap, gap, 0, pi, short)
        and not a_short_junction_holds_one_andreev_level_for_each_channel(gap, gap, 1, pi, short)
        and not a_short_junction_holds_one_andreev_level_for_each_channel.applies(
            gap, gap, 0, pi, gap
        )
        and not a_short_junction_holds_one_andreev_level_for_each_channel.applies(
            gap, gap, 2, pi, short
        )
    )


@theorem
def every_andreev_level_lies_inside_the_gap():
    """No bound state leaves the gap: the square of the level is never below zero nor above the
    square of the gap, for any transparency and any phase. The level is highest at zero phase and
    lowest at pi, and a more open channel always sits lower at a given phase.
    """
    gap = quantity("1 meV")
    phases = (exact(0), pi / 4, pi / 2, pi, 3 * pi / 2, 2 * pi)
    taus = (exact(0), exact("1/4"), exact("1/2"), exact("99/100"), 1)
    for tau in taus:
        for phase in phases:
            level = andreev_level_squared(gap, tau, phase)
            if level < -(gap**2) * exact("1e-30") or level > gap**2 * (1 + exact("1e-30")):
                return False
    return all(
        andreev_level_squared(gap, exact("9/10"), pi) <= andreev_level_squared(gap, tau, pi)
        for tau in (exact(0), exact("1/4"), exact("1/2"))
    )


@theorem
def the_thouless_energy_is_the_one_whose_reach_is_the_whole_sample():
    """Equations (3) and (5) are the same statement read two ways: the energy hbar D / L^2 is
    exactly the energy whose coherence length is L. The identity is exact; the bounds come only from
    pi inside h-bar. It holds for any dirty sample and needs no
    measurement, so it checks the two formulas against each other rather than against nature.
    """
    cases = (
        (quantity("1 um"), quantity("30 cm^2/s")),
        (quantity("1.35 um"), quantity("80 cm^2/s")),
        (quantity("200 nm"), quantity("5 cm^2/s")),
    )
    return all(
        agrees(pair_reach_squared(diffusion, thouless_energy(length, diffusion)), length**2)
        for length, diffusion in cases
    )


@theorem
def a_copper_film_stays_in_step_over_about_a_hundred_nanometres_at_one_kelvin():
    """Two numbers printed in different places of Courtois and colleagues agree through the two
    equations. Section 3.1 gives a Thouless energy of about 2 ueV for a sample length of 1 um,
    which by equation (5) means a diffusion constant near 30 cm^2/s; equation (3) at 2 pi k T
    then puts the thermal length at 61 nm at 1 K, against the same section's "of the order of
    100nm at 1K". The two come out within a factor of two, which is what an order of magnitude
    claims. The section also says 2 ueV is about 20 mK and section 3.2 that 15.5 ueV is 180 mK:
    dividing by k gives 23 mK and 179.9 mK, so the second is exact and the first is rounded.

    A ballistic contact is refused, its mean free path being longer than the reach.
    """
    length, coherence = quantity("1 um"), quantity("2 ueV")
    diffusion = coherence * length**2 / _hbar
    reach = pair_reach_squared(diffusion, thermal_energy(quantity("1 K")))
    quoted = quantity("100 nm") ** 2
    colder = pair_reach_squared(diffusion, thermal_energy(quantity("100 mK")))
    return (
        diffusion > quantity("25 cm^2/s")
        and diffusion < quantity("35 cm^2/s")
        and reach > quoted / 4
        and reach < quoted
        and agrees(colder, 10 * reach)
        and abs(coherence / _k - quantity("23.2 mK")) < quantity("0.1 mK")
        and abs(quantity("15.5 ueV") / _k - quantity("180 mK")) < quantity("0.2 mK")
        and pairs_reach_the_thermal_length_in_a_dirty_metal(
            quantity("99 nm"),
            quantity("99 nm") ** 2 * thermal_energy(quantity("1 K")) / _hbar,
            quantity("1 K"),
            quantity("16 nm"),
        )
        and not pairs_reach_the_thermal_length_in_a_dirty_metal.applies(
            quantity("10 nm"), diffusion, quantity("1 K"), quantity("16 nm")
        )
    )
