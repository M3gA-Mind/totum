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
"""

_BTK = (
    "Blonder, Tinkham and Klapwijk, Transition from metallic to tunneling regimes in"
    " superconducting microconstrictions, Phys. Rev. B 25, 4515 (1982)"
)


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
