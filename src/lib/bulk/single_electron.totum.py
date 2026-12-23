"""A small island that takes electrons one at a time: the charging energy and Coulomb blockade.

An island joined to a source, a drain and a gate by capacitances holds a whole number of extra
electrons. In the constant-interaction model, one capacitance C, the sum of the three, stands for
every Coulomb interaction, and the levels of single electrons do not depend on how many there are.
Then adding one more electron costs the charging energy E_C = e^2 / C plus the spacing of the
levels, and no current flows unless a step of the island's electrochemical potential lies between
those of the source and the drain. The steps come once for each e / C_G of gate voltage.

The model leaves out how fast electrons tunnel and does not compare E_C with k T: how cold the
island must be is not part of it.
"""

# The charge of a proton, and the energy in a charged capacitor.
_e = use("constants").elementary_charge
_circuits = use("circuits")

_SOURCE = (
    "Hanson, Kouwenhoven, Petta, Tarucha and Vandersypen, Spins in few-electron quantum dots,"
    " Rev. Mod. Phys. 79, 1217 (2007), section II.D, arXiv:cond-mat/0610433"
)
_joule, _NO_CHARGE = quantity("1 J"), quantity("0 C")


def _need(**values):
    """Refuse a value that is not above zero, saying which it was."""
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _whole(**values):
    """Refuse a number of electrons that is not a whole number."""
    for name, x in values.items():
        if isinstance(x, bool) or not isinstance(x, int):
            raise ChemError(f"the {name} must be a whole number: it is {x!r}")


def charging_energy(capacitance):
    """E_C = e^2 / C, how far apart the steps of the electrochemical potential are (eq. 2)."""
    _need(capacitance=capacitance)
    return _e**2 / capacitance


def island_energy(electrons, capacitance, induced=_NO_CHARGE, levels=()):
    """U(N): the energy of the island with N electrons beyond the neutral count (eq. 1).

    It is (-e N + q)^2 / (2 C) plus the energies of the filled levels. `induced` is the charge q
    that the source, drain and gate induce, C_S V_S + C_D V_D + C_G V_G, and `levels` lists the
    single-electron levels from the lowest.
    """
    _whole(electrons=electrons)
    _need(capacitance=capacitance)
    if electrons < 0:
        raise ChemError(f"the island cannot hold fewer than no extra electrons: {electrons}")
    if levels and electrons > len(levels):
        raise ChemError(f"there are {len(levels)} levels, not enough for {electrons} electrons")
    filled = sum(levels[:electrons], 0 * _joule)
    return (induced - _e * electrons) ** 2 / (2 * capacitance) + filled


def electrochemical_potential(electrons, capacitance, induced=_NO_CHARGE, levels=()):
    """mu(N) = U(N) - U(N - 1): what it costs to add the Nth electron (eq. 2)."""
    _whole(electrons=electrons)
    if electrons < 1:
        raise ChemError(f"mu(N) needs N of at least one: it is {electrons}")
    before = island_energy(electrons - 1, capacitance, induced, levels)
    return island_energy(electrons, capacitance, induced, levels) - before


def _island(added, capacitance, spacing):
    """The capacitance is above zero and the spacing of the levels is not below zero."""
    return capacitance > 0 * capacitance and spacing >= 0 * spacing


@law(when=_island, source=_SOURCE + ", eqs. 1-4")
def addition_energy(added, capacitance, spacing):
    """In the constant-interaction model, mu(N + 1) - mu(N) = E_C + Delta E, with E_C = e^2 / C.

    Delta E is the gap between the two single-electron levels that the Nth and the N + 1st
    electron fill, and zero when both go into one level of two spins. One capacitance must stand
    for all Coulomb interactions, and the levels must not depend on the number of electrons.
    """
    return agrees(added, charging_energy(capacitance) + spacing)


def blockaded(electrons, capacitance, induced, bias, levels=()):
    """Whether an island holding N electrons carries no current at this bias (section II.E-F).

    The drain is held at zero and the source at mu_S = -e V_SD. A current needs mu(N + 1) or
    mu(N) between the two. The capacitive pull of the source on the island must be in `induced`.
    """
    window = sorted((0 * _joule, -_e * bias))
    steps = [electrochemical_potential(electrons + 1, capacitance, induced, levels)]
    if electrons >= 1:
        steps.append(electrochemical_potential(electrons, capacitance, induced, levels))
    return not any(window[0] <= step <= window[1] for step in steps)


@theorem
def one_electron_on_a_neutral_island_costs_half_the_charging_energy():
    """U(1) - U(0) = e^2 / (2 C) with nothing induced: the energy of a capacitor holding e.

    So e^2 / (2 C), which is often called the charging energy, is the first step, and e^2 / C is
    the spacing of all the steps after it.
    """
    capacitance = quantity("1e-18 F")
    first = island_energy(1, capacitance) - island_energy(0, capacitance)
    return (
        agrees(first, _circuits.stored_energy(capacitance, _e / capacitance))
        and agrees(first, charging_energy(capacitance) / 2)
        and charging_energy(capacitance) == quantity("0.1602176634 eV")
    )


@theorem
def each_further_electron_costs_e_squared_over_c_more():
    """For any number of electrons, induced charge and capacitance, mu(N + 1) - mu(N) = e^2 / C."""
    count = unknown("electrons")
    induced = unknown("induced_charge", "C")
    capacitance = unknown("capacitance", "F")

    def energy(n):
        """The electrostatic part of U(n)."""
        return (induced - _e * n) ** 2 / (2 * capacitance)

    with given(capacitance > 0):
        step = energy(count + 1) - energy(count)
        before = energy(count) - energy(count - 1)
        return show(step - before == _e**2 / capacitance)


@theorem
def the_addition_energy_counts_the_level_spacing_once():
    """With levels of 0, 0, 1 and 1 meV, adding the third electron costs E_C + 1 meV, the second
    and the fourth only E_C."""
    capacitance = quantity("1e-17 F")
    induced = quantity("3e-19 C")
    levels = (quantity("0 meV"), quantity("0 meV"), quantity("1 meV"), quantity("1 meV"))

    def mu(n):
        """mu(n) on this island."""
        return electrochemical_potential(n, capacitance, induced, levels)

    gap = quantity("1 meV")
    return (
        addition_energy(mu(2) - mu(1), capacitance, 0 * gap)
        and addition_energy(mu(3) - mu(2), capacitance, gap)
        and addition_energy(mu(4) - mu(3), capacitance, 0 * gap)
        and not addition_energy(mu(3) - mu(2), capacitance, 0 * gap)
        and addition_energy.applies(mu(2) - mu(1), capacitance, 0 * gap)
        and not addition_energy.applies(mu(2) - mu(1), 0 * capacitance, 0 * gap)
        and not addition_energy.applies(mu(2) - mu(1), capacitance, -gap)
    )


@theorem
def the_steps_repeat_every_e_over_c_g_of_gate_voltage_and_block_between():
    """Raising the gate by e / C_G moves mu(N + 1) to where mu(N) was.

    Half-way between two steps, at zero induced charge beyond a whole number, a small bias is
    blocked; at a step, where mu(N + 1) is zero, any small bias lets electrons through.
    """
    gate, total = quantity("2e-18 F"), quantity("1e-17 F")
    period = _e / gate
    induced = gate * quantity("0.01 V")
    shifted = induced + gate * period
    small = quantity("1e-4 V")

    # The induced charge where mu(1) is zero: (-e + q)^2 = q^2, so q = e / 2.
    degenerate = _e / 2
    return (
        agrees(
            electrochemical_potential(2, total, shifted),
            electrochemical_potential(1, total, induced),
        )
        and blockaded(0, total, 0 * _e, small)
        and blockaded(1, total, _e, -small)
        and not blockaded(0, total, degenerate, small)
        and not blockaded(0, total, 0 * _e, -2 * charging_energy(total) / _e)
    )
