"""Bands: how a crystal turns the levels of its atoms into bands, and what that does in silicon.

Every cell of a crystal pulls on an electron alike, so its states are waves that change by one
phase from cell to cell (Bloch). If an electron hops only to the next atom (tight binding), the
levels spread into a band, on_site - 2 t cos(k a). The bottom of a band gives an effective mass,
and counting electrons against the states of the bands tells metals from insulators. Filling the
bands of silicon with heat gives the carriers of a diode.

Approximate: only the nearest atom is reached, and bands are parabolic near their edges. The
carriers of silicon come out 16% below what was measured. The cause is the hole mass of the
Ioffe archive, 0.81, which gives 1.8e19 states per cubic centimetre where Green (1990) found 3.1e19
at 300 K; with his number the carriers come out within 2% of his own value. A gap that is 10 meV
off would change them by a fifth, so the gap is not the cause: the fit has it right to 5 meV.
"""

from totum.numbers.units import middle

use("sources")

# The constants and the laws this program builds on.
_constants = use("constants")
_counting = use("counting")
_k, _h, _hbar = _constants.boltzmann, _constants.planck, _constants.reduced_planck
_e = _constants.elementary_charge
_matrices, _conjugation = use("matrices"), use("conjugation")
_identical, _solids = use("identical_particles"), use("solids")
_schrodinger, _calculus = use("schrodinger"), use("calculus")
_electron = use("particles").electron

# One electronvolt, and room temperature, 300 K.
_eV, _room = quantity("1 eV"), quantity("300 K")
# Green, J. Appl. Phys. 67, 2944 (1990), abstract, https://doi.org/10.1063/1.345414


# The kinds of value that count as a number.
_NUMBER = (int, type(exact(1)), Quantity)
_PLAIN = pi.dimension  # the dimension of a number with no unit


def _in(unit, **values):
    """Refuse a value that is not a number, or not in `unit` or one of its kind. `None` as the
    unit asks for a plain number. "?" asks for any number or quantity, as
    a program in atomic units has."""
    for name, x in values.items():
        number = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
        if unit == "?":
            fine = number or isinstance(x, Quantity)
        elif unit is None:
            fine = number or (isinstance(x, Quantity) and x.dimension == _PLAIN)
        else:
            fine = isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension
        if not fine:
            how = (
                "a plain number" if unit is None else f"a quantity in {unit} or a unit of its kind"
            )
            raise ChemError(f"the {name} must be {how}: it is {x!r}")


def _need(unit, **values):
    """Refuse a value of the wrong kind (see `_in`), or one that is not above zero."""
    _in(unit, **values)
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _above_zero(*values):
    """Whether every value is above zero. It never raises, so that a range can use it."""
    return all(x > 0 * x for x in values)


def bloch_wave(order, cells):
    """The state of a ring of cells that turns by `order` whole turns in going once around."""
    _counting.no_truth_values(order=order)
    if not isinstance(cells, int) or isinstance(cells, bool) or cells < 1:
        raise ChemError(f"a ring needs a whole number of cells, at least 1: it is {cells}")
    return [phase(2 * pi * order * j / cells) for j in range(cells)]


def _alike(x, y):
    """Whether two amplitudes differ by under 1e-6, real and imaginary."""
    return abs((x - y).re) + abs((x - y).im) < exact("1e-6")


def _a_ring(state, wave_number, spacing):
    """The ring has at least one cell, and the spacing is above zero."""
    return len(state) >= 1 and _above_zero(spacing)


@law(
    when=_a_ring,
    source="Bloch, Z. Phys. 52, 555 (1929), doi:10.1007/BF01339455",
)
def bloch(state, wave_number, spacing):
    """A crystal repeats one cell, so a state can be chosen in which each cell is the one before
    it times one phase, e^(i k a) (Bloch). The state holds the amplitude in each cell of a ring.

    Only whole turns around the ring fit, so a wave number that does not fit is refused.
    """
    _in("m", spacing=spacing)

    # Each cell on, the amplitude must turn by e^(i k a), all around the ring.
    step = phase(wave_number * spacing)
    return all(_alike(state[(j + 1) % len(state)], step * state[j]) for j in range(len(state)))


def has_energy(state, energy, on_site, hop):
    """Whether a state of a ring has this energy, if each atom has `on_site` and each hop to the
    next atom lowers it by `hop`."""
    _need("J", hop=hop)
    _in("J", on_site=on_site, energy=energy)
    if not state:
        raise ChemError("the state of a ring needs at least one cell")

    # The energy times the amplitude on an atom must equal its own level times
    # it, less a hop from each neighbour. All are counted in hops.
    n, low, want = len(state), on_site / hop, energy / hop
    return all(
        _alike(low * state[j] - state[j - 1] - state[(j + 1) % n], want * state[j])
        for j in range(n)
    )


def band_energy(wave_number, spacing, on_site, hop):
    """The energy of the Bloch wave with this wave number: a cosine, 4 hops wide."""
    _need("?", hop=hop, spacing=spacing)
    return on_site - 2 * hop * cos(wave_number * spacing)


def _in_first_zone(energy, wave_number, spacing, on_site, hop):
    """The wave number is within pi / a of zero, where each state is listed once."""
    return _above_zero(spacing, hop) and middle(abs(wave_number * spacing)) < middle(pi)


@law(
    when=_in_first_zone,
    source="Slater and Koster, Phys. Rev. 94, 1498 (1954), doi:10.1103/PhysRev.94.1498",
)
def tight_binding(energy, wave_number, spacing, on_site, hop):
    """Atoms that hop to their nearest neighbours make a cosine band 4 hops wide.

    Approximate: hops to atoms further off are left out.
    """
    return agrees(energy, band_energy(wave_number, spacing, on_site, hop))


def band_mass(hop, spacing):
    """The mass of a free particle whose energy rises like the bottom of this band."""
    _need("J", hop=hop)
    _need("m", spacing=spacing)
    return _hbar**2 / (2 * hop * spacing**2)


def _near_the_bottom(energy, wave_number, spacing, on_site, hop):
    """The wave number is less than a quarter of one over the spacing."""
    return _above_zero(spacing, hop) and abs(wave_number * spacing) < exact("1/4")


@law(
    when=_near_the_bottom,
    source=(
        "Wikipedia, Effective mass (solid-state physics), "
        "https://en.wikipedia.org/wiki/Effective_mass_(solid-state_physics)"
    ),
)
def effective_mass(energy, wave_number, spacing, on_site, hop):
    """Near the bottom of a band an electron has the energy of a free particle, ħ² k² / 2 m*, with
    a mass that the band sets. A tighter hop makes it lighter.

    Approximate: within 1%, which is the size of the next term of the cosine.
    """
    rise = energy - (on_site - 2 * hop)
    return abs(rise - (_hbar * wave_number) ** 2 / (2 * band_mass(hop, spacing))) <= rise / 100


def _chain_table(atoms, hops):
    """The table of hops, in eV, for a ring: `hops[i % len(hops)]` joins atom i to the next."""
    rows = [[exact(0)] * atoms for _ in range(atoms)]
    for i in range(atoms):
        j = (i + 1) % atoms
        rows[i][j] = rows[j][i] = -hops[i % len(hops)]
    return _matrices.Matrix(rows)


def _levels(cells, hop_inside, hop_between):
    """The levels in eV of a ring with two atoms to a cell, found by counting levels below."""
    # No level is further from zero than the sum of the hops, so the search
    # window holds them all.
    t = [hop_inside.to("eV"), hop_between.to("eV")]
    width, table = t[0] + t[1], _chain_table(2 * cells, t)
    return [
        _matrices.eigenvalue(table, i, -21 * width / 10, 13 * width / 10, halvings=30)
        for i in range(2 * cells)
    ]


def conducts(levels, electrons):
    """Whether electrons filling the lowest levels, two each, move under a weak push: if the top
    level is half full, or touches the empty one above it."""
    if (
        not isinstance(electrons, int)
        or isinstance(electrons, bool)
        or not 0 <= electrons <= 2 * len(levels)
    ):
        raise ChemError(f"{len(levels)} levels cannot hold {electrons} electrons")

    # Two electrons fill a level, so an odd count leaves the top one half full.
    full = electrons // 2
    touching = 0 < full < len(levels) and agrees(levels[full] - levels[full - 1], 0)
    return electrons % 2 == 1 or touching


def _nearly_equal(one, other):
    """The two differ, by at most a fiftieth of the smaller. The levels of a ring then sit too
    close for the search to tell a gap from none (see `_unequal_positive_hops`)."""
    gap = abs(middle(one) - middle(other))
    return 0 * gap < gap <= min(middle(one), middle(other)) / 50


def chain_conducts(electrons_per_cell, hop_inside, hop_between):
    """Whether a ring of four cells of two atoms conducts, with these electrons to a cell.

    A ring of four has a degenerate half-filled level, so a finite-size gap cannot pass for a gap.
    """
    _need("J", hop_inside=hop_inside, hop_between=hop_between)
    if not isinstance(electrons_per_cell, int) or isinstance(electrons_per_cell, bool):
        raise ChemError(
            f"the electrons per cell must be a whole number: it is {electrons_per_cell!r}"
        )
    if electrons_per_cell % 2 == 0 and _nearly_equal(hop_inside, hop_between):
        raise ChemError(
            f"the hops {hop_inside} and {hop_between} differ by less than 2% but are not equal: "
            "the gap of the ring is then too small for its levels to tell from touching. "
            "Give hops that are equal, or that differ by more than 2%"
        )
    return conducts(_levels(4, hop_inside, hop_between), 4 * electrons_per_cell)


def _settled_by_counting(electrons_per_cell, hop_inside, hop_between, conducting):
    """The cell holds 1 to 4 electrons, both hops are above zero, and the cell has an odd number of
    electrons or the two hops differ by more than 2%."""
    return (
        (isinstance(electrons_per_cell, int) and not isinstance(electrons_per_cell, bool))
        and 1 <= electrons_per_cell <= 4
        and _above_zero(hop_inside, hop_between)
        and (
            electrons_per_cell % 2 == 1
            or abs(middle(hop_inside) - middle(hop_between))
            > min(middle(hop_inside), middle(hop_between)) / 50
        )
    )


@law(
    when=_settled_by_counting,
    source="Wilson, Proc. R. Soc. A 133, 458 (1931), doi:10.1098/rspa.1931.0162",
)
def counting(electrons_per_cell, hop_inside, hop_between, conducting: bool):
    """Each band holds two electrons per cell. A crystal whose cells hold an odd number conducts,
    because a band is half full. With an even number whole bands are full, and it insulates.

    Two atoms with equal hops are one atom of half the size, so the gap closes: out of range. So
    are hops that differ by under 2%, where a ring of four cells cannot tell the gap from none.
    Crystals whose bands overlap conduct with an even number, which counting cannot see.
    """
    return conducting == (electrons_per_cell % 2 == 1)


def _gap_of_a_ring_of_eight(hop_inside, hop_between):
    """The gap above the fourth level of a ring of four cells, from the table of hops."""
    levels = _levels(4, hop_inside, hop_between)
    return (levels[4] - levels[3]) * _eV


def _unequal_positive_hops(hop_inside, hop_between):
    """Both hops are positive and differ by more than 2%, so that the gap is wider than the search
    for the levels can tell (1 in 1e6 is lost for a difference of 0.1%)."""
    if not _above_zero(hop_inside, hop_between):
        return False
    one, other = middle(hop_inside), middle(hop_between)
    return abs(one - other) > min(one, other) / 50


@reduction(
    of=_gap_of_a_ring_of_eight,
    when=_unequal_positive_hops,
    tried=[(quantity("1.5 eV"), quantity("0.5 eV")), (quantity("1 eV"), quantity("2.5 eV"))],
    within=exact("1e-6"),
)
def alternating_gap(hop_inside, hop_between):
    """The gap of a chain whose hops alternate: twice the difference of the two."""
    return 2 * abs(hop_inside - hop_between)


# The side of the box in which `_count_states_in_a_box` counts the waves.
_BOX = quantity("50 nm")


def _count_states_in_a_box(mass_, temperature):
    """Add up e^(-E/kT) over the waves that fit a periodic box 50 nm wide, with two spins.

    A wave has n whole turns across the box, in each direction. The three directions are
    independent, so the sum for one is cubed. Terms are added until they fall below e^-80.
    """
    # The energy of a wave of one turn across the box, over kT. A wave of n
    # turns has n^2 times as much.
    unit = _h**2 / (2 * mass_ * _BOX**2 * _k * temperature)
    total, n = exact(1), 1
    while not unit * n * n > 80:
        total += 2 * exp(-unit * n * n)
        n += 1
    return 2 * total**3 / _BOX**3


def _warm_enough_for_the_box(mass_, temperature):
    """The thermal wavelength, h / sqrt(2 pi m k T), is less than a third of the box."""
    return (
        _above_zero(mass_, temperature) and _h / sqrt(2 * pi * mass_ * _k * temperature) * 3 < _BOX
    )


@reduction(
    of=_count_states_in_a_box,
    when=_warm_enough_for_the_box,
    tried=[
        (_electron.mass, _room),
        (_electron.mass * exact("1.08"), quantity("100 K")),
        (_electron.mass * exact("0.2"), quantity("400 K")),
    ],
    within=exact("1e-8"),
)
def band_states(mass_, temperature):
    """The effective number of states per volume that heat reaches in a band, two spins included:
    the waves in a box of one thermal wavelength per side, 2 (2 pi m k T / h²)^(3/2)."""
    x = 2 * pi * mass_ * _k * temperature / _h**2
    return 2 * x * sqrt(x)


def valley_mass(valleys, longitudinal, transverse):
    """The mass that counts states in a band of several equal valleys, in electron masses.

    Each valley is an ellipsoid, heavy along one axis and light across: N^(2/3) (m_l m_t²)^(1/3).
    """
    return exp((2 * log(valleys) + log(longitudinal) + 2 * log(transverse)) / 3)


def silicon_gap(temperature):
    """The gap of silicon, which shrinks as it warms: 1.17 eV - 4.73e-4 eV/K² T² / (T + 636 K).

    A fit to measurements (Ioffe Institute archive).
    """
    _need("K", temperature=temperature)

    # The fit, with the temperature counted in kelvin.
    t = temperature.to("K")
    return (exact("1.17") - exact("4.73e-4") * t * t / (t + 636)) * _eV


def intrinsic_density(temperature, gap, electron_states, hole_states):
    """The electrons, which equal the holes, in a pure semiconductor: sqrt(Nc Nv) e^(-gap / 2kT)."""
    _need("K", temperature=temperature)
    _need("J", gap=gap)
    _need("m^-3", electron_states=electron_states, hole_states=hole_states)
    return sqrt(electron_states * hole_states) * exp(-gap / (2 * _k * temperature))


def doped_electrons(donors, acceptors, intrinsic):
    """The electrons per volume if every dopant gives or takes one and the crystal stays neutral."""
    _need("m^-3", intrinsic=intrinsic)
    _in("m^-3", donors=donors, acceptors=acceptors)
    if donors < 0 * donors or acceptors < 0 * acceptors:
        raise ChemError("the donors and the acceptors cannot be fewer than none")

    # Neutrality, n - p = N_D - N_A, with n p = n_i^2, is a quadratic in n.
    # This is its root above zero.
    net = (donors - acceptors) / 2
    return net + sqrt(net**2 + intrinsic**2)


def _sparse(electrons, holes, intrinsic, electron_states, hole_states):
    """Electrons are fewer than a twentieth of the states of the conduction band, and holes fewer
    than a twentieth of those of the valence band."""
    return (
        _above_zero(electrons, holes, intrinsic, electron_states, hole_states)
        and middle(electrons) * 20 < middle(electron_states)
        and middle(holes) * 20 < middle(hole_states)
    )


@law(
    when=_sparse,
    source="Shockley, Bell Syst. Tech. J. 28, 435 (1949), doi:10.1002/j.1538-7305.1949.tb03645.x",
)
def mass_action(electrons, holes, intrinsic, electron_states, hole_states):
    """Electrons times holes make one number that doping cannot change: n p = n_i².

    More of one means fewer of the other. Where carriers crowd, Pauli's exclusion changes it: at
    a twentieth of the states each carrier density is off by about 2%.
    """
    return agrees(electrons * holes, intrinsic**2)


def thermal_voltage(temperature):
    """The voltage that equals the thermal energy per charge, kT / e."""
    _need("K", temperature=temperature)
    return _k * temperature / _e


def built_in_voltage(temperature, acceptors, donors, intrinsic):
    """The step in potential across a p-n junction, where electrons and holes balance."""
    _need("m^-3", acceptors=acceptors, donors=donors, intrinsic=intrinsic)
    return thermal_voltage(temperature) * log(acceptors * donors / intrinsic**2)


def _doped_but_not_crowded(
    voltage, temperature, acceptors, donors, intrinsic, electron_states, hole_states
):
    """Both sides hold more than 500 n_i dopants, and the donors are fewer than a twentieth of the
    states of the conduction band and the acceptors of the valence band."""
    if not _above_zero(temperature, intrinsic, electron_states, hole_states, acceptors, donors):
        return False
    return (
        min(middle(acceptors), middle(donors)) > 500 * middle(intrinsic)
        and middle(donors) * 20 < middle(electron_states)
        and middle(acceptors) * 20 < middle(hole_states)
    )


@law(
    when=_doped_but_not_crowded,
    source="Shockley, Bell Syst. Tech. J. 28, 435 (1949), doi:10.1002/j.1538-7305.1949.tb03645.x",
)
def junction_voltage(
    voltage, temperature, acceptors, donors, intrinsic, electron_states, hole_states
):
    """Both sides settle to one filling level, so a step of kT ln(N_A N_D / n_i²) divides them.

    Approximate: carriers are taken as sparse, which the range guards, and the carriers that heat
    makes are left out beside the dopants. They make each majority density N (1 + n_i² / N²) and
    so raise the step by kT (ln(1 + n_i² / N_A²) + ln(1 + n_i² / N_D²)), which is under
    kT (n_i² / N_A² + n_i² / N_D²) because ln(1 + x) < x. At 500 n_i that is 4 parts in a million
    of each density and 6e-7 of the step. The formula is held to that whole interval above it, as
    well as to its own rounding: the range alone does not make the two agree.
    """
    formula = built_in_voltage(temperature, acceptors, donors, intrinsic)

    # The carriers of heat only raise the step, by at most this much.
    most = thermal_voltage(temperature) * (intrinsic**2 / acceptors**2 + intrinsic**2 / donors**2)
    unit = Quantity.bounded(exact(0), (0,) * 7, exact(1))
    return agrees(voltage, formula + most / 2 + most / 2 * unit)


def _levels_on_both_sides(temperature, acceptors, donors, electron_states, hole_states, gap):
    """Find the filling level on each side of a junction by bisection, and take the difference.

    The level is where electrons in the conduction band, Nc e^((level - gap) / kT), minus holes in
    the valence band, Nv e^(-level / kT), equal the net doping. Each step is certain.
    """
    kt, top = thermal_voltage(temperature).to("V"), gap.to("eV")

    def level(net):
        """The level, in V above the valence band, where n - p is `net`."""
        low, high = exact("-1/2"), top + exact("1/2")
        for _ in range(30):
            middle = (low + high) / 2
            filled = electron_states * exp((middle - top) / kt)
            emptied = hole_states * exp(-middle / kt)
            low, high = (low, middle) if filled - emptied > net else (middle, high)

        # The level lies in what is left of the interval; the bound covers it.
        return (low + high) / 2 + (high - low) / 2 * Quantity.bounded(exact(0), (0,) * 7, exact(1))

    # The n side holds as many electrons as donors, and the p side as many
    # holes as acceptors.
    return (level(donors) - level(-acceptors)) * quantity("1 V")


def _both_sides_doped(temperature, acceptors, donors, electron_states, hole_states, gap):
    """Both sides hold more than 500 n_i dopants."""
    if not _above_zero(temperature, acceptors, donors, electron_states, hole_states, gap):
        return False
    present = intrinsic_density(temperature, gap, electron_states, hole_states)
    return min(middle(acceptors), middle(donors)) > 500 * middle(present)


# Silicon, to try the junction on: the states per volume of its
# conduction and valence bands, and its gap. Then the dopants of the p side
# and of the n side of a junction.
_SI = (quantity("2.8e25 m^-3"), quantity("1e25 m^-3"), quantity("1.12 eV"))
_P, _N = quantity("1e17 cm^-3"), quantity("1e15 cm^-3")


@reduction(
    of=_levels_on_both_sides,
    when=_both_sides_doped,
    tried=[(_room, _P, _N, *_SI), (quantity("400 K"), _N * 10, _N * 10, *_SI)],
    within=exact("1e-6"),
)
def junction_step(temperature, acceptors, donors, electron_states, hole_states, gap):
    """The step in potential across a junction, from the dopants and the bands alone."""
    present = intrinsic_density(temperature, gap, electron_states, hole_states)
    return built_in_voltage(temperature, acceptors, donors, present)


def _below_the_built_in_step(current, saturation, voltage, temperature, built_in):
    """The forward voltage is below the built-in step, so a barrier is left."""
    return _above_zero(temperature, saturation, built_in) and middle(voltage) < middle(built_in)


@law(
    when=_below_the_built_in_step,
    source="Shockley, Bell Syst. Tech. J. 28, 435 (1949), doi:10.1002/j.1538-7305.1949.tb03645.x",
)
def shockley(current, saturation, voltage, temperature, built_in):
    """The current through a p-n junction is I_s (e^(eV/kT) - 1): tenfold for each 59 mV forward
    at room temperature, and levelling off at -I_s backwards (Shockley).

    Approximate: real diodes bend away from it at large currents, where series resistance
    dominates, and at small ones, where electrons and holes meet inside the junction.
    """
    return agrees(current, saturation * (exp(voltage / thermal_voltage(temperature)) - 1))


def forward_voltage(current, saturation, temperature):
    """The voltage that drives this current forward through the diode."""
    _need("A", current=current, saturation=saturation)
    _need("K", temperature=temperature)
    return thermal_voltage(temperature) * log(current / saturation + 1)


# Silicon, from the Ioffe Institute NSM Archive, http://www.ioffe.ru/SVA/NSM/Semicond/Si/bandstr.html:
# masses 0.98 and 0.19 for the long and short ends of each of 6 valleys, and 0.81 for holes.
_ml, _mt = exact("0.98"), exact("0.19")
_electrons_si = valley_mass(6, _ml, _mt) * _electron.mass
_holes_si = exact("0.81") * _electron.mass


def _silicon_states(temperature):
    """States per volume that heat reaches in silicon: electrons, then holes."""
    return band_states(_electrons_si, temperature), band_states(_holes_si, temperature)


def _silicon_density(temperature):
    """Electrons, or holes, per volume in pure silicon at this temperature."""
    return intrinsic_density(temperature, silicon_gap(temperature), *_silicon_states(temperature))


# A chain to try the laws on: atoms 0.3 nm apart, each with a level at
# -6 eV, and a hop of 1 eV.
_a, _on_site, _hop = quantity("0.3 nm"), quantity("-6 eV"), quantity("1 eV")


@theorem
def bloch_waves_fit_a_ring_and_have_a_cosine_energy():
    """On a ring of 6 atoms each whole turn is a Bloch wave, with the energy of the band. A single
    atom is no Bloch wave, and a wave that does not fit the ring is refused."""
    # The wave numbers of 0 to 5 whole turns around the ring, with their
    # waves and their energies.
    k = [2 * pi * m / (6 * _a) for m in range(6)]
    waves = [bloch_wave(m, 6) for m in range(6)]
    energies = [band_energy(k[m], _a, _on_site, _hop) for m in range(6)]

    # An electron on one atom alone, and nothing on the other five.
    atom = [phase(0)] + [phase(0) * 0] * 5
    return (
        all(
            bloch(w, k[m], _a) and has_energy(w, energies[m], _on_site, _hop)
            for m, w in enumerate(waves)
        )
        and not has_energy(waves[1], energies[2], _on_site, _hop)
        and not bloch(atom, k[1], _a)
        and not bloch(waves[1], k[1] * exact("1.5"), _a)
    )


@theorem
def a_band_is_a_cosine_four_hops_wide_inside_the_first_zone():
    """Benzene is a ring of 6: `conjugation` has the same table of hops and the same levels."""
    # A wave number inside the first zone, and one beyond it.
    k, far = pi / (3 * _a), 7 * pi / (3 * _a)

    # The levels of benzene, in hops, and the band of a ring of 6 at
    # turns 0, 1, 1, 2, 2, and 3.
    levels = _conjugation.ring_levels(6)
    benzene = [band_energy(2 * pi * ((i + 1) // 2) / 6, 1, 0 * _eV, _eV) / _eV for i in range(6)]
    return (
        tight_binding(band_energy(k, _a, _on_site, _hop), k, _a, _on_site, _hop)
        # The wrong sign, or half the width, is false.
        and not tight_binding(_on_site + 2 * _hop * cos(k * _a), k, _a, _on_site, _hop)
        and not tight_binding(_on_site - _hop * cos(k * _a), k, _a, _on_site, _hop)
        and not tight_binding.applies(band_energy(far, _a, _on_site, _hop), far, _a, _on_site, _hop)
        and _matrices.same(_chain_table(6, [exact(1)]), _matrices.Matrix(_conjugation.ring(6)))
        and all(agrees(benzene[i], levels[i]) for i in range(6))
    )


@theorem
def a_band_bottom_acts_like_a_free_electron_of_the_mass_the_hop_sets():
    """A hop of h² / (2 m a²) gives the mass m. In atomic units the lattice with that hop and a
    spacing of 1/20 gives the wave sin(x), which `schrodinger` finds has the energy 1/2 of a free
    electron, an energy within 0.04% of it."""
    # The hop that gives the mass of a free electron, for atoms 0.25 nm apart.
    a, on_site = quantity("0.25 nm"), quantity("0 eV")
    hop = _hbar**2 / (2 * _electron.mass * a**2)
    k, far = 1 / (8 * a), 1 / (2 * a)
    energy = band_energy(k, a, on_site, hop)

    # In atomic units: a spacing of 1/20, the hop for mass 1, and the energy
    # at k = 1 above the bottom of the band, -1 / fine^2.
    fine = exact("1/20")
    rise = band_energy(1, fine, 0, 1 / (2 * fine**2)) + 1 / fine**2
    return (
        agrees(band_mass(hop, a), _electron.mass)
        and agrees(band_mass(hop / 2, a), 2 * _electron.mass)
        and effective_mass(energy, k, a, on_site, hop)
        and not effective_mass(energy * exact("1.2"), k, a, on_site, hop)
        and not effective_mass(energy, k, a, on_site, 2 * hop)
        and not effective_mass.applies(band_energy(far, a, on_site, hop), far, a, on_site, hop)
        and _schrodinger.stationary(_calculus.sine, lambda x: 0, exact("1/2"), [(exact("5/7"),)])
        and abs(rise - exact("1/2")) < exact("2e-4")
    )


@theorem
def odd_cells_conduct_and_even_cells_insulate():
    """Cells of two atoms with unequal hops: 1 and 3 electrons leave a band half full. Electrons
    are fermions, so two fill a level. Equal hops shut the gap, and the rule stands aside."""
    # Hops of 1.5 eV inside a cell and 0.5 eV between cells, with 1 to 4
    # electrons to a cell.
    near, far, counts = quantity("1.5 eV"), quantity("0.5 eV"), (1, 2, 3, 4)
    verdicts = [chain_conducts(n, near, far) for n in counts]
    return (
        verdicts == [True, False, True, False]
        and all(counting(n, near, far, v) for n, v in zip(counts, verdicts, strict=True))
        and not counting(2, near, far, True)
        and not counting(1, near, far, False)
        and agrees(alternating_gap(near, far), quantity("2 eV"))
        and _identical.is_fermion(_electron)
        and not _identical.exclusion([2])
        and conducts(_levels(4, near, far), 3)
        and chain_conducts(2, near, near)
        and not counting.applies(2, near, near, True)
    )


@theorem
def silicon_has_about_ten_billion_carriers_per_cubic_centimetre():
    """Altermatt et al. (2003) measured 9.65e9 at 300 K, as printed by PVEducation, and the Ioffe
    archive gives 1e10. The masses of the archive, 0.98 and 0.19 for six valleys and 0.81 for
    holes, give 8.1e9. Its 1.18 for counting states does include the six valleys, as 6^(2/3) times
    0.36 (which it also lists, per valley); but 0.36 does not follow from 0.98 and 0.19, which give
    0.33 per valley and 1.08 in all. This program uses 1.08.

    Approximate: the model is 16% low. Green (1990) has 3.1e19 states for holes at 300 K and
    1.08e10 carriers. With his states for holes and ours for electrons, the carriers are 2% from
    his value (within 15%, for the bounds), and above Altermatt's later one, which was found anew
    "in view of band-gap narrowing". The hole mass 0.81 is therefore the cause: its states are
    too few for 300 K, and the archive does not say at what temperature it holds.
    """
    # The carriers measured by Altermatt et al., and those of this program.
    found, model, gap = (
        measured("9.65(12)e9 cm^-3", "pveducation-intrinsic-carriers"),
        _silicon_density(_room),
        silicon_gap(_room),
    )

    # Green's states for holes and his carriers, and the carriers that his
    # states for holes give.
    green_states = measured("3.1(1)e19 cm^-3", "green-1990")
    green_carriers = measured("1.08(1)e10 cm^-3", "green-1990")
    nc, nv = _silicon_states(_room)
    with_green = intrinsic_density(_room, gap, nc, green_states)
    return (
        abs(gap - quantity("1.12 eV")) < quantity("0.01 eV")
        and exact("0.1") < 1 - model / found < exact("0.2")
        and abs(2 * model / found - 1) > exact("0.2")
        and abs(valley_mass(6, _ml, _mt) - exact("1.08")) < exact("0.01")
        and abs(valley_mass(6, exact("0.36") ** 3, 1) - exact("1.18")) < exact("0.015")
        and abs(3 / (1 / _ml + 2 / _mt) - exact("0.26")) < exact("0.005")
        and nv < green_states / exact("1.5")
        and abs(with_green / green_carriers - 1) < exact("0.15")
        and abs(model / (sqrt(nc * nv) * _solids.carriers(gap, _room)) - 1) < exact("1e-8")
    )


@theorem
def carriers_rise_with_temperature_as_fitted_to_measurements_from_250_to_340_kelvin():
    """Misiakos and Tsamakis (1993) fitted measurements from 78 to 340 K with
    5.29e19 (T/300)^2.54 e^(-6726/T) cm^-3, as printed by PVEducation. The 1% uncertainty of the
    prefactor is my reading of 'within experimental error', not theirs.

    Approximate: the steepness is 7% off, and the size 12% (250 K) to 18% (340 K) low, for the
    hole mass again. The windows, 8% for the steepness and 8% to 22% for the size, were set around
    these results after they were seen. They notice a change, and are no measure of agreement.
    """

    def shape(t):
        """The fit of Misiakos and Tsamakis at t, without its prefactor."""
        return exp(exact("2.54") * log(t / _room) - 6726 * quantity("1 K") / t)

    cold, hot = quantity("250 K"), quantity("340 K")
    scale = measured("5.29(5)e19 cm^-3", "pveducation-intrinsic-carriers")

    # How much faster the model rises from 250 K to 340 K than the fit does.
    # 1 is just as fast.
    steepness = _silicon_density(hot) / _silicon_density(cold) * shape(cold) / shape(hot)
    return abs(steepness - 1) < exact("0.08") and all(
        exact("0.08") < 1 - _silicon_density(t) / (scale * shape(t)) < exact("0.22")
        for t in (cold, hot)
    )


@theorem
def doping_sets_one_carrier_and_the_mass_action_law_the_other():
    """With 1e16 donors per cm^3 in silicon the electrons equal the donors, and
    n p = n_i^2 leaves under a thousandth of n_i holes. Doping that crowds the
    bands, 1e20, is out of range.
    """
    ni, (nc, nv) = _silicon_density(_room), _silicon_states(_room)

    # Light, medium, and heavy doping, per cubic centimetre.
    donors, acceptors, heavy = (
        quantity("1e16 cm^-3"),
        quantity("1e17 cm^-3"),
        quantity("1e20 cm^-3"),
    )
    electrons = doped_electrons(donors, 0 * donors, ni)
    return (
        abs(electrons / donors - 1) < exact("1e-9")
        and mass_action(electrons, ni**2 / electrons, ni, nc, nv)
        and ni**2 / electrons < ni / 1000
        and doped_electrons(donors, acceptors, ni) < ni / 1000
        # Doping equal to n_i gives n - p = n_i, and n = n_i times the golden
        # ratio.
        and agrees(doped_electrons(ni, 0 * ni, ni) - ni**2 / doped_electrons(ni, 0 * ni, ni), ni)
        and agrees(doped_electrons(ni, 0 * ni, ni), ni * (1 + sqrt(5)) / 2)
        and not mass_action(electrons, ni, ni, nc, nv)
        and not mass_action.applies(heavy, ni**2 / heavy, ni, nc, nv)
        and not mass_action.applies(ni**2 / heavy, heavy, ni, nc, nv)
    )


@theorem
def the_step_across_a_silicon_junction_is_below_the_gap():
    """A silicon junction with 1e17 acceptors and 1e15 donors per cm^3 has a
    step over 0.6 V, but less than the gap. The ranges of the laws and the
    reductions are tried here too.
    """
    ni, (nc, nv), gap = _silicon_density(_room), _silicon_states(_room), silicon_gap(_room)

    # The step found by filling the bands on both sides, without the formula.
    step = junction_step.raw(_room, _P, _N, nc, nv, gap)
    return (
        junction_voltage(step, _room, _P, _N, ni, nc, nv)
        and not junction_voltage(gap / _e, _room, _P, _N, ni, nc, nv)
        and not junction_voltage.applies(step, _room, 1000 * _P, _N, ni, nc, nv)
        and not junction_voltage.applies(step, _room, _N / 100000, _N, ni, nc, nv)
        and quantity("0.6 V") < step < gap / _e
        and junction_step.applies(_room, _P, _N, nc, nv, gap)
        and not junction_step.applies(_room, _N / 1000000, _N, nc, nv, gap)
        and alternating_gap.applies(2 * _hop, _hop)
        and not alternating_gap.applies(_hop, _hop)
        and not alternating_gap.applies(_hop, _hop * exact("1.001"))
        and band_states.applies(_electron.mass, _room)
        and not band_states.applies(_electron.mass, quantity("1 K"))
    )


def _injected_electrons(voltage, temperature, acceptors, electron_states, hole_states, gap):
    """The electrons at the edge of the p side when `voltage` splits the filling levels.

    Holes fill the valence band up to the p side's level, at `kT ln(Nv / N_A)` above its top. A
    forward voltage lifts the level of the electrons by that much over it, and they fill the
    conduction band, `gap` higher, by Boltzmann's factor. It is the band's filling, not Shockley.
    """
    kt = _k * temperature
    holes_level = kt * log(hole_states / acceptors)
    return electron_states * exp((holes_level + _e * voltage - gap) / kt)


@theorem
def a_diode_that_follows_the_injected_electrons_has_ten_times_the_current_for_each_59_millivolts():
    """The thermal voltage is 25.852 mV at 300 K (Wikipedia, Shockley diode equation, worked out
    as kT / e and not measured).

    The current of the diode is taken to follow the electrons that the voltage injects at the edge
    of the p side, over the ones that are there without it: I = I_s (injected / resting - 1),
    which is how Shockley's equation is derived. Here the injected electrons come from filling
    the bands (`_injected_electrons`).

    This is not a test against nature. The ratio injected(V) / injected(0) is e^(eV / kT) whatever
    the bands are, so Shockley's law has to hold, and "tenfold for 59 mV" only repeats kT / e. What
    it does check is the bookkeeping: that the filling of the bands at rest, times N_A, gives
    n_i² by a different route than `intrinsic_density` (the same constants and states, so also
    algebra), and what Shockley's range and the refusals do. No published current and voltage of a
    diode is compared here: a real diode has its own saturation current and an ideality factor
    that this program does not know.
    """
    # A diode with a saturation current of 1 pA and a built-in step of
    # 0.7 V, at 0.45 V forward.
    saturation, built_in, low = quantity("1 pA"), quantity("0.7 V"), quantity("0.45 V")
    vt = thermal_voltage(_room)
    (nc, nv), gap, acceptors = _silicon_states(_room), silicon_gap(_room), _P
    ni = _silicon_density(_room)

    def injected(volts):
        """The electrons at the edge of the p side, at this voltage."""
        return _injected_electrons(volts, _room, acceptors, nc, nv, gap)

    def current(volts):
        """The current, taken to follow injected over resting electrons."""
        return saturation * (injected(volts) / injected(0 * volts) - 1)

    return (
        abs(vt - quantity("25.852 mV")) < quantity("0.001 mV")
        and agrees(injected(0 * low) * acceptors, ni**2)
        and shockley(current(low), saturation, low, _room, built_in)
        # kT ln(10) more, about 59.5 mV, gives ten times the current. Backwards,
        # the current levels off at -I_s.
        and abs(current(low + vt * log(10)) / current(low) - 10) < exact("1e-5")
        and abs(current(quantity("-0.3 V")) + saturation) < saturation / 1000
        and not shockley(2 * current(low), saturation, low, _room, built_in)
        and not shockley(low / quantity("500 ohm"), saturation, low, _room, built_in)
        and not shockley.applies(
            current(3 * built_in / 2), saturation, 3 * built_in / 2, _room, built_in
        )
    )


@theorem
def a_silicon_diode_loses_about_2_millivolts_per_kelvin_at_a_steady_current():
    """Wikipedia, Diode: 'typically -2 mV/°C for silicon diodes'. The saturation current is taken
    to follow n_i², which leaves out how mobility and lifetime change.

    Approximate: -2.26 mV/K at 0.6 V and -1.93 mV/K at 0.7 V at 300 K, so within 0.3 mV/K of the
    round number that Wikipedia gives ("typically"). The window of 0.3 mV/K is not a measured
    error. It was chosen after seeing these two slopes: it is the model's own spread between 0.6 V
    and 0.7 V (0.33 mV/K), and it grows with the voltage (-2.59 mV/K at 0.5 V, -1.59 mV/K at 0.8 V).
    Wikipedia gives no error for its number, so this only shows that the slope is of the right
    size and sign.
    """
    current = quantity("1 mA")

    def at(t, room):
        """The forward voltage at t, with the saturation current `room` at
        300 K scaled as n_i^2.
        """
        return forward_voltage(
            current, room * (_silicon_density(t) / _silicon_density(_room)) ** 2, t
        )

    def slope(volts):
        """The change in forward voltage per kelvin, from 295 K to 305 K,
        for 1 mA at `volts`.
        """
        room = current / (exp(quantity(volts) / thermal_voltage(_room)) - 1)
        return (at(quantity("305 K"), room) - at(quantity("295 K"), room)) / quantity("10 K")

    return all(
        abs(slope(v) + quantity("2 mV/K")) < quantity("0.3 mV/K") for v in ("0.6 V", "0.7 V")
    )


@theorem
def a_range_is_false_for_a_spacing_hop_or_temperature_that_is_not_above_zero():
    """A negative spacing, a hop of zero, a temperature below zero or a cell with no electrons are
    outside every range, and the formulas refuse them: the ranges never raise."""
    # A wave number near the bottom of the band, and the energy of the bottom.
    k, bottom = 1 / (8 * _a), _on_site - 2 * _hop

    # A voltage, a temperature, and the two dopings, to fill in other ranges.
    voltages = (quantity("0.1 V"), _room, _P, _N)
    return (
        tight_binding.applies(bottom, k, _a, _on_site, _hop)
        and not tight_binding.applies(bottom, k, -_a, _on_site, _hop)
        and not tight_binding.applies(bottom, k, _a, _on_site, 0 * _hop)
        and effective_mass.applies(bottom, 0 / _a, _a, _on_site, _hop)
        and effective_mass(bottom, 0 / _a, _a, _on_site, _hop)
        and not effective_mass.applies(bottom, k, _a, _on_site, -_hop)
        and not counting.applies(0, quantity("1.5 eV"), quantity("0.5 eV"), False)
        and not counting.applies(-1, quantity("1.5 eV"), quantity("0.5 eV"), True)
        and not counting.applies(5, quantity("1.5 eV"), quantity("0.5 eV"), True)
        and not alternating_gap.applies(-_hop, 2 * _hop)
        and not band_states.applies(_electron.mass, -_room)
        and not band_states.applies(0 * _electron.mass, _room)
        and not shockley.applies(0, quantity("1 pA"), voltages[0], -_room, quantity("0.7 V"))
        and not shockley.applies(0, 0 * quantity("1 pA"), voltages[0], _room, quantity("0.7 V"))
        and not mass_action.applies(
            -voltages[2], voltages[3], voltages[3], voltages[2] * 100, voltages[2] * 100
        )
    )


@theorem
def a_ring_needs_a_cell_and_a_spacing():
    """A ring with no cell, and a spacing of nothing, are refused, not found to fail."""
    wave = bloch_wave(1, 4)
    return bloch.applies(wave, exact(0), _a) and not any(
        (bloch.applies([], exact(0), _a), bloch.applies(wave, exact(0), 0 * _a))
    )
