"""Free fall as rates of change of four coordinates and their covariant momenta.

The clock is the affine parameter, which is proper time for a massive body with momentum per
unit mass. Coordinate time is one of the four variables. All entries are plain numbers in
units where G = c = 1. Use a smooth metric where its entries exist and its determinant is
nonzero. Conservation holds while the path stays in that chart.
"""

_einstein = use("einstein_equations")
_hamilton = use("hamiltonian_motion").hamilton
_axes = range(4)


def mass_shell(metric, coordinates, momenta):
    """Return the squared length of the momentum, using the inverse metric.

    Give a metric function of four coordinates, returning a symmetric 4 by 4 table of exact
    rational numbers and formulas. The current assumptions must establish symmetry and a
    nonzero determinant. For rates, the metric entries must also be differentiable by Totum.
    """
    if len(coordinates) != 4 or len(momenta) != 4:
        raise ChemError("give four coordinates and four covariant momenta")
    if not callable(metric):
        raise ChemError("give a metric function of the four coordinates")
    table = metric(*coordinates)
    if isinstance(table, Matrix):
        table = table.rows
    if (
        not isinstance(table, (list, tuple))
        or len(table) != 4
        or any(not isinstance(row, (list, tuple)) or len(row) != 4 for row in table)
    ):
        raise ChemError("the metric must return a 4 by 4 table")
    covariant = matrix(*table)
    for a in _axes:
        for b in range(a):
            same = covariant.rows[a][b] == covariant.rows[b][a]
            if not (same if isinstance(same, bool) else same.holds()):
                raise ChemError("the metric must be symmetric in the current assumptions")
    factors = getattr(metric, "_determinant_factors", None)
    raised = (
        _einstein.inverse_metric(covariant.rows, factors(*coordinates))
        if factors is not None
        else inverse(covariant).rows
    )
    return sum(raised[a][b] * momenta[a] * momenta[b] for a in _axes for b in _axes)


def rates(metric, coordinates, momenta):
    """Return coordinate rates followed by momentum rates, as (unknown, rate) pairs.

    Give four distinct coordinate unknowns and four distinct covariant momentum unknowns.
    Hamilton's equations take slopes of half the squared momentum length. The rates share
    one affine clock. If a claim mentions the affine parameter itself, add (parameter, 1).
    """
    return _rates_from_shell(mass_shell(metric, coordinates, momenta), coordinates, momenta)


def _rates_from_shell(shell, coordinates, momenta):
    """Differentiate the Hamiltonian once the squared momentum length is known."""
    # Let the motion machinery check that the phase variables have separate rates.
    change(0, [(variable, 0) for variable in (*coordinates, *momenta)])
    return _hamilton(shell / exact(2), coordinates, momenta)


def _phase_space():
    """Coordinates and covariant momenta in the black hole charts."""
    names = ("t", "r", "u", "phi")
    return tuple(unknown(name) for name in names), tuple(unknown("p_" + name) for name in names)


@theorem
def schwarzschild_keeps_energy_angular_momentum_and_mass_shell():
    """Every free path in the Schwarzschild exterior keeps -p_t, p_phi and its mass shell.

    The mass is positive, the radius exceeds twice the mass, and -1 < u < 1 excludes the polar
    axis in this chart. The four momenta may start anywhere.
    """
    coordinates, momenta = _phase_space()
    _, r, u, _ = coordinates
    p_t, _, _, p_phi = momenta
    mass = unknown("mass", above=0)
    metric = _einstein.kerr(mass, 0)
    with given(r > 2 * mass, u > -1, u < 1):
        motion = rates(metric, coordinates, momenta)
        shell = mass_shell(metric, coordinates, momenta)
        return (
            show(change(-p_t, motion) == 0)
            and show(change(p_phi, motion) == 0)
            and show(change(shell, motion) == 0)
        )


def carters_constant(mass, spin, coordinates, momenta):
    """Return Carter's Q for Kerr, with coordinates (t, r, u, phi) and u = cos(theta).

    Give covariant momenta in coordinate order. Use G = c = 1 and the subextremal exterior
    with M > 0, a^2 < M^2, r > M, Δ = r^2 - 2 M r + a^2 > 0, and -1 < u < 1.
    The squared rest mass in Carter's formula is minus the squared momentum length.
    Source: Carter, Phys. Rev. 174, 1559 (1968), equations (49) and (56).
    """
    _, _, u, _ = coordinates
    p_t, _, p_u, p_phi = momenta
    shell = mass_shell(_einstein.kerr(mass, spin), coordinates, momenta)
    side = 1 - u**2
    return side * p_u**2 + u**2 * (p_phi**2 / side - spin**2 * (p_t**2 + shell))


def discover_carters_constant(mass, spin, coordinates, momenta):
    """Search for the angular invariant of Kerr in the same chart as carters_constant.

    Give four coordinate unknowns and four covariant momentum unknowns. Search five individual
    terms with freely chosen coefficients. The result is a list of formulas from kept, up to
    sign and the convention of including the square of axial angular momentum.
    """
    _, _, u, _ = coordinates
    p_t, p_r, p_u, p_phi = momenta
    shell = mass_shell(_einstein.kerr(mass, spin), coordinates, momenta)
    motion = _rates_from_shell(shell, coordinates, momenta)
    side = 1 - u**2
    spin_latitude = spin**2 * u**2
    parts = [p_r**2, side * p_u**2, p_phi**2 / side]
    # A fixed zero spin makes the last two parts vanish identically.
    if spin_latitude.top:
        parts.extend([spin_latitude * p_t**2, spin_latitude * shell])
    return kept(motion, made_of=parts, factors=1)


@theorem
def carters_constant_is_kept_for_every_start():
    """Every Kerr geodesic keeps Carter's Q while it stays in the subextremal exterior chart.

    The mass M is positive and the spin a satisfies a^2 < M^2. The radius satisfies r > M
    and Δ > 0, outside the outer horizon. The polar axis is excluded by -1 < u < 1.
    The four initial momenta are arbitrary, so this includes massive bodies and light.
    """
    coordinates, momenta = _phase_space()
    _, r, u, _ = coordinates
    mass, spin = unknown("M", above=0), unknown("a")
    with given(
        spin**2 < mass**2,
        r > mass,
        r**2 - 2 * mass * r + spin**2 > 0,
        u > -1,
        u < 1,
        example=[mass == 2, spin == 1, r == 5, u == 0],
    ):
        motion = rates(_einstein.kerr(mass, spin), coordinates, momenta)
        constant = carters_constant(mass, spin, coordinates, momenta)
        return show(change(constant, motion) == 0)
