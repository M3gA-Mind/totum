"""The equation of the electron at any speed (Dirac).

    i hbar d(psi)/dt = (c alpha . p + beta m c^2) psi

It joins quantum mechanics with special relativity, and three things follow that had to be put
in by hand before: the electron has spin one half, its magnetism is twice what its spin would
suggest, and it has an antiparticle.

Units here have hbar and c equal to 1, so energy, momentum, and mass are all the same kind.
Directions are numbered 0 for time, and 1, 2, 3 for x, y, and z.
"""

_calculus = use("calculus")
_m = use("matrices")
_relativity = use("relativity")
_constants = use("constants")
_counting = use("counting")
_schrodinger = use("schrodinger")
_half = exact("1/2")
_i = amplitude(0, 1)

# The 2 by 2 identity and zero, as amplitudes: the blocks the 4 by 4 matrices
# are made of.
_one, _zero = _m.identity(2) * amplitude(1), _m.identity(2) * amplitude(0)

METRIC = (1, -1, -1, -1)
"""The sign of each direction in a squared interval."""


def _blocks(a, b, c, d):
    """One matrix of four from four matrices of two."""
    top = [x + y for x, y in zip(a.rows, b.rows, strict=True)]
    return _m.Matrix(top + [x + y for x, y in zip(c.rows, d.rows, strict=True)])


# Time's matrix is diag(1, 1, -1, -1); each in space holds a Pauli matrix off
# the diagonal.
gamma = (
    _blocks(_one, _zero, _zero, -_one),
    *(_blocks(_zero, s, -s, _zero) for s in _m.pauli),
)
"""The four matrices of Dirac, one for time and one for each direction in space."""

chirality = gamma[0] @ gamma[1] @ gamma[2] @ gamma[3] * _i
"""Its eigenvalue tells left-handed from right-handed. The weak force acts on left only."""

# The equation in its first form uses beta = gamma_0 and alpha_k = gamma_0
# gamma_k. The spin is half a Pauli matrix, on the upper and the lower pair
# alike.
beta = gamma[0]
alpha = tuple(gamma[0] @ g for g in gamma[1:])
spin_parts = tuple(_blocks(s, _zero, _zero, s) / 2 for s in _m.pauli)

# The 4 by 4 identity and zero, to compare matrices with.
_unit = _m.identity(4) * amplitude(1)
_nothing = _unit * 0


def _four_matrices_of_four(matrices):
    """The argument is four square matrices of four by four."""
    return len(matrices) == 4 and all(
        isinstance(a, _m.Matrix) and a.shape == (4, 4) for a in matrices
    )


@law(
    when=_four_matrices_of_four,
    source=(
        "D. Tong, Lectures on Quantum Field Theory (Cambridge Part III), section 4.1, "
        "eqs (4.13)-(4.15), https://www.damtp.cam.ac.uk/user/tong/qft/qft.pdf"
    ),
)
def clifford_rule(matrices):
    """Any two of the four anticommute, and each squares to plus or minus one.

    This is what makes the square of the equation give E^2 = p^2 + m^2.
    """
    return all(
        # The anticommutator of two, ab + ba, is 2 times the sign of their
        # direction, or zero.
        _m.same(_m.anticommutator(a, b), _unit * (2 * METRIC[j] if j == k else 0))
        for j, a in enumerate(matrices)
        for k, b in enumerate(matrices)
    )


def hamiltonian(momentum, mass_):
    """The matrix of the energy, for a free electron with this momentum in three directions."""
    moving = [a * p for a, p in zip(alpha, momentum, strict=True)]
    return moving[0] + moving[1] + moving[2] + beta * mass_


def slash(vector):
    """A vector of energy and momentum, written as a matrix: the sum of sign, matrix, and part."""
    parts = [g * (s * x) for g, s, x in zip(gamma, METRIC, vector, strict=True)]
    return parts[0] + parts[1] + parts[2] + parts[3]


def electron_state(momentum, mass_, spin):
    """A free electron, as a column. `spin` is a pair: the amplitudes for up and down.

    Its squared size is twice its energy, which is the usual choice.
    """
    # The energy, from E^2 = p^2 + m^2.
    energy = sqrt(sum(p * p for p in momentum) + mass_ * mass_)
    x, y, z = momentum

    # The upper pair is the spin itself; the lower pair is sigma . p times it,
    # over E + m.
    up, down = (s * amplitude(1) for s in spin)
    across = amplitude(x, -y), amplitude(x, y)
    low = (up * z + down * across[0], up * across[1] - down * z)
    scale = energy + mass_
    size = sqrt(scale)
    return _m.column(up * size, down * size, low[0] * (size / scale), low[1] * (size / scale))


_energy = unknown("energy")
_signed_mass = unknown("signed_mass")
_component = unknown("component")
_momentum_term = unknown("momentum_term")
_push = unknown("momentum_over_mass")
_motion = unknown("kinetic_energy_over_mass")
_small = unknown("lower_component_relative_to_upper")


def _dirac_residual(energy, signed_mass, component, momentum_term):
    """Apply E minus the Hamiltonian to one component."""
    return (energy - signed_mass) * component - momentum_term


@law(
    over=(_energy, _signed_mass, _component, _momentum_term),
    agreement=True,
    source="Dirac, The quantum theory of the electron (1928), doi:10.1098/rspa.1928.0023",
    always="The free equation holds at all momenta and both signs of energy.",
)
def dirac_component(energy, signed_mass, component, momentum_term):
    """One real or imaginary component of (c alpha · p + beta m c²) psi = E psi.

    The signed mass is +m on the upper pair and -m on the lower pair. The momentum
    term is the corresponding component of alpha · p applied to the entire spinor.
    """
    return _dirac_residual(energy, signed_mass, component, momentum_term), 0 * momentum_term


def _a_spinor_and_a_momentum(state, energy, momentum, mass_):
    """The state is a column of four amplitudes, and the momentum has three parts."""
    return isinstance(state, _m.Matrix) and state.shape == (4, 1) and len(momentum) == 3


@law(
    when=_a_spinor_and_a_momentum,
    source="Dirac, The quantum theory of the electron (1928), doi:10.1098/rspa.1928.0023",
)
def dirac_equation(state, energy, momentum, mass_):
    """Apply the Dirac equation to every component of a free-particle spinor."""
    moving = hamiltonian(momentum, 0 * mass_) @ state
    residual = [
        [
            _dirac_residual(energy, signed_mass, entry, term)
            for entry, term in zip(row, terms, strict=True)
        ]
        for signed_mass, row, terms in zip(
            (mass_, mass_, -mass_, -mass_), state.rows, moving.rows, strict=True
        )
    ]
    return _m.same(_m.Matrix(residual), state * amplitude(0))


def _slow(push, motion):
    """Positive-energy free waves with momentum magnitude at most mc/10 and (E-mc²)/(mc²) ≥ 0."""
    return push >= 0, push <= 1 / 10, motion >= 0


@law(
    when=_slow,
    over=(_push, _motion),
    context=(_small,),
    from_=[
        (dirac_component, (1 + _motion, 1, 1, _push * _small)),
        (dirac_component, (1 + _motion, -1, _small, _push)),
    ],
    example=[_push == 0, _motion == 0, _small == 0],
)
def schrodinger_limit(push, motion):
    """After removing the rest phase, each spin component has Schrödinger's energy to fourth order.

    Write p for the momentum magnitude in units of mc and K for kinetic energy in units
    of mc². The positive-energy branch is used, with 0 ≤ p ≤ 1/10 and K ≥ 0. In a spin
    basis along the momentum, each helicity block gives K = p r and (2 + K) r = p,
    with r the lower-to-upper amplitude ratio times the sign of helicity. Eliminating r gives
    2K + K² = p² and the Schrödinger energy p²/2 exceeds K by at most p⁴/8.
    Both spin states therefore have the same rest-phase-free free Schrödinger symbol
    p²/2 in the slow limit. The lower amplitudes vanish relative to the upper ones.
    """
    return (push**2 / 2 - motion) ** 2 <= push**8 / 64


# Boundary values of a helicity block. The incident upper component is 1.
_step_ratio = unknown("outgoing_to_incident_spinor_ratio")
_transmission = unknown("transmitted_current_fraction")
_reflected = unknown("reflected_upper_component")
_transmitted = unknown("transmitted_upper_component")
_incident_component = unknown("incident_component")
_reflected_component = unknown("reflected_component")
_transmitted_component = unknown("transmitted_component")

_KLEIN_SOURCE = "Calogeracos and Dombey, https://arxiv.org/abs/quant-ph/9905076, §§1-2"


@law(
    over=(_incident_component, _reflected_component, _transmitted_component),
    source=_KLEIN_SOURCE,
    always="A finite step keeps each component of a Dirac spinor continuous.",
)
def dirac_step_continuity(incident, reflected, transmitted):
    """One component across a finite electrostatic step is continuous."""
    return incident + reflected == transmitted


@law(
    over=(_step_ratio, _transmitted, _transmission),
    source=_KLEIN_SOURCE,
    always="This is the current equation for real spinor coefficients in one helicity block.",
)
def dirac_step_current(ratio, transmitted, transmission):
    """The transmitted current divided by the incident current.

    In the helicity block the velocity matrix swaps the upper and lower components, so
    a real spinor (u, v) carries current 2 u v in units of c. Dividing by the incident
    current leaves the outgoing-to-incident spinor ratio times the squared upper amplitude.
    """
    return transmission == ratio * transmitted**2


def _outgoing_step_modes(ratio, transmission):
    """The outgoing-to-incident spinor ratio is positive for the two positive-current modes."""
    return ratio > 0


def _matched_current(ratio):
    """The numerator and denominator after eliminating the two matched amplitudes."""
    return 4 * ratio, (1 + ratio) ** 2


@law(
    when=_outgoing_step_modes,
    over=(_step_ratio, _transmission),
    context=(_reflected, _transmitted),
    from_=[
        (dirac_step_continuity, (1, _reflected, _transmitted)),
        (dirac_step_continuity, (1, -_reflected, _step_ratio * _transmitted)),
        (dirac_step_current, (_step_ratio, _transmitted, _transmission)),
    ],
    example=[
        _step_ratio == 4,
        _transmission == exact("16/25"),
        _reflected == exact("-3/5"),
        _transmitted == exact("2/5"),
    ],
    agreement=True,
)
def klein_paradox(ratio, transmission):
    """An electrostatic step transmits current even where the transmitted energy is negative.

    With rest energy m in natural units, m < E < V - m on a step of height V. Thus
    V > 2m. The right-moving group velocity on the negative-energy branch requires
    negative momentum. Both lower-to-upper spinor ratios a and b are positive in the
    chosen helicity block. Matching both components gives 1+r=t and a(1-r)=bt, so
    the current ratio is 4κ/(1+κ)² with κ = b/a. This is single-particle step scattering at normal
    incidence and gives no pair-production rate.
    """
    numerator, denominator = _matched_current(ratio)
    return transmission * denominator, numerator


def klein_step_transmission(energy, height, rest):
    """Transmitted over incident Dirac current at a sharp electrostatic step.

    Supply total incident energy, step height and rest energy in the same energy
    units, with m < E < V - m. The two real momentum modes satisfy the Dirac
    dispersion, and their spinor ratios are p/(E_local + m).
    """
    values = (energy, height, rest)
    if not (
        all(
            isinstance(value, int | type(exact(1))) and not isinstance(value, bool)
            for value in values
        )
        or all(
            isinstance(value, Quantity) and value.dimension == quantity("1 J").dimension
            for value in values
        )
    ):
        raise ChemError(
            "give the incident, step and rest energies as numbers or all in energy units"
        )
    if not rest > 0 * rest or not energy > rest:
        raise ChemError("the incident energy must exceed the positive rest energy")
    if not height > energy + rest:
        raise ChemError("the step height must exceed the incident energy plus the rest energy")
    incident = sqrt((energy - rest) / (energy + rest))
    outgoing = sqrt((height - energy + rest) / (height - energy - rest))
    numerator, denominator = _matched_current(outgoing / incident)
    return numerator / denominator


@theorem
def a_supercritical_step_transmits_with_negative_momentum():
    """For m = 3/4, E = 5/4 and V = 5/2, the outgoing mode with p = -1 carries 16/25."""
    m, energy, height = exact("3/4"), exact("5/4"), exact("5/2")
    a, b, transmitted = exact("1/2"), exact(2), exact("16/25")
    return (
        dirac_component(energy, -m, a, 1)
        and dirac_component(energy, m, 1, a)
        and dirac_component(energy - height, -m, b, -1)
        and dirac_component(energy - height, m, 1, -b)
        and klein_paradox(b / a, transmitted)
        and not klein_paradox.applies(-b / a, transmitted)
        and agrees(klein_step_transmission(energy, height, m), transmitted)
    )


def antiparticle_state(state):
    """The same solution seen as an antiparticle: every phase reversed, then mixed by i gamma_2."""
    reversed_ = _m.Matrix([x.conjugate for x in row] for row in state.rows)
    return (gamma[2] * _i) @ reversed_


def bound_energy(n, j, strength):
    """The energy of one electron in the pull of a point charge, as a share of its m c^2.

    `strength` is the fine-structure constant times the number of protons (Sommerfeld, Dirac).
    """
    _counting.no_truth_values(n=n)
    step = j + _half
    if step < 1 or step > n or step % 1:
        raise ChemError("j is a half number below n")
    if not strength < step:
        raise ChemError("the pull is too strong: the equation has no lowest state for a point")
    shrunk = n - step + sqrt(step**2 - strength**2)
    return 1 / sqrt(1 + (strength / shrunk) ** 2)


def _applied(spinor, field, charge_):
    """Apply sigma . (p - q A) to a pair of series in x, y, and z, with a field along z."""

    def push(f, i):
        """The part i of p - q A, applied to one series f."""
        # p is -i times the slope, and A circles the z axis.
        x, y, _ = _PLACE
        potential = (-field * y / 2, field * x / 2, 0 * x)[i]
        return _calculus.derivative(f, i) * (-_i) - potential * f * charge_

    a, b = spinor
    return (
        push(b, 0) + push(b, 1) * (-_i) + push(a, 2),
        push(a, 0) + push(a, 1) * _i - push(b, 2),
    )


# A point at which to expand functions as series in x, y, and z, to the fourth
# order.
_PLACE = _calculus.variables(exact("1/2"), exact("-2/3"), exact(1), order=4)


@theorem
def the_matrices_follow_the_rule():
    """The four matrices obey the Clifford rule; beta with the three alphas does
    not.

    The rule is what makes them Dirac's, so it must be able to fail.
    """
    return clifford_rule(gamma) and not clifford_rule((gamma[0], *alpha))


@theorem
def squaring_the_energy_gives_relativity():
    """H^2 = p^2 + m^2, as in `relativity`, whatever the direction."""
    # Momentum (2, 3, 6) and mass 24 give energy 25, since 4 + 9 + 36 + 576 =
    # 625 = 25^2.
    momentum, mass_ = (exact(2), exact(3), exact(6)), exact(24)
    h = hamiltonian(momentum, mass_)

    # The same numbers with units, for the law of `relativity`: 25^2 = 24^2 +
    # 7^2.
    c = _constants.speed_of_light
    kilogram, push = quantity("24 kg"), quantity("7 kg") * c
    return _m.same(h @ h, _unit * (49 + 576)) and _relativity.energy_momentum(
        25 * quantity("1 kg") * c**2, push, kilogram
    )


@theorem
def half_the_energies_are_negative():
    """Two states of spin at each of +5 and -5. The negative ones led Dirac to the positron."""
    # With p = 3 and m = 4, the energies are +5 and -5, two states of spin each.
    # Count how many levels lie below each mark.
    h = hamiltonian((exact(0), exact(0), exact(3)), exact(4))
    counts = [_m.levels_below(h, exact(e)) for e in ("-5.1", "-4.9", "0.1", "4.9", "5.1")]
    return counts == [0, 2, 2, 2, 4]


@theorem
def moving_electrons_solve_the_equation():
    """A free electron with momentum (2, 3, 6) and mass 24 solves the equation
    at energy 25.

    It does so for spin up, spin down, and a mix, and not at energy 26.
    """
    momentum, mass_ = (exact(2), exact(3), exact(6)), exact(24)
    states = [electron_state(momentum, mass_, s) for s in ((1, 0), (0, 1), (3, _i * 4))]
    return all(dirac_equation(s, exact(25), momentum, mass_) for s in states) and not (
        dirac_equation(states[0], exact(26), momentum, mass_)
    )


@theorem
def the_equation_has_an_antiparticle():
    """Reversing the phases turns a solution for an electron into one with -E and -p.

    Read forwards in time, this is a particle of positive energy and opposite charge.
    """
    momentum, mass_ = (exact(2), exact(3), exact(6)), exact(24)
    state = antiparticle_state(electron_state(momentum, mass_, (3, _i * 4)))
    back = tuple(-p for p in momentum)
    return dirac_equation(state, exact(-25), back, mass_)


@theorem
def spin_alone_is_not_kept_but_its_part_along_the_motion_is():
    """The spin along z can turn into orbit. The spin along the momentum cannot."""
    momentum = (exact(2), exact(3), exact(6))
    h = hamiltonian(momentum, exact(24))

    # The spin along the momentum: p_x s_x + p_y s_y + p_z s_z.
    along = [s * p for s, p in zip(spin_parts, momentum, strict=True)]
    forward = along[0] + along[1] + along[2]
    return _m.same(_m.commutator(h, forward), _nothing) and not _m.same(
        _m.commutator(h, spin_parts[2]), _nothing
    )


@theorem
def the_spin_is_one_half():
    """The square of the spin is s (s + 1) = 3/4.

    `spin_parts` are written down above. What makes them the spin is the theorem before this
    one: only together with the orbit do they give something that the energy keeps.
    """
    x, y, z = spin_parts
    return _m.same(x @ x + y @ y + z @ z, _unit * exact("3/4"))


@theorem
def handedness_is_fixed_only_without_mass():
    """Chirality, left from right, is kept by the energy of a massless particle
    only.

    It squares to one and anticommutes with every gamma; a mass of 1 mixes left
    with right.
    """
    momentum = (exact(2), exact(3), exact(6))
    free, heavy = hamiltonian(momentum, exact(0)), hamiltonian(momentum, exact(1))
    return (
        _m.same(chirality @ chirality, _unit)
        and all(_m.same(_m.anticommutator(chirality, g), _nothing) for g in gamma)
        and _m.same(_m.commutator(chirality, free), _nothing)
        and not _m.same(_m.commutator(chirality, heavy), _nothing)
    )


@theorem
def the_magnetism_of_the_electron_is_twice_what_its_spin_suggests():
    """(sigma . (p - q A))^2 = (p - q A)^2 - q B sigma_z, checked on a wave of no special form.

    The last term is the energy of a magnet with g = 2. An orbit of the same size has g = 1.
    """
    x, y, z = _PLACE
    field, charge_ = exact(5), exact(-1)

    # Two wave parts of no special form, as series around the point.
    a = x**3 * y + z**2 * x * (2 * _i) + 1
    b = y**3 - x * y * z * _i + x * x
    twice = _applied(_applied((a, b), field, charge_), field, charge_)

    def plain(f):
        """(p - q A)^2 applied to f, the energy of motion without any spin."""

        def push(g, i):
            """The part i of p - q A, applied to g, as in `_applied`."""
            potential = (-field * y / 2, field * x / 2, 0 * x)[i]
            return _calculus.derivative(g, i) * (-_i) - potential * g * charge_

        return push(push(f, 0), 0) + push(push(f, 1), 1) + push(push(f, 2), 2)

    # Spin up gains -q B, spin down +q B: the magnet of the spin, with g = 2.
    up = plain(a).value - a.value * (charge_ * field)
    down = plain(b).value + b.value * (charge_ * field)
    return twice[0].value == up and twice[1].value == down


@theorem
def the_lowest_state_in_a_strong_pull_solves_the_equation():
    """With a strength of 3/5 everything is a fraction: the energy is 4/5 of m c^2.

    The wave has two radial parts, r^(4/5) e^(-3r/5) times 1 and -1/3.
    """
    strength, energy = exact("3/5"), exact("4/5")

    def holds(at):
        """Whether the two radial parts solve Dirac's radial equations at the
        distance `at`."""
        (r,) = _calculus.variables(at)
        large = _calculus.exponential(exact("4/5") * _calculus.logarithm(r) - strength * r)
        small = -large / 3

        # The pull of the nucleus, the strength over the distance.
        pull = -strength / at
        slopes = (_calculus.derivative(large, 0).value, _calculus.derivative(small, 0).value)
        return agrees(slopes[0], large.value / at + (energy + 1 - pull) * small.value) and agrees(
            slopes[1], -small.value / at - (energy - 1 - pull) * large.value
        )

    return bound_energy(1, _half, strength) == energy and all(
        holds(exact(at)) for at in ("1/2", "1", "7/3")
    )


@theorem
def weak_pulls_give_back_the_levels_of_schrodinger():
    """The first correction is -(strength^2 / 2 n^2) (1 + strength^2 / n^2 (n / (j+1/2) - 3/4))."""
    # The fine-structure constant, close to 1/137.
    s = exact("1/137")

    def close(n, j):
        """Whether the level (n, j) agrees with the formula to within the sixth
        power."""
        fine = s**2 / n**2 * (n / (j + _half) - exact("3/4"))
        return abs(bound_energy(n, j, s) - 1 + s**2 / (2 * n**2) * (1 + fine)) < s**6

    return close(1, _half) and close(2, _half) and close(2, 3 * _half) and close(3, 5 * _half)


@theorem
def too_many_protons_have_no_lowest_state():
    """For a point charge the equation fails beyond 137 protons. Real nuclei have a size."""
    s = _constants.fine_structure
    return bound_energy(1, _half, 137 * s) > 0 and not 138 * s < 1


@theorem
def slow_electrons_obey_the_equation_of_schrodinger():
    """An on-shell slow electron obeys the error bound and a faster one is outside its range."""
    push, motion = exact("42/440"), exact("2/440")
    state = electron_state((exact(0), exact(0), push), exact(1), (1, 0))
    return (
        dirac_equation(state, 1 + motion, (exact(0), exact(0), push), exact(1))
        and _schrodinger.stationary(
            lambda x: _calculus.sine(push * x), lambda x: 0, push**2 / 2, [(exact(1),)]
        )
        and schrodinger_limit(push, motion)
        and not schrodinger_limit.applies(exact("1/9"), motion)
    )


@theorem
def the_dirac_checks_need_four_matrices_and_a_column_of_four():
    """Three matrices, a column of two, and a momentum of two parts are refused, not found false."""
    momentum, mass_ = (exact(2), exact(3), exact(6)), exact(24)
    state = electron_state(momentum, mass_, (1, 0))
    return (
        clifford_rule.applies(gamma)
        and not clifford_rule.applies(gamma[:3])
        and not clifford_rule.applies((*gamma[:3], _m.identity(2)))
        and dirac_equation.applies(state, exact(25), momentum, mass_)
        and not dirac_equation.applies(_m.column(1, 0), exact(25), momentum, mass_)
        and not dirac_equation.applies(state, exact(25), momentum[:2], mass_)
    )
