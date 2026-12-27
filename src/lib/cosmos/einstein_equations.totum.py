"""Gravity as curved spacetime, checked by working out the curvature itself (Einstein, 1915).

A spacetime is a table of 4 by 4 numbers at each event, the metric, which says how far apart
two neighbours are. Its slopes give the paths of falling things, and the slopes of those give
the curvature. Here the curvature is computed exactly, with fractions and no rounding. A solution
found by someone else can then be tested against the equation itself.

An event may be four numbers, and then the curvature is a table of numbers there. It may also be
four unknowns, made by `unknown`, and then it is a table of formulas in the coordinates, and a
claim about it holds at every event that the unknowns may be. `given` says which events: a metric
may break down at some, such as the horizon, and a claim is refused where it does. The same code
works the tensors out in both cases. For formulas, `partial` takes the slopes of field
applications and `change` takes the others. For numbers, `calculus` gives the slopes.

Lengths, times, and masses are all plain numbers, in units where G = c = 1, so that a proof for
every event needs no measured constant. The second coordinate angle is replaced by its cosine,
which turns every metric here into fractions.
"""

_calculus = use("calculus")

# The four directions: time and three of space.
_ALL = range(4)


def flat(t, x, y, z):
    """Spacetime without gravity."""
    return [[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]


def kerr(mass_, turn, stretch=0):
    """Outside a mass that turns: `turn` is its angular momentum divided by its mass (Kerr, 1963).

    Without turning it is the metric of Schwarzschild. `stretch` is a cosmological constant, and
    may be used only when nothing turns.
    """
    if not _is_zero(stretch) and not _is_zero(turn):
        raise ChemError("give either a turn or a cosmological constant, not both")

    return _rotating_metric(mass_, turn, 0, stretch)


def kerr_newman(mass_, turn, charge_):
    """Outside a turning mass with electric charge (Newman et al., 1965).

    The sign of the charge does not change the metric. The field is given by `rotating_field`.
    Source: Newman et al., J. Math. Phys. 6, 918 (1965), doi:10.1063/1.1704351.
    """
    return _rotating_metric(mass_, turn, charge_, 0)


def _rotating_metric(mass_, turn, charge_, stretch):
    """The common metric for Kerr, Kerr-Newman, and nonrotating Kottler."""

    def metric(t, r, u, angle):
        """The metric at an event: time, distance, cosine u, and angle."""
        around = r**2 + turn**2 * u**2

        # `around` and `edge` are the Sigma and Delta of Kerr's metric.
        pull = 2 * mass_ * r - charge_**2
        edge = r**2 + turn**2 - pull - stretch * r**4 / exact(3)
        side = 1 - u**2

        # How the turning drags time along the angle round.
        drag = -turn * side * pull / around
        return [
            [-1 + pull / around + stretch * r**2 / exact(3), 0, 0, drag],
            [0, around / edge, 0, 0],
            [0, 0, around / side, 0],
            [drag, 0, 0, side * (r**2 + turn**2 - turn * drag)],
        ]

    if _is_zero(stretch):

        def determinant_factors(t, r, u, angle):
            """Factors of the time and azimuth block determinant, -Δ (1 - u^2)."""
            edge = r**2 + turn**2 - 2 * mass_ * r + charge_**2
            return {(0, 3): (-edge, 1 - u**2)}

        metric._determinant_factors = determinant_factors
    return metric


def static_spherical(time_factor, radial_factor):
    """A static spherical metric in areal radius, with g_tt = -A(r) and g_rr = 1/F(r)."""

    def metric(t, r, u, angle):
        """The metric in time, areal radius, cosine of polar angle, and azimuth."""
        side = 1 - u**2
        return [
            [-time_factor(r), 0, 0, 0],
            [0, 1 / radial_factor(r), 0, 0],
            [0, 0, r**2 / side, 0],
            [0, 0, 0, r**2 * side],
        ]

    return metric


def charged(mass_, charge_):
    """Outside a mass with electric charge (Reissner and Nordstrom)."""

    def metric(t, r, u, angle):
        """The metric at an event: time, distance, cosine u, and angle."""
        f = 1 - 2 * mass_ / r + charge_**2 / r**2
        return [
            [-f, 0, 0, 0],
            [0, 1 / f, 0, 0],
            [0, 0, r**2 / (1 - u**2), 0],
            [0, 0, 0, r**2 * (1 - u**2)],
        ]

    return metric


def coulomb(charge_):
    """The electric field of a charge, as the table of its field (Faraday's): E = charge / r^2.

    A function of the event, as a metric is. With the time down and the distance down, the entry
    is minus the field strength, and the other entries are zero.
    """

    def field(t, r, u, angle):
        """The field at an event: time, distance, cosine u, and angle."""
        push = -charge_ / r**2
        return [[0, push, 0, 0], [-push, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]

    return field


def rotating_field(turn, charge_):
    """The field F = dA of a rotating charge, with both indices down.

    The potential is A = -(Q r / Σ)(dt - a (1 - u^2) dφ), where Σ = r^2 + a^2 u^2.
    The components below take its derivatives along r and u.
    """

    def field(t, r, u, angle):
        """The field at an event in the coordinates of `kerr_newman`."""
        around = r**2 + turn**2 * u**2
        tr = charge_ * (turn**2 * u**2 - r**2) / around**2
        tu = -2 * charge_ * r * turn**2 * u / around**2
        rp = turn * (1 - u**2) * tr
        up = -2 * charge_ * r * turn * u * (r**2 + turn**2) / around**2
        return [[0, tr, tu, 0], [-tr, 0, 0, rp], [-tu, 0, 0, up], [0, -rp, -up, 0]]

    return field


def expanding(size):
    """Flat space that grows. `size` is a function of time, counted in steps of `size` itself."""

    def metric(t, x, y, z):
        """The metric at an event: every entry grows with the size squared."""
        s = size(t) ** 2
        return [[-s, 0, 0, 0], [0, s, 0, 0], [0, 0, s, 0], [0, 0, 0, s]]

    return metric


def wave(shape):
    """A gravitational wave of any shape and any strength that moves along z (Brinkmann)."""

    def metric(t, x, y, z):
        """The metric at an event: the wave stretches x and squeezes y."""
        h = shape(t - z) * (x**2 - y**2)
        return [[-1 + h, 0, 0, -h], [0, 1, 0, 0], [0, 0, 1, 0], [-h, 0, 0, 1 + h]]

    return metric


def _is_zero(x):
    """Whether an entry is the number 0, written out or left over when a formula cancelled.

    A formula that may be zero somewhere is not: only an entry that is zero at every event allows
    a shortcut, and treating any other as zero would give a wrong inverse.
    """
    return not x.top if isinstance(x, Unknown) else x == 0


def _determinant(rows):
    """The determinant of a table of fractions or formulas, along its first row.

    No division is made, so a table of formulas gives a formula that is one product and sum of
    its entries. Entries that are zero are left out.
    """
    if not rows:
        return exact(1)
    total = exact(0)
    for j, x in enumerate(rows[0]):
        if not _is_zero(x):
            rest = [row[:j] + row[j + 1 :] for row in rows[1:]]
            total = total + (-1) ** j * x * _determinant(rest)
    return total


def _blocks(table):
    """The sets of directions that the entries of the table tie together.

    A diagonal metric falls into four blocks of one, and Kerr's into three: one for time and
    the angle round, and one each for the other directions.
    """
    blocks = []
    for i in range(len(table)):
        tied = [
            b
            for b in blocks
            if any(not _is_zero(table[i][j]) or not _is_zero(table[j][i]) for j in b)
        ]
        merged = sorted([i, *(j for b in tied for j in b)])
        blocks = [b for b in blocks if b not in tied] + [merged]
    return blocks


def inverse_metric(table, determinant_factors):
    """The inverse of a table of fractions or formulas, block by block, from its cofactors.

    Each cofactor is divided by its block determinant. If the metric supplies factors, their
    product is checked against the computed determinant before dividing. Keeping those factors
    separate avoids a search for the sign of a large expanded polynomial. The message names
    any block whose determinant may be zero. Elimination on formulas would divide by a pivot of its
    choice, such as the time entry of Kerr, which is zero at the stationary limit where the metric
    is still invertible.
    """
    size = len(table)
    inverse = [[exact(0)] * size for _ in range(size)]
    for block in _blocks(table):
        rows = [[table[i][j] for j in block] for i in block]
        det = _determinant(rows)
        if tuple(block) in determinant_factors:
            first, second = determinant_factors[tuple(block)]
            if not (det == first * second):
                raise ChemError(f"the supplied determinant for directions {block} is wrong")
            factors = (first, second)
        else:
            factors = (det,)
        for a, i in enumerate(block):
            for b, j in enumerate(block):
                # The entry (i, j) of the inverse is the cofactor of (j, i) over the determinant.
                cut = [r[:a] + r[a + 1 :] for k, r in enumerate(rows) if k != b]
                cofactor = (-1) ** (a + b) * _determinant(cut)
                for factor in factors:
                    cofactor = _divided(cofactor, factor, block)
                inverse[i][j] = cofactor
    return inverse


def _divided(cofactor, det, block):
    """A cofactor over the determinant of its block, or the refusal to divide by zero."""
    if not isinstance(det, Unknown) and det == 0:
        raise ChemError(
            f"the metric has no inverse here: the block of directions {block} has determinant 0"
        )
    try:
        return cofactor / det
    except ChemError as error:
        raise ChemError(
            f"the metric has no inverse where its determinant may be zero: directions {block} "
            f"have determinant {det}. {error}"
        ) from error


def _by(x, coordinate):
    """The slope of a formula along a coordinate that is an unknown."""
    if isinstance(x, Unknown):
        return partial(x, coordinate) if x.has_field else change(x, [(coordinate, 1)])
    return exact(0)


def _slope(x, *by):
    """A slope of one entry of the metric. Plain numbers in it are the same everywhere."""
    if hasattr(x, "order"):
        return _calculus.derivative(x, *by).value
    return exact(0) if by else exact(1) * x


def _slopes(table_of, event, twice):
    """A table of the event, its slopes along each direction, and if asked the slopes of those.

    `table_of` takes the four coordinates, as the metric does. For unknowns the slopes are
    taken of formulas, and for numbers of a series that carries them, and nothing after this
    depends on which. The slope along `e` of the entry `(m, c)` is `first[e][m][c]`, and along
    `e` and then `f` it is `second[e][f][m][c]`.
    """
    if all(isinstance(x, Unknown) for x in event):
        table = table_of(*event)
        at = [list(row) for row in table]
        first = [[[_by(x, event[e]) for x in row] for row in table] for e in _ALL]
        second = None
        if twice:
            second = [
                [[[_by(x, event[f]) for x in row] for row in first[e]] for f in _ALL] for e in _ALL
            ]
        return at, first, second
    table = table_of(*_calculus.variables(*event, order=2 if twice else 1))
    at = [[_slope(x) for x in row] for row in table]
    first = [[[_slope(x, e) for x in row] for row in table] for e in _ALL]
    second = None
    if twice:
        second = [[[[_slope(x, e, f) for x in row] for row in table] for f in _ALL] for e in _ALL]
    return at, first, second


def _raise_turning(inverse, turning):
    """Raise the first index of the first-kind connection."""
    return [
        [[sum(inverse[n][m] * turning[m][b][c] for m in _ALL) for c in _ALL] for b in _ALL]
        for n in _ALL
    ]


def _riemann_tensor(second, turning, raised):
    """Build the all-down tensor from the second metric derivatives and the connection."""

    def riemann(a, b, c, d):
        """One entry of the Riemann curvature, with every index down."""
        bent = second[b][c][a][d] + second[a][d][b][c]
        bent = bent - second[a][c][b][d] - second[b][d][a][c]
        turned = sum(
            raised[n][b][c] * turning[n][a][d] - raised[n][b][d] * turning[n][a][c] for n in _ALL
        )
        return bent * exact("1/2") + turned

    return [[[[riemann(a, b, c, d) for d in _ALL] for c in _ALL] for b in _ALL] for a in _ALL]


class _Contractions:
    """Curvature contractions, worked out with the arithmetic of the tensor entries."""

    def __init__(self, metric, inverse, riemann):
        """Keep the entries and defer the contractions until they are requested."""
        self.metric = metric
        self.inverse = inverse
        self.riemann = riemann
        self._ricci = None
        self._scalar = None
        self._einstein = None

    @property
    def ricci(self):
        """The Ricci curvature: Riemann averaged over directions. Worked out on first use."""
        if self._ricci is None:
            self._ricci = [
                [
                    sum(self.inverse[a][c] * self.riemann[a][b][c][d] for a in _ALL for c in _ALL)
                    for d in _ALL
                ]
                for b in _ALL
            ]
        return self._ricci

    @property
    def scalar(self):
        """The trace of the Ricci curvature. Worked out on first use."""
        if self._scalar is None:
            self._scalar = sum(self.inverse[a][b] * self.ricci[a][b] for a in _ALL for b in _ALL)
        return self._scalar

    @property
    def einstein(self):
        """What matter sets (Einstein). Worked out on first use."""
        if self._einstein is None:
            at = self.metric
            self._einstein = [
                [self.ricci[a][b] - self.scalar * at[a][b] * exact("1/2") for b in _ALL]
                for a in _ALL
            ]
        return self._einstein


def _curvature_inputs(metric, event):
    """Work out the inverse metric, the first-kind connection and the second derivatives."""
    event = [exact(x) if isinstance(x, (int, str)) else x for x in event]
    unknowns = [isinstance(x, Unknown) for x in event]
    if any(unknowns) and not all(unknowns):
        raise ChemError(
            "an event is four numbers or four unknowns, not a mix: make an unknown also for "
            "each direction that the metric does not depend on"
        )

    # The metric, and its slopes along each direction, once and twice.
    at, first, second = _slopes(metric, event, True)
    factors = getattr(metric, "_determinant_factors", None)
    inverse = inverse_metric(at, factors(*event) if factors else {})

    # How falling things turn, with every index down (Christoffel).
    turning = [
        [[(first[b][m][c] + first[c][m][b] - first[m][b][c]) / 2 for c in _ALL] for b in _ALL]
        for m in _ALL
    ]

    return event, at, inverse, turning, second


class Curvature(_Contractions):
    """Everything about the curvature of a metric at one event, or at every event.

    The event is four numbers, and then each entry is a number. Or it is four unknowns, and then
    each is a formula in them: give an unknown also for a direction that the metric does not use,
    such as time for a metric that stays the same. Four of one kind are needed, as a slope along a
    number cannot be taken. Formula entries may include field applications with two continuous
    derivatives. The metric must be invertible on the given domain.
    """

    def __init__(self, metric, event):
        """Work out the slopes of the metric, and from them the curvature."""
        self.event, at, inverse, self.turning, second = _curvature_inputs(metric, event)
        self.paths = _raise_turning(inverse, self.turning)
        super().__init__(at, inverse, _riemann_tensor(second, self.turning, self.paths))

    @staticmethod
    def values_and_first_coefficients(metric, event, by):
        """Give the curvature as pairs: its value at zero and its coefficient of `by`.

        Give a metric that depends on one real unknown `by`, which has zero inside its bounds,
        and four unknowns as the event. Each entry of the result is what `first_order(formula,
        by, factored=True)` gives: a `.value` and a `.coefficient` at `by = 0`, which the
        checker replays with the sum and product rules.

        This runs the same functions as `Curvature(metric, event)` on the same inputs: the
        slopes of the metric, the inverse, the connection, the Riemann formula and the
        contractions. It differs only in that each metric, inverse, connection and second
        derivative entry is first lifted to a pair, so every product is of pairs. Nothing
        checks that the pairs agree with `first_order` of the entries of `Curvature(...)`: a
        program that needs that compares them entry by entry, as `linear_gravity` does for the
        independent Riemann entries.
        """
        _, at, inverse, turning, second = _curvature_inputs(metric, event)

        def lift(table):
            """Lift each operand before doing curvature products."""
            return [[first_order(value, by, factored=True) for value in row] for row in table]

        at, inverse = lift(at), lift(inverse)
        turning = [lift(plane) for plane in turning]
        second = [[lift(plane) for plane in by_axis] for by_axis in second]
        return _Contractions(
            at, inverse, _riemann_tensor(second, turning, _raise_turning(inverse, turning))
        )

    @property
    def strength(self):
        """The Kretschmann scalar, formed by contracting Riemann with itself.

        The contraction uses the inverse metric at a numeric or symbolic event.
        A nonflat spacetime can have zero Kretschmann scalar.
        """
        g = self.inverse

        # Only the entries of the inverse metric that are not zero.
        links = [(a, b, g[a][b]) for a in _ALL for b in _ALL if not _is_zero(g[a][b])]
        return sum(
            self.riemann[a][b][c][d] * self.riemann[e][f][h][k] * p * q * r * s
            for a, e, p in links
            for b, f, q in links
            for c, h, r in links
            for d, k, s in links
            if not _is_zero(self.riemann[a][b][c][d]) and not _is_zero(self.riemann[e][f][h][k])
        )


def _nothing(table):
    """Whether every entry of a table is zero."""
    return all(x == 0 for row in table for x in row)


@law(
    always=(
        "Einstein's equation is local: a curvature exists only where the metric is smooth with "
        "an inverse, and the law holds at every such event."
    ),
    source=(
        "Carroll, Lecture Notes on General Relativity, arXiv:gr-qc/9712019, chapter 4, "
        "Gravitation, Einstein's equation in vacuum"
    ),
)
def empty_space(curvature):
    """Without matter the averaged curvature vanishes: R_ab = 0. Tides remain."""
    return _nothing(curvature.ricci)


def _static_spherical_vacuum(time_factor, radial_factor, t, r, u, angle, reference):
    """Exact rational static spherical profiles with positive radii and time and inverse radial
    factors, away from the polar axes, and zero Ricci curvature as an identity in radius.
    """
    if not isinstance(r, Unknown):
        return False
    if not (
        r > 0
        and reference > 0
        and u > -1
        and u < 1
        and time_factor(r) > 0
        and radial_factor(r) > 0
        and time_factor(reference) > 0
        and radial_factor(reference) > 0
    ):
        return False
    found = Curvature(static_spherical(time_factor, radial_factor), (t, r, u, angle))
    # A nonzero rational numerator cannot vanish on an open chart.
    return all(_is_zero(x) for row in found.ricci for x in row)


@law(
    when=_static_spherical_vacuum,
    source=(
        "Carroll, Lecture Notes on General Relativity, arXiv:gr-qc/9712019, chapter 7, "
        "Birkhoff's theorem"
    ),
)
def birkhoff_static_vacuum(time_factor, radial_factor, t, r, u, angle, reference):
    """Birkhoff's static spherical vacuum converse, in areal radius.

    Give single radial formulas A = -g_tt and F = 1/g_rr, a symbolic event, and a reference radius
    in the same connected static chart. The callables must express the same formulas at both radii.
    The mass r(1 - F)/2 and clock normalization A/F equal their values at the reference.
    This fixes both metric coefficients to Schwarzschild's, up to a constant rescaling of time.

    The vacuum Einstein equations give zero radial derivatives of r(1 - F)
    and A/F, as `static_spherical_curvature_controls_the_two_constants` checks.
    The mean value theorem then makes both constant on a connected static chart. A named
    derivation over arbitrary profiles remains open: `from_=` cannot bind formula-valued
    premises and require vacuum throughout an interval (see #321).
    See the static part of the derivation in Oregon State's Geometry of General Relativity,
    https://sites.science.oregonstate.edu/physics/coursewikis/GGR/book/ggr/birkhoff.
    """
    f, f_ref = radial_factor(r), radial_factor(reference)
    mass_gap = r * (1 - f) - reference * (1 - f_ref)
    clock_gap = time_factor(r) * f_ref - time_factor(reference) * f
    return mass_gap**2 + clock_gap**2 == 0


@law(
    always=(
        "Every entry of the Riemann tensor is a coordinate expression at one event, and flat "
        "space has all of them zero in any coordinates."
    ),
    source=(
        "Carroll, Lecture Notes on General Relativity, arXiv:gr-qc/9712019, chapter 3, "
        "Curvature, the Riemann tensor vanishes exactly when space is flat"
    ),
)
def has_no_curvature(curvature):
    """Without curvature every entry of the Riemann tensor is zero, in any coordinates."""
    return all(x == 0 for a in curvature.riemann for b in a for c in b for x in c)


@law(
    always=(
        "With a cosmological constant and no matter, Einstein's equation gives the trace at "
        "every event of a smooth metric (Kottler)."
    ),
    source=(
        "Kottler (1918), doi:10.1002/andp.19183611402, and Carroll, Lecture Notes on "
        "General Relativity, arXiv:gr-qc/9712019, chapter 4, the cosmological constant"
    ),
)
def dark_energy_curves_space(curvature, stretch):
    """With a cosmological constant L and no matter, R_ab = L g_ab, and so R = 4 L (Kottler).

    Where L is an unknown the last comparison, the trace, is given back as a claim, for `show` to
    prove with what `given` says about the event. The sixteen before it are proved by the law.
    """
    return all(
        curvature.ricci[a][b] == stretch * curvature.metric[a][b] for a in _ALL for b in _ALL
    ) and (curvature.scalar == 4 * stretch)


@law(
    always=(
        "Maxwell's equations are local and take the same form at every event of a smooth "
        "metric, with the connection corrected for the curved paths."
    ),
    source=(
        "Carroll, Lecture Notes on General Relativity, arXiv:gr-qc/9712019, chapter 4, "
        "Gravitation, Maxwell's equations in curved spacetime"
    ),
)
def field_obeys_maxwell(curvature, field):
    """Maxwell's equations on the curved background: dF = 0 and the divergence of F is zero.

    `field` takes the event as a metric does, and gives the table F_ab of the field with both
    indices down. The first holds if the three slopes F_bc, F_ca, F_ab, turned round, cancel. For
    the second, the slopes are corrected for the turning of the paths, which is `paths`.
    """
    at, slope, _ = _slopes(field, curvature.event, False)
    closed = all(
        slope[e][b][c] + slope[b][c][e] + slope[c][e][b] == 0
        for e in _ALL
        for b in _ALL
        for c in _ALL
    )
    return closed and all(
        sum(
            curvature.inverse[e][b]
            * (
                slope[e][b][c]
                - sum(curvature.paths[p][e][b] * at[p][c] for p in _ALL)
                - sum(curvature.paths[p][e][c] * at[b][p] for p in _ALL)
            )
            for e in _ALL
            for b in _ALL
        )
        == 0
        for c in _ALL
    )


@law(
    always=(
        "Einstein's equation with the stress of an electromagnetic field holds at every event "
        "of a smooth metric, in units with G = c = 1."
    ),
    source=(
        "Carroll, Lecture Notes on General Relativity, arXiv:gr-qc/9712019, chapter 4, "
        "Gravitation, Einstein's equation with the stress of matter"
    ),
)
def field_curves_space(curvature, field):
    """An electromagnetic field curves space: G_ab = 8 pi T_ab, with T_ab the stress of the field.

    The stress is (F_ac F_b^c - g_ab F_cd F^cd / 4) / 4 pi, in units with G = c = 1 and the charge
    in Gaussian ones. To stay with fractions, the 8 pi goes to the other side: this compares G_ab
    with 2 (F_ac F_b^c - g_ab F_cd F^cd / 4). A field with no energy curves nothing, and then this
    is the empty space of `empty_space`.
    """
    at, _, _ = _slopes(field, curvature.event, False)
    g, inverse = curvature.metric, curvature.inverse

    # F with its second index up, and then both, for the size F_ac F^ac of the field.
    mixed = [[sum(inverse[c][d] * at[b][d] for d in _ALL) for c in _ALL] for b in _ALL]
    both = [[sum(inverse[a][e] * mixed[e][c] for e in _ALL) for c in _ALL] for a in _ALL]
    size = sum(at[a][c] * both[a][c] for a in _ALL for c in _ALL)
    return all(
        curvature.einstein[a][b]
        == 2 * (sum(at[a][c] * mixed[b][c] for c in _ALL) - g[a][b] * size / 4)
        for a in _ALL
        for b in _ALL
    )


@law(
    always=(
        "Einstein's equation with the stress of a perfect fluid holds at every event of a "
        "smooth metric, whatever the density and pressure."
    ),
    source=(
        "Carroll, Lecture Notes on General Relativity, arXiv:gr-qc/9712019, chapter 4, "
        "Gravitation, Einstein's equation with a perfect fluid"
    ),
)
def matter_tells_space_how_to_curve(curvature, density, pressure, motion):
    """G_ab = 8 pi T_ab, for a fluid with this density and pressure.

    `motion` is the velocity of the fluid with its index down. To stay with fractions, the
    density and the pressure are given already multiplied by 8 pi.
    """
    return all(
        curvature.einstein[a][b]
        == (density + pressure) * motion[a] * motion[b] + pressure * curvature.metric[a][b]
        for a in _ALL
        for b in _ALL
    )


# An event outside the masses: t = 0, r = 7, u = 3/5, and an angle of 1.
_event = (0, 7, exact("3/5"), 1)


def _everywhere():
    """The four coordinates of an event that nobody has chosen: time, distance, cosine u, and angle.

    The distance is above zero. Time and the angle are unknowns too, though no metric here depends
    on them, so that a slope along each is taken and found to be zero.
    """
    return unknown("t"), unknown("r", above=0), unknown("u"), unknown("angle")


@theorem
def flat_space_has_no_curvature():
    """In any coordinates: around a center without a mass, only the coordinates are curved."""
    # Flat space, and the space around no mass in round coordinates.
    plain, round_ = Curvature(flat, (0, 1, 2, 3)), Curvature(kerr(0, 0), _event)
    return all(
        x == 0 for c in (plain, round_) for a in c.riemann for b in a for d in b for x in d
    ) and not _nothing(round_.turning[2])


@theorem
def round_coordinates_alone_do_not_curve_space_anywhere():
    """For every event, not one: with no mass, the curvature is zero in round coordinates too."""
    t, r, u, angle = _everywhere()
    with given(u < 1, u > -1, example=[r == 7, u == exact("3/5")]):
        return has_no_curvature(Curvature(kerr(0, 0), (t, r, u, angle)))


@theorem
def schwarzschild_is_empty_at_every_event():
    """Outside the horizon of any mass: R_ab = 0 at every distance and every cosine u.

    Not at one chosen event, as `schwarzschild_solved_the_equation` is. The proof is of the
    formulas, for every mass above zero, every r above 2 M, and every u between -1 and 1, and
    `certificates` checks it again.
    """
    mass = unknown("M", above=0)
    t, r, u, angle = _everywhere()
    with given(r > 2 * mass, u < 1, u > -1, example=[mass == 1, r == 7, u == exact("3/5")]):
        return empty_space(Curvature(kerr(mass, 0), (t, r, u, angle)))


@theorem
def static_spherical_curvature_controls_the_two_constants():
    """The radial derivatives of twice the mass and of A/F come from the Einstein tensor.

    Quadratic profiles have independent values, first slopes, and second slopes at a radius.
    These are all the radial data the curvature uses, so the identities apply to any smooth
    static profiles. In vacuum both Einstein entries vanish because every Ricci entry vanishes.
    """
    t, r, u, angle = _everywhere()
    a0, a1, a2 = unknown("A"), unknown("A'"), unknown("A''")
    f0, f1, f2 = unknown("F"), unknown("F'"), unknown("F''")
    center = unknown("center")

    def lapse(radius):
        """The time profile with independent Taylor coefficients at center."""
        step = radius - center
        return a0 + a1 * step + a2 * step**2 / 2

    def radial(radius):
        """The inverse radial profile with independent Taylor coefficients at center."""
        step = radius - center
        return f0 + f1 * step + f2 * step**2 / 2

    a, f = lapse(r), radial(r)
    example = [r == 4, center == 4, u == 0, a0 == 2, a1 == 1, a2 == 0, f0 == 1, f1 == 2, f2 == 3]
    with given(a > 0, f > 0, u > -1, u < 1, example=example):
        found = Curvature(static_spherical(lapse, radial), (t, r, u, angle))
        tt = found.einstein[0][0]
        rr = found.einstein[1][1]
        return show(change(r * (1 - f), [(r, 1)]) == r**2 * tt / a) and show(
            change(a / f, [(r, 1)]) == r * (a * f * rr + tt) / f**2
        )


@theorem
def birkhoff_recovers_mass_and_clock_normalization_across_a_vacuum():
    """A different clock normalization leaves the same mass at every radius."""
    t, r, u, angle = _everywhere()

    def radial(radius):
        """The inverse radial entry of the Schwarzschild metric."""
        return 1 - 2 / radius

    def time(radius):
        """A time coordinate running at half the normalized rate."""
        return 4 * radial(radius)

    with given(r > 2, u > -1, u < 1, example=[r == 7, u == 0]):
        case = (time, radial, t, r, u, angle)
        return (
            birkhoff_static_vacuum.applies(*case, 4)
            and not birkhoff_static_vacuum.applies(*case, 2)
            and show(birkhoff_static_vacuum(*case, 4))
        )


@theorem
def dark_energy_curves_every_event_of_a_mass_alike():
    """Schwarzschild and de Sitter (Kottler, 1918): R_ab = L g_ab at every event, for any L.

    The clocks of those at rest run where r - 2 M - L r^3 / 3 is above zero, which is between
    the two horizons if L is above zero and outside the only one if it is not.
    """
    mass, stretch = unknown("M", above=0), unknown("L")
    t, r, u, angle = _everywhere()
    with given(
        r - 2 * mass - stretch * r**3 / 3 > 0,
        u < 1,
        u > -1,
        example=[mass == 1, stretch == exact("1/1000"), r == 7, u == exact("3/5")],
    ):
        found = Curvature(kerr(mass, 0, stretch), (t, r, u, angle))
        return show(dark_energy_curves_space(found, stretch))


@theorem
def a_charged_mass_solves_einstein_and_maxwell_at_every_event():
    """Reissner and Nordstrom (1916, 1918): the field of a charge, and the curvature that it sets.

    The field obeys Maxwell's equations on the curved background, and 8 pi times its stress is
    the Einstein tensor, for every mass, every charge, and every event where the clocks of those
    at rest run: r above M, and r^2 - 2 M r + Q^2 above zero, which is outside the outer horizon.
    """
    mass, charge_ = unknown("M", above=0), unknown("Q", above=0)
    t, r, u, angle = _everywhere()
    outside = r**2 - 2 * mass * r + charge_**2
    with given(
        outside > 0,
        r > mass,
        u < 1,
        u > -1,
        example=[mass == 2, charge_ == 1, r == 7, u == exact("3/5")],
    ):
        found = Curvature(charged(mass, charge_), (t, r, u, angle))
        field = coulomb(charge_)
        return field_obeys_maxwell(found, field) and field_curves_space(found, field)


@theorem
def kerr_is_empty_at_every_event_outside_the_horizon():
    """Kerr has zero Ricci curvature at every exterior event.

    The mass satisfies M > 0 and the spin satisfies a^2 < M^2. The chart has -1 < u < 1
    and r > M with Δ = r^2 - 2 M r + a^2 > 0, equivalent to r above the outer horizon.
    Proof time: about 1.7 s. The terms of R_tφ have 221 numerator monomials before
    adding them, counting repeats in different terms. The sum cancels exactly.
    """
    mass, turn = unknown("M", above=0), unknown("a")
    t, r, u, angle = _everywhere()
    with given(
        turn**2 < mass**2,
        r > mass,
        r**2 - 2 * mass * r + turn**2 > 0,
        u < 1,
        u > -1,
        example=[mass == 2, turn == -1, r == 7, u == exact("3/5")],
    ):
        return empty_space(Curvature(kerr(mass, turn), (t, r, u, angle)))


@theorem
def kerr_newman_solves_einstein_maxwell_for_every_event():
    """Kerr-Newman solves Einstein and Maxwell at every exterior event.

    The mass satisfies M > 0 and a^2 + Q^2 < M^2. The chart has -1 < u < 1 and r > M
    with Δ = r^2 - 2 M r + a^2 + Q^2 > 0, equivalent to r above the outer horizon.
    Both signs of the charge Q and spin a are included. Proof time: about 4.6 s.
    """
    mass, turn, charge_ = unknown("M", above=0), unknown("a"), unknown("Q")
    t, r, u, angle = _everywhere()
    with given(
        turn**2 + charge_**2 < mass**2,
        r > mass,
        r**2 - 2 * mass * r + turn**2 + charge_**2 > 0,
        u < 1,
        u > -1,
        example=[mass == 2, turn == -1, charge_ == 1, r == 7, u == exact("3/5")],
    ):
        found = Curvature(kerr_newman(mass, turn, charge_), (t, r, u, angle))
        field = rotating_field(turn, charge_)
        return field_obeys_maxwell(found, field) and field_curves_space(found, field)


@theorem
def a_wrong_metric_is_refused_with_a_case_where_it_fails():
    """The prover does not only refuse a metric that is not empty: it names an event."""
    mass = unknown("M", above=0)
    t, r, u, angle = _everywhere()

    def wrong(t, r, u, angle):
        """Schwarzschild's metric, with lengths along r stretched twice as much."""
        table = kerr(mass, 0)(t, r, u, angle)
        table[1][1] = 2 * table[1][1]
        return table

    with given(r > 2 * mass, u < 1, u > -1, example=[mass == 1, r == 7, u == exact("3/5")]):
        try:
            empty_space(Curvature(wrong, (t, r, u, angle)))
        except ChemError as refused:
            # It says which numbers, and gives each of the unknowns a value.
            return "does not hold in every case: it fails for" in str(refused) and "r = " in str(
                refused
            )
    return False


@theorem
def a_metric_that_may_have_no_inverse_is_refused():
    """A table that is not invertible at one distance is refused, with the number to keep away."""
    t, r, u, angle = _everywhere()

    def pinched(t, r, u, angle):
        """A metric whose r entry is zero where r is 1."""
        return [[-1, 0, 0, 0], [0, r - 1, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2]]

    with given(u < 1, u > -1, example=[r == 7, u == exact("3/5")]):
        try:
            Curvature(pinched, (t, r, u, angle))
        except ChemError as refused:
            return "the metric has no inverse where its determinant may be zero" in str(refused)
    return False


@theorem
def schwarzschild_solved_the_equation():
    """He found it within weeks, in 1915. The tides do not vanish: they are 48 M^2 / r^6."""
    found = Curvature(kerr(2, 0), _event)
    return empty_space(found) and found.strength == 48 * exact(2) ** 2 / exact(7) ** 6


@theorem
def a_slightly_wrong_metric_is_caught():
    """If time slowed by 2M/r and lengths did not stretch, space would not be empty."""

    def wrong(t, r, u, angle):
        """Schwarzschild's metric, with lengths along r left unstretched."""
        table = kerr(2, 0)(t, r, u, angle)
        table[1][1] = 1
        return table

    return not empty_space(Curvature(wrong, _event))


@theorem
def a_turning_mass_also_solves_it():
    """It took until 1963 to find this metric, and here it takes a moment to check."""
    found = Curvature(kerr(2, exact("3/2")), _event)
    return empty_space(found) and found.metric[0][3] != 0 and found.strength > 0


@theorem
def nothing_special_happens_at_the_edge():
    """The curvature at the horizon is finite. It grows without limit only at the center."""
    # Just outside and just inside the edge at 2 M, and close to the middle.
    strengths = [
        Curvature(kerr(1, 0), (0, r, exact("3/5"), 1)).strength for r in ("2001/1000", "1999/1000")
    ]
    deep = Curvature(kerr(1, 0), (0, exact("1/100"), exact("3/5"), 1)).strength
    return all(exact("0.74") < x < exact("0.76") for x in strengths) and deep > 10**13


@theorem
def electric_fields_bend_space_as_well():
    """There the averaged curvature is not zero, but its trace is, as light has no mass."""
    found = Curvature(charged(2, 1), _event)
    return not empty_space(found) and found.scalar == 0 and found.ricci[2][2] != 0


@theorem
def a_charge_and_its_field_solve_einstein_and_maxwell_at_one_event():
    """The same at a chosen event, with numbers: only its own charge sets this curvature."""
    found = Curvature(charged(2, 1), _event)
    return (
        field_obeys_maxwell(found, coulomb(1))
        and field_curves_space(found, coulomb(1))
        and not field_curves_space(found, coulomb(2))
        and not field_obeys_maxwell(
            found, lambda t, r, u, angle: [[0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 0, 0], [0, -1, 0, 0]]
        )
    )


@theorem
def dark_energy_is_curvature_without_matter():
    """With a cosmological constant L, R_ab = L g_ab around a mass (Kottler)."""
    amount = exact("1/1000")
    found = Curvature(kerr(2, 0, amount), _event)
    return (
        all(found.ricci[a][b] == amount * found.metric[a][b] for a in _ALL for b in _ALL)
        and found.scalar == 4 * amount
    )


@theorem
def a_universe_of_dust_grows_as_the_square():
    """Matter without pressure needs s = t^2, with s as the step of the clock."""
    t = exact(3)
    size = t**2
    found = Curvature(expanding(lambda x: x**2), (t, 1, 2, 3))

    # The density, times 8 pi, that this growth asks for. The dust is at rest,
    # so its motion points along time.
    density = 3 * (2 / t) ** 2 / size**2
    return matter_tells_space_how_to_curve(found, density, 0, (-size, 0, 0, 0))


@theorem
def a_universe_of_light_grows_in_step():
    """Light pushes with a third of its energy, and then s = t."""
    t = exact(3)
    found = Curvature(expanding(lambda x: x), (t, 1, 2, 3))

    # The density, times 8 pi. Light presses with a third of it; dust would not.
    density = 3 / t**4
    return matter_tells_space_how_to_curve(found, density, density / 3, (-t, 0, 0, 0)) and (
        not matter_tells_space_how_to_curve(found, density, 0, (-t, 0, 0, 0))
    )


@theorem
def waves_of_any_shape_pass_through_empty_space():
    "''Einstein doubted it in 1936. This is exact, and not only for weak waves.''"
    # Two shapes for the wave, and the curvature of each.
    shapes = (lambda u: u**3 - 2 * u, lambda u: 1 / (1 + u**2))
    waves = [Curvature(wave(s), (2, 1, 3, exact("1/2"))) for s in shapes]
    return all(empty_space(w) and w.riemann[0][1][0][1] != 0 for w in waves)


@theorem
def a_wave_has_no_strength_of_its_own():
    """Its squared curvature is zero, yet it stretches one way and squeezes the other."""
    w = Curvature(wave(lambda u: u**2 + 1), (2, 1, 3, 0))
    return w.strength == 0 and w.riemann[1][0][1][0] == -w.riemann[2][0][2][0] != 0


@theorem
def rosens_plane_wave_singularity_is_only_in_the_coordinates():
    """A vacuum plane wave crosses the Rosen caustic at u = 0 in a regular chart.

    The Rosen scales are sin(u) and exp(u). The first squared scale approaches
    zero at u = 0. The coordinate maps are inverse wherever sin(u) is nonzero.
    The Brinkmann metric wave(lambda u: -1) is polynomial, with determinant -1
    and constant Riemann entries throughout, including u = 0.

    Einstein and Rosen's 1936 draft claimed that exact plane gravitational waves
    could not exist. The referee H. P. Robertson questioned the inference from
    a singular coordinate expression. A regular nonflat vacuum plane wave gives
    a counterexample to the draft's conclusion. The authors published a revised
    paper on cylindrical waves in 1937. See Kennefick, Physics Today 58(9), 43
    (2005), https://doi.org/10.1063/1.2117822. For the chart change see Griffiths
    and Podolsky, Exact Space-Times in Einstein's General Relativity, §17.5.
    """
    u, v, x, y = (unknown(name) for name in ("u", "v", "X", "Y"))
    t, bx, by, z = (unknown(name) for name in ("t", "x", "y", "z"))
    brinkmann = wave(lambda u: -1)

    def rosen(u, v, x, y):
        return [[0, -1, 0, 0], [-1, 0, 0, 0], [0, 0, sin(u) ** 2, 0], [0, 0, 0, exp(u) ** 2]]

    def to_null(u, v, x, y):
        a, b = sin(u), exp(u)
        return u, v + (a * cos(u) * x**2 + b**2 * y**2) / 2, a * x, b * y

    def to_brinkmann(u, v, x, y):
        u, v, x, y = to_null(u, v, x, y)
        return v + u / 2, x, y, v - u / 2

    rosen_event = (u, v, x, y)
    pulled = pulled_back(brinkmann, to_brinkmann)(*rosen_event)
    table = rosen(*rosen_event)
    for i in _ALL:
        for j in range(i, 4):
            show(pulled[i][j] == table[i][j])
    caustic_entry = rosen(0, 0, 0, 0)[2][2]

    def to_rosen(u, v, x, y):
        shifted = v - (cos(u) * x**2 / sin(u) + y**2) / 2
        return u, shifted, x / sin(u), y / exp(u)

    # On the overlap the inverse pulls the Rosen metric back to Brinkmann:
    # its two compositions are the identity, so the Jacobians cancel by the chain rule.
    null_event = (u, v, bx, by)
    for side in (1, -1):
        with given(side * sin(u) > 0):
            for actual, expected in zip(to_rosen(*to_null(*rosen_event)), rosen_event, strict=True):
                show(actual == expected)
            for actual, expected in zip(to_null(*to_rosen(*null_event)), null_event, strict=True):
                show(actual == expected)

    curvature = Curvature(brinkmann, (t, bx, by, z))
    show(_determinant(curvature.metric) == -1)
    # The independent entries are products of the components of
    # (dt - dz) wedge dx and (dt - dz) wedge dy.
    pairs = [(a, b) for a in _ALL for b in range(a + 1, 4)]
    x_wedge, y_wedge = (1, 0, 0, 0, 1, 0), (0, 1, 0, 0, 0, 1)
    for i, (a, b) in enumerate(pairs):
        for j, (c, d) in enumerate(pairs[i:], start=i):
            expected = x_wedge[i] * x_wedge[j] - y_wedge[i] * y_wedge[j]
            if not show(curvature.riemann[a][b][c][d] == expected):
                return False
    return caustic_entry == 0 and show(curvature.strength == 0) and empty_space(curvature)


@theorem
def far_away_the_equation_is_newtons():
    """A thing at rest far from a mass falls with M / r^2, up to one part in r / (2 M)."""
    # A million times M away, at rest.
    r = exact(10**6)
    fall = -Curvature(kerr(1, 0), (0, r, exact("3/5"), 1)).paths[1][0][0]
    return abs(fall / (-1 / r**2) - 1) < exact("3e-6")


# ---------------------------------------------------------------------------------------------
# How heavy a spacetime is, seen from far away: the ADM and Komar masses
# ---------------------------------------------------------------------------------------------

# Gravity's own energy has no density that every observer agrees on, so the mass of a whole
# spacetime is read off a sphere around it. Arnowitt, Deser and Misner (ADM) read it from how the
# space of one instant fails to be flat far away; Komar, for a spacetime that does not change,
# from how fast clocks tick faster outward, the gradient of the lapse N. For a static spherical
# metric -A dt^2 + dr^2 / F + r^2 dOmega^2 on the slices of constant t, the ADM integral over the
# sphere of areal radius r is (r/2)(1/F - 1), and it gives the ADM mass as r grows without end;
# the Komar integral is (r^2/2) A' sqrt(F/A) at any r outside the matter. Far away the two agree
# (Beig 1978) when the metric is flat there and A tends to 1, so that the Killing vector of time
# ticks as the clock of a far observer; with A scaled by 4, the Komar mass doubles and the ADM
# one does not. The Bondi mass, read at null infinity from a spacetime that radiates, is not
# given here.
_GOURGOULHON = (
    "Gourgoulhon, 3+1 Formalism in General Relativity, Lecture Notes in Physics 846 (Springer, "
    "2012), doi:10.1007/978-3-642-24525-1, arXiv:gr-qc/0703035, chapter 7: section 7.3, the ADM "
    "mass and its Schwarzschild example, and section 7.6, the Komar mass, its 3+1 form "
    "M_K = (1/4 pi) of the flux of (s^i D_i N - K_ij s^i beta^j), and M_K = M_ADM"
)


def adm_mass_at(radial_factor, radius):
    """(r/2)(1/F(r) - 1): the ADM integral over the sphere r of the static slice whose radial
    entry is g_rr = 1/F. As r grows it tends to the ADM mass, when the slice is flat far away."""
    return radius / 2 * (1 / radial_factor(radius) - 1)


def komar_mass_at(time_factor, radial_factor, radius):
    """(r^2/2) A'(r) sqrt(F(r)/A(r)): the Komar integral over the sphere r, the flux of the
    gradient of the lapse N = sqrt(A) through it, with s^r = sqrt(F) and K_ij = 0."""
    clocks = _calculus.slope(time_factor, radius)
    return radius**2 / 2 * clocks * sqrt(radial_factor(radius) / time_factor(radius))


def _a_static_region(mass_, time_factor, radial_factor, radius):
    """A radius above zero where clocks at rest tick, A above zero, and r is a distance, F above
    zero: a static region of the metric. This is checked at r alone, so it does not tell the
    outside of every horizon from a static region within an inner one."""
    return radius > 0 and time_factor(radius) > 0 and radial_factor(radius) > 0


@law(when=_a_static_region, source=_GOURGOULHON)
def komar_mass(mass_, time_factor, radial_factor, radius):
    """The Komar mass inside the sphere of areal radius r of a static spherical spacetime,
    -A dt^2 + dr^2 / F + r^2 dOmega^2, is (r^2/2) A'(r) sqrt(F/A).

    Exact for a static metric in units where G = c = 1; the spacetime must not change, since the
    integral uses its Killing vector of time, normalized by A, which must tend to 1 far away for
    the Komar mass there to be the ADM mass. Outside a mass in vacuum it is the same on every
    sphere; outside a charge it counts only the field's energy inside r.
    """
    return agrees(mass_, komar_mass_at(time_factor, radial_factor, radius))


def _schwarzschild(mass_):
    """A = F = 1 - 2M/r."""
    return lambda r: 1 - 2 * mass_ / r


def _reissner_nordstrom(mass_, charge_):
    """A = F = 1 - 2M/r + Q^2/r^2."""
    return lambda r: 1 - 2 * mass_ / r + charge_**2 / r**2


@theorem
def every_sphere_around_schwarzschild_holds_the_same_mass():
    """Outside a mass M = 1, the Komar integral is 1 on the spheres r = 3, 7 and 100, and the
    ADM integral r / (r - 2) is 1.000002 at r = a million: both read the mass parameter. Inside
    the horizon, at r = 1, the law does not apply. With A scaled to 4 F, so that it no longer
    tends to 1, the Komar mass is 2 and the ADM one still 1."""
    f = _schwarzschild(1)
    return (
        all(komar_mass(1, f, f, exact(r)) for r in (3, 7, 100))
        and komar_mass(2, lambda r: 4 * f(r), f, exact(7))
        and agrees(adm_mass_at(f, exact(7)), exact("7/5"))
        and abs(adm_mass_at(f, exact(10**6)) - 1) < exact("3e-6")
        and not komar_mass.applies(1, f, f, exact(1))
    )


@theorem
def a_charge_keeps_part_of_its_mass_in_its_field():
    """Outside a mass M = 1 with charge Q = 1/2, the Komar mass inside r is M - Q^2/r: 11/12 at
    r = 3 and 399/400 at r = 100, as the field outside r holds the rest. The ADM integral tends
    to M too, as M + (2 M^2 - Q^2/2) / r, and far out the two agree: at r = a million both are
    within two millionths of 1."""
    f = _reissner_nordstrom(1, exact("1/2"))
    far = exact(10**6)
    return (
        komar_mass(exact("11/12"), f, f, exact(3))
        and komar_mass(exact("399/400"), f, f, exact(100))
        and abs(komar_mass_at(f, f, far) - 1) < exact("2e-6")
        and abs(adm_mass_at(f, far) - 1) < exact("2e-6")
    )
