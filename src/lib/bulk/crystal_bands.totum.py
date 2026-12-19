"""Crystal bands: the reciprocal lattice, the Brillouin zone, and the bands of silicon and
germanium in three dimensions, from the empirical pseudopotential method.

A crystal repeats one cell, so an electron in it is a sum of plane waves whose wave vectors
differ by reciprocal lattice vectors G (Bloch). Silicon and germanium have an fcc lattice with
two atoms to the cell, so G is a body-centred cubic lattice: in units of 2 pi / a, every
whole-number triple that is all even or all odd. The Hamiltonian of one wave vector k is a matrix
over those plane waves. Its diagonal holds the energy of motion, c |k + G|^2, with
c = (2 pi a_B / a)^2 Rydbergs. Its other entries are the Fourier parts of the crystal's
potential, V(G - G') = V_S(|G - G'|^2) cos((G - G') . tau), with tau = (a/8)(1, 1, 1) the
place of an atom from the middle of the bond. Cohen and Bergstresser (1966) found that for
elemental semiconductors only |G - G'|^2 = 3, 8, and 11 matter (4 gives cos = 0), and fitted
three numbers V_S(3), V_S(8), V_S(11) to optical measurements. The eigenvalues of that matrix
are the bands, found here with bounds by `matrices.eigenvalue`.

What this does and does not show. The form factors were fitted to measured energies at a few
points of the zone, so the gaps are no independent prediction. The three printed numbers are
rounded to 0.01 Ry, and when each moves by 0.01 Ry the gap of silicon moves by up to 0.63 eV
(added up). What the fit did not use are the shapes of the bands: where the conduction band of
silicon bottoms out along the cube axis, and how fast it bends (the effective masses). These are
compared with cyclotron resonance. The result is mixed: the valley is where it is measured, the
masses are 5% to 17% off, and the long masses are out of reach of the form factors' own
uncertainty (see
`the_curvature_of_the_valleys_gives_masses_that_cyclotron_resonance_did_not_feed_in`).

Approximate: a basis of plane waves cut off at a fixed energy. Every eigenvalue of a cut-off
matrix lies at or above the eigenvalue of the full one, and falls as more waves are added (see
`more_plane_waves_only_lower_the_levels`). The cut-offs used here, at most 64 waves, are not
converged: between the last two cut-offs tried the gap of silicon moves by 0.2 eV. No spin-orbit
coupling, no nonlocal part of the potential, and no atoms that move. The part of the potential
beyond |G|^2 = 11 is zero, as in the paper. Not done: tight binding for the same crystals.

Sources, all read for this program:
- Form factors: Cohen and Bergstresser, Phys. Rev. 141, 789 (1966), https://doi.org/10.1103/PhysRev.141.789
  (abstract only; the paper is behind a paywall). The numbers are as printed in Danner,
  https://danner.group/pseudopotential.htm (Table 1), and as in Milovanovic and Kosina (2008),
  https://www.iue.tuwien.ac.at/pdf/ib_2008/CP2008_Milovanovic_1.pdf (Table 1) and Walter,
  thesis, University of California, 1970, https://escholarship.org/uc/item/3q00p354 (Table 1),
  which also has the lattice constants 5.43 and 5.66 angstrom that are used here.
- The structure: Dal Corso, "Cohen and Bergstresser empirical pseudopotentials", SISSA lecture
  notes, https://people.sissa.it/~dalcorso/lectures/cohen_bergstresser.pdf, equations 17 to 22.
- Gaps: the NSM archive of the Ioffe Institute, https://www.ioffe.ru/SVA/NSM/Semicond/Si/bandstr.html
  and .../Ge/bandstr.html, whose fits E_g(T) = E_g(0) - alpha T^2 / (T + beta) give
  1.17 eV for silicon and 0.742 eV for germanium at 0 K, where the form factors were fitted.
- Masses: Hensel, Hasegawa and Nakayama, Phys. Rev. 138, A225 (1965), abstract (silicon);
  Dresselhaus, Kip and Kittel, Phys. Rev. 98, 368 (1955), abstract (germanium).
- The silicon valley minimum at 0.85 of the way from the middle to the face X: Ungersboeck et al.,
  IEEE Trans. Electron Devices 54, 2183 (2007), https://www.iue.tuwien.ac.at/pdf/ib_2008/JB2007_Ungersboeck_1.pdf.
"""

from functools import cache as _cache

from totum.units import middle

_counting = use("counting")

_matrices, _hydrogen = use("matrices"), use("hydrogen")

# One Rydberg, and the Bohr radius, from the constants of hydrogen.
_rydberg, _bohr = _hydrogen.rydberg_energy, _hydrogen.bohr_radius

# Wave vectors are held as whole numbers of 1/_PARTS of 2 pi / a, so that a cut-off can be
# applied in whole numbers.
_PARTS = 40
_ZERO = (0, 0, 0)

# The key points of the zone, in those units: the middle, the middle of a square face, the middle
# of a hexagonal face, the middle of the edge between two hexagons, and two more.
GAMMA, X, L = _ZERO, (40, 0, 0), (20, 20, 20)
K, W, U = (30, 30, 0), (40, 20, 0), (40, 10, 10)

_IOFFE_SI = (
    "Ioffe Institute NSM archive, Si, band structure, E_g(T) = 1.17 - 4.73e-4 T^2/(T+636) eV"
)
_IOFFE_GE = (
    "Ioffe Institute NSM archive, Ge, band structure, E_g(T) = 0.742 - 4.8e-4 T^2/(T+235) eV"
)
_HENSEL = "Hensel, Hasegawa and Nakayama, Phys. Rev. 138, A225 (1965), abstract"
_DKK = "Dresselhaus, Kip and Kittel, Phys. Rev. 98, 368 (1955), abstract"


# The reciprocal lattice.


def _dot(u, v):
    """The dot product of two triples."""
    return sum(x * y for x, y in zip(u, v, strict=True))


def _cross(u, v):
    """The cross product of two triples."""
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


# The primitive vectors of the fcc lattice, in units of the cube edge a, and those of the lattice
# that is reciprocal to it, in units of 2 pi / a.
direct = (
    (exact(0), exact("1/2"), exact("1/2")),
    (exact("1/2"), exact(0), exact("1/2")),
    (exact("1/2"), exact("1/2"), exact(0)),
)
reciprocal = ((-1, 1, 1), (1, -1, 1), (1, 1, -1))


def reciprocal_vector(h, k, m):
    """The vector h b1 + k b2 + m b3 of the reciprocal lattice, in units of 2 pi / a."""
    _counting.no_truth_values(h=h, k=k, m=m)
    return tuple(h * u + k * v + m * w for u, v, w in zip(*reciprocal, strict=True))


def is_reciprocal(vector):
    """Whether a triple of whole numbers is a vector of the reciprocal lattice: all three even,
    or all three odd. Solving h b1 + k b2 + l b3 for h, k, l gives (y + z) / 2, (x + z) / 2, and
    (x + y) / 2, which are whole exactly when x, y, z have the same parity."""
    x, y, z = vector
    return x % 2 == y % 2 == z % 2


def reciprocal_vectors(longest):
    """Every vector of the reciprocal lattice with |G|^2 at most `longest` (in units of
    (2 pi / a)^2), as triples of whole numbers."""
    if not isinstance(longest, int) or isinstance(longest, bool) or not 0 <= longest <= 36:
        raise ChemError(f"the longest |G|^2 must be a whole number from 0 to 36: it is {longest!r}")
    box = range(-6, 7)
    return sorted(
        (x, y, z)
        for x in box
        for y in box
        for z in box
        if is_reciprocal((x, y, z)) and x * x + y * y + z * z <= longest
    )


def squared_length(vector):
    """|G|^2 of a triple."""
    return _dot(vector, vector)


def cell_volume():
    """The volume of the primitive cell of the crystal, in units of a^3."""
    return abs(_dot(direct[0], _cross(direct[1], direct[2])))


def zone_volume():
    """The volume of the Brillouin zone, in units of (2 pi / a)^3: the volume of the cell that
    the reciprocal vectors span."""
    return abs(_dot(reciprocal[0], _cross(reciprocal[1], reciprocal[2])))


def distance_to_nearest_lattice_point(k):
    """How near (in |.|^2, units (2 pi / a)^2) a wave vector, in whole numbers of 1/_PARTS of
    2 pi / a, is to the closest reciprocal lattice point, and how far it is from the middle."""
    near = min(
        squared_length(tuple(c - _PARTS * g for c, g in zip(k, G, strict=True)))
        for G in reciprocal_vectors(4)
        if G != _ZERO
    )
    return near, squared_length(k)


def in_zone(k):
    """Whether a wave vector is in the Brillouin zone: no lattice point is nearer to it than the
    middle. The nearest 14 points, at |G|^2 of 3 and 4, set every face of the zone."""
    near, middle_ = distance_to_nearest_lattice_point(k)
    return middle_ <= near


def on_surface(k):
    """Whether a wave vector is on the surface of the Brillouin zone: it is in the zone, and
    some lattice point is as near to it as the middle."""
    near, middle_ = distance_to_nearest_lattice_point(k)
    return middle_ == near


# The pseudopotential method.

# The lattice constant in angstrom (as 543 or 566 over 100), and the three form factors V_S(3),
# V_S(8), V_S(11) in Rydbergs, for each of the crystals of Cohen and Bergstresser (1966).
_CRYSTALS = {
    "Si": ("543", ("-0.21", "0.04", "0.08")),
    "Ge": ("566", ("-0.23", "0.01", "0.06")),
}

# cos(pi s / 4) for s = 0 to 7. At odd s it is the root of one half, 0.70710678.
# The fraction 985/1393 is above it by a little under 2e-7, as `the_root_of_a_half_is_bounded`
# shows, and its error is counted in every level.
_ROOT_HALF, _ROOT_HALF_ERROR = exact("985/1393"), exact("2e-7")
_COSINES = (
    exact(1),
    _ROOT_HALF,
    exact(0),
    -_ROOT_HALF,
    exact(-1),
    -_ROOT_HALF,
    exact(0),
    _ROOT_HALF,
)


def motion_unit(crystal):
    """The energy c of a wave of one 2 pi / a, in Rydbergs: (2 pi a_B / a)^2, with the Bohr radius
    of hydrogen and the lattice constant of Cohen and Bergstresser."""
    edge = quantity(f"{_CRYSTALS[crystal][0]} pm")
    return (2 * pi * _bohr / edge) ** 2


@_cache
def _motion_unit(crystal, bits, /):
    """The unit c as a fraction of 2^bits, so that the matrix has short numbers, and the most
    that the true value is from it."""
    true = motion_unit(crystal)
    rounded = true.value * 2**bits + exact("1/2")
    near = exact(rounded.numerator // rounded.denominator) / 2**bits
    return near, max(true.most - near, near - true.least)


def _form_factors(crystal, shift):
    """The form factors, in Rydbergs, moved by `shift` thousandths of a Rydberg each."""
    return {
        q: exact(f) + exact(s) / 1000
        for q, f, s in zip((3, 8, 11), _CRYSTALS[crystal][1], shift, strict=True)
    }


@_cache
def _plane_waves(centre, cut_off, /):
    """The reciprocal vectors G whose wave k + G, with k the centre, has an energy of motion of
    at most `cut_off` (in (2 pi / a)^2), longest first, which is the order that keeps the
    elimination
    in `matrices.eigenvalue` small. A ball about the centre keeps every symmetry of the zone
    that fixes the centre."""
    limit = cut_off * _PARTS**2
    return tuple(
        sorted(
            (
                (x, y, z)
                for x, y, z in reciprocal_vectors(36)
                if (centre[0] + _PARTS * x) ** 2
                + (centre[1] + _PARTS * y) ** 2
                + (centre[2] + _PARTS * z) ** 2
                <= limit
            ),
            key=lambda g: (-_dot(g, g), g),
        )
    )


@_cache
def _hamiltonian(crystal, shift, centre, cut_off, k, bits, /):
    """The matrix of a wave vector k (whole numbers of 1/_PARTS) over the plane waves of a ball
    about `centre`, in Rydbergs, and how far its eigenvalues can be from the true ones."""
    waves = _plane_waves(centre, cut_off)
    if not waves:
        raise ChemError(f"no plane wave has so little energy: the cut-off {cut_off} is too low")
    c, c_error = _motion_unit(crystal, bits)
    v = _form_factors(crystal, shift)
    rows, worst = [], exact(0)
    for g in waves:
        row, reach = [], exact(0)
        for h in waves:
            d = tuple(a - b for a, b in zip(g, h, strict=True))
            q = squared_length(d)
            if q == 0:
                motion = sum((k[i] + _PARTS * g[i]) ** 2 for i in range(3)) * exact(1) / _PARTS**2
                row.append(c * motion)
                reach += c_error * motion
            elif q in v:
                row.append(v[q] * _COSINES[sum(d) % 8])
                if q != 8:
                    reach += abs(v[q]) * _ROOT_HALF_ERROR
            else:
                row.append(exact(0))
        rows.append(row)
        worst = max(worst, reach)
    return _matrices.Matrix(rows), worst


# Where the search for a level starts, in Rydbergs: every level that is used lies inside.
_LOW, _HIGH = exact("3/10"), exact("7/5")


@_cache
def _level(crystal, shift, centre, cut_off, k, index, halvings, bits, /):
    """Level number `index` of the matrix of wave vector k, from 0, in Rydbergs, with bounds."""
    table, worst = _hamiltonian(crystal, shift, centre, cut_off, k, bits)
    found = _matrices.eigenvalue(table, index, _LOW, _HIGH, halvings=halvings)
    return found + worst * Quantity.bounded(exact(0), (0,) * 7, exact(1))


def level(crystal, k, index, cut_off=12, centre=None, shift=_ZERO, halvings=17, bits=20):
    """Band number `index` of a crystal at wave vector k, in Rydbergs, from the pseudopotential
    method, with bounds that hold for the matrix as it is cut off.

    `k` and `centre` are triples of whole numbers of 1/40 of 2 pi / a. The plane waves are those
    with
    |k + G|^2 at most `cut_off` about the `centre`, which is k itself unless given: points that are
    compared along a line must share a centre, so that the same waves are used for each. `shift`
    moves the three form factors, each by that many thousandths of a Rydberg.
    """
    _counting.no_truth_values(index=index, cut_off=cut_off, halvings=halvings, bits=bits)
    if crystal not in _CRYSTALS:
        raise ChemError(f"there is no crystal {crystal!r} here: it is Si or Ge")
    return _level(crystal, tuple(shift), centre or k, cut_off, tuple(k), index, halvings, bits)


def levels_between(crystal, k, low, high, cut_off=12, shift=_ZERO):
    """How many levels of a crystal at k lie between two energies, in Rydbergs: the difference
    of the number of levels below each."""
    _counting.no_truth_values(cut_off=cut_off)
    table, _ = _hamiltonian(crystal, tuple(shift), tuple(k), cut_off, tuple(k), 20)
    return _matrices.levels_below(table, high) - _matrices.levels_below(table, low)


def in_ev(rydbergs):
    """An energy given in Rydbergs, as electronvolts: a number (with bounds) times one eV."""
    return rydbergs * _rydberg


# One electronvolt.
EV = quantity("1 eV")


# The plane waves that the levels below use: the ball of energy 12 about each point, and for
# masses and sweeps of the form factors a smaller one, 8.
_CUT, _SMALL = 12, 8
_BRANCH = (
    34,
    0,
    0,
)  # 0.85 of the way from the middle to X: where silicon's conduction band bottoms


def _ev(rydbergs):
    """An energy in Rydbergs as a number of electronvolts."""
    return in_ev(rydbergs) / EV


def valence_top(crystal, cut_off=_CUT, shift=_ZERO):
    """The top of the valence band, at the middle of the zone, in Rydbergs."""
    return level(crystal, GAMMA, 3, cut_off, shift=shift, halvings=13)


def silicon_valley_edge(cut_off=_CUT, shift=_ZERO):
    """The lowest point of silicon's conduction band along the cube axis, from a parabola through
    the band at 0.75, 0.85, and 0.95 of the way to X, all in one set of plane waves, and the place
    of its bottom in tenths of 1/40 of 2 pi / a from 0.85. Rydbergs and a pure number."""
    low, mid, high = (
        level("Si", (n, 0, 0), 4, cut_off, centre=_BRANCH, shift=shift, halvings=13)
        for n in (30, 34, 38)
    )
    curve = high - 2 * mid + low
    return mid - (high - low) ** 2 / (8 * curve), -4 * (high - low) / (2 * curve)


def germanium_valley_edge(cut_off=_CUT, shift=_ZERO):
    """The bottom of germanium's conduction band, at L, in Rydbergs."""
    return level("Ge", L, 4, cut_off, shift=shift, halvings=13)


def indirect_gap(crystal, cut_off=_CUT, shift=_ZERO):
    """The indirect gap in Rydbergs, from the top of the valence band at the middle of the zone
    to the bottom of the conduction band."""
    edge = (
        silicon_valley_edge(cut_off, shift)[0]
        if crystal == "Si"
        else germanium_valley_edge(cut_off, shift)
    )
    return edge - valence_top(crystal, cut_off, shift)


def _curvature(crystal, centre, steps, cut_off, shift):
    """The second difference of the conduction band at `centre`, along a step of whole 1/40
    of 2 pi / a, from the point on each side of it and the point itself, in Rydbergs per
    (2 pi / a)^2: the three share one set of plane waves."""
    cut = {"centre": centre, "cut_off": cut_off, "shift": shift, "halvings": 23, "bits": 30}
    middle_ = level(crystal, centre, 4, **cut)
    plus = tuple(c + s for c, s in zip(centre, steps, strict=True))
    minus = tuple(c - s for c, s in zip(centre, steps, strict=True))
    return (
        level(crystal, plus, 4, **cut) + level(crystal, minus, 4, **cut) - 2 * middle_
    ) * _PARTS**2


def valley_masses(crystal, cut_off=_SMALL, shift=_ZERO):
    """The masses of the conduction valley, in electron masses, along its axis and across it,
    from the curvature of the band at its bottom: m = 2 c / (d^2 E / dk^2) with k in units of
    2 pi / a, since the free electron has E = c k^2 and mass 1.

    For silicon the valley is at 0.85 of the way to X, along the cube axis. For germanium it is
    at L, along the body diagonal, where a step of (1, 1, 1) is 3 times as long as one of
    1, and one of (1, -1, 0) is twice as long.
    """
    c = motion_unit(crystal)
    if crystal == "Si":
        along = _curvature("Si", _BRANCH, (1, 0, 0), cut_off, shift)
        across = _curvature("Si", _BRANCH, (0, 1, 0), cut_off, shift)
        return 2 * c / along, 2 * c / across
    along = _curvature("Ge", L, (1, 1, 1), cut_off, shift)
    across = _curvature("Ge", L, (1, -1, 0), cut_off, shift)
    return 6 * c / along, 4 * c / across


def _sweep(function, crystal, step):
    """How far `function(crystal, shift)` moves, as an estimate, when each of the three form
    factors in turn is moved by `step` thousandths of a Rydberg either way, and these are added
    up. That is the largest change if the three act alone and together."""
    base = middle(function(crystal, _ZERO))
    total = exact(0)
    for i in range(3):
        moved = []
        for sign in (-1, 1):
            shift = tuple(sign * step if j == i else 0 for j in range(3))
            moved.append(abs(middle(function(crystal, shift)) - base))
        total += max(moved)
    return total


def _gap_estimate(crystal, shift):
    """The indirect gap in eV with a small set of plane waves, the band of silicon taken at
    0.85 instead of at its lowest point, as this is for changes."""
    edge = (
        level("Si", _BRANCH, 4, _SMALL, shift=shift, halvings=13)
        if crystal == "Si"
        else level("Ge", L, 4, _SMALL, shift=shift, halvings=13)
    )
    return _ev(edge - valence_top(crystal, _SMALL, shift))


def _axis_mass_estimate(crystal, shift):
    """The mass along the axis of the valley, from the curvature of the band, in electron masses."""
    return valley_masses_along(crystal, _SMALL, shift)


def valley_masses_along(crystal, cut_off=_SMALL, shift=_ZERO):
    """The mass along the axis of the conduction valley only: the first of `valley_masses`, for
    the sweep, which needs three levels rather than five."""
    c = motion_unit(crystal)
    if crystal == "Si":
        return 2 * c / _curvature("Si", _BRANCH, (1, 0, 0), cut_off, shift)
    return 6 * c / _curvature("Ge", L, (1, 1, 1), cut_off, shift)


# Measured numbers. Where a source prints a value to a digit and gives no uncertainty, the
# uncertainty here is the next digit, 2 of them, which is at least half of the printed digit: that
# is my reading of the rounding, and the sources do not say so. `measured` allows for three times
# this.
_SI_GAP = measured("1.170(2) eV", _IOFFE_SI)
_GE_GAP = measured("0.7420(2) eV", _IOFFE_GE)
_SI_GAMMA15 = measured(
    "3.40(2) eV", _IOFFE_SI + ", figure: E_Gamma1 = 3.4 eV above the valence top"
)
_SI_L1 = measured("2.00(2) eV", _IOFFE_SI + ", figure: E_L = 2.0 eV above the valence top")
_SI_X1 = measured("1.20(2) eV", _IOFFE_SI + ", figure: E_X = 1.2 eV above the valence top")
_GE_GAMMA = measured("0.80(2) eV", _IOFFE_GE + ", figure: E_Gamma1 = 0.8 eV above the valence top")
_SI_MASSES = (measured("0.9163(4)", _HENSEL), measured("0.1905(1)", _HENSEL))
_GE_MASSES = (measured("1.58(4)", _DKK), measured("0.082(1)", _DKK))


@theorem
def the_reciprocal_lattice_of_the_fcc_lattice_is_body_centred_cubic():
    """With a1, a2, a3 = (a/2)(0,1,1), (1,0,1), (1,1,0), the vectors b1, b2, b3 =
    (2 pi / a)(-1,1,1),
    (1,-1,1), (1,1,-1) satisfy a_i . b_j = 2 pi times 1 if i = j and 0 if not. Every
    combination of the b is a triple of whole numbers that are all even or all odd, and every such
    triple is one. There are 8 at |G|^2 = 3, 6 at 4, 12 at 8, 24 at 11, and 8 at 12 (in
    (2 pi / a)^2), and none at 1, 2, 5, 6, 7, 9, 10."""
    products = [[_dot(u, v) for v in reciprocal] for u in direct]
    box = range(-3, 4)
    combos = {reciprocal_vector(h, k, m) for h in box for k in box for m in box}
    triples = [t for t in ((x, y, z) for x in box for y in box for z in box) if is_reciprocal(t)]
    lengths = [squared_length(g) for g in reciprocal_vectors(12)]
    return (
        products == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        and all(is_reciprocal(g) for g in combos)
        and all(t in combos for t in triples if max(abs(c) for c in t) <= 1)
        and [lengths.count(q) for q in (0, 3, 4, 8, 11, 12)] == [1, 8, 6, 12, 24, 8]
        and not any(lengths.count(q) for q in (1, 2, 5, 6, 7, 9, 10))
        and not is_reciprocal((1, 1, 2))
    )


@theorem
def the_brillouin_zone_is_a_truncated_octahedron_of_four_cubes_of_2_pi_over_a():
    """The cell of the crystal holds a^3 / 4, so the zone holds 4 (2 pi / a)^3 and the two volumes
    multiply to (2 pi)^3. Fourteen planes bound it: 8 hexagons from the vectors of |G|^2 = 3 and
    6 squares from those of 4. The middle (Gamma), the middle of a square face (X), of a hexagon
    (L), the middle of an edge between hexagons (K), the corner W, and U are in the zone. All but
    Gamma are on its surface, and the middle of the way from Gamma to X is inside it, while
    the point 1.125 of the way to X is outside it."""
    return (
        cell_volume() == exact("1/4")
        and zone_volume() == 4
        and cell_volume() * zone_volume() == 1
        and len([g for g in reciprocal_vectors(4) if g != _ZERO]) == 14
        and all(in_zone(p) for p in (GAMMA, X, L, K, W, U, (20, 0, 0)))
        and all(on_surface(p) for p in (X, L, K, W, U))
        and not on_surface(GAMMA)
        and not on_surface((20, 0, 0))
        and not in_zone((45, 0, 0))
    )


@theorem
def the_root_of_a_half_is_held_between_two_bounds():
    """985/1393 is above the root of 1/2 by under 2e-7, since its square is 1/2 + 1/(2 1393^2) and
    the square of 2e-7 less is below 1/2. Every level counts that error."""
    return (
        exact("1/2") < _ROOT_HALF**2
        and exact("1/2") > (_ROOT_HALF - _ROOT_HALF_ERROR) ** 2
        and _ROOT_HALF**2 - exact("1/2") == exact(1) / (2 * 1393**2)
    )


@theorem
def the_levels_at_the_middle_of_the_zone_group_as_the_diamond_crystal_does():
    """With no potential, the 8 waves of |G|^2 = 3 share one level at Gamma. The potential of
    silicon and of germanium splits them into the single level Gamma_1, three of the valence top
    Gamma_25', three of Gamma_15, and one more, Gamma_2'. At X every level is one of a pair,
    which a shifted lattice (a glide) forces."""
    zero_si, zero_ge = (210, -40, -80), (230, -10, -60)
    out = []
    for crystal, nothing in (("Si", zero_si), ("Ge", zero_ge)):
        c, _ = _motion_unit(crystal, 20)
        # No potential: one level of the middle, then 8 at 3 c.
        bare = (
            levels_between(crystal, GAMMA, -c / 10, c / 10, 12, nothing) == 1
            and levels_between(crystal, GAMMA, 3 * c - c / 10, 3 * c + c / 10, 12, nothing) == 8
        )
        top = middle(valence_top(crystal))
        # Three levels in a window of 0.004 Rydberg about the valence top, and one pair at X.
        triple = levels_between(crystal, GAMMA, top - exact("0.002"), top + exact("0.002")) == 3
        pair = middle(level(crystal, X, 3, halvings=13))
        out.append(
            bare
            and triple
            and levels_between(crystal, X, pair - exact("0.002"), pair + exact("0.002")) == 2
        )
    return all(out)


@theorem
def silicon_has_an_indirect_gap_with_its_valley_near_85_percent_of_the_way_to_x():
    """The conduction band of silicon is lower at 0.85 of the way from the middle of the zone to X
    than at 0.75, at 0.95, or at X itself, and far lower than at Gamma and L. A parabola through
    the points at 0.75, 0.85, and 0.95 puts its bottom within 0.05 (half the spacing of those
    points, the least that three points so far apart can say) of 0.85, the place that
    Ungersboeck et al. (2007) give. The top of the valence band is at the middle of the zone, so the
    gap
    is indirect.

    This does not rest on the fitted energies: the fit was to energies at Gamma, X, and L.
    """
    low, mid, high = (
        level("Si", (n, 0, 0), 4, _CUT, centre=_BRANCH, halvings=13) for n in (30, 34, 38)
    )
    face = level("Si", X, 4, _CUT, centre=_BRANCH, halvings=13)
    edge, offset = silicon_valley_edge()
    place = exact("0.85") + middle(offset) / _PARTS
    top = valence_top("Si")
    return (
        mid < low
        and mid < high
        and mid < face
        and edge < level("Si", L, 4, _CUT, halvings=13)
        and edge < level("Si", GAMMA, 4, _CUT, halvings=13)
        and abs(place - exact("0.85")) < exact("0.05")
        and _ev(indirect_gap("Si")) > 0
        and mid > top
    )


@theorem
def germanium_has_an_indirect_gap_with_its_valleys_at_l():
    """The conduction band of germanium is lowest at L, below X and below Gamma, and the top of
    the valence band is at Gamma, so the gap is indirect and the carriers sit in 4 valleys, one at
    each pair of opposite hexagons of the zone (the 8 hexagons give 4). This matches the
    measurements, which put the valleys of germanium at L (Dresselhaus, Kip and Kittel, 1955)."""
    at_l = germanium_valley_edge()
    return (
        at_l < level("Ge", X, 4, _CUT, halvings=13)
        and at_l < level("Ge", GAMMA, 4, _CUT, halvings=13)
        and at_l > valence_top("Ge")
        and len([g for g in reciprocal_vectors(3) if squared_length(g) == 3]) // 2 == 4
    )


@theorem
def the_fitted_gaps_miss_the_measured_ones_by_more_than_the_numerical_error():
    """With the printed form factors, 59 plane waves at Gamma and at most 64 elsewhere, the indirect
    gap of silicon comes out 0.37 eV below the 1.170 eV that the Ioffe archive gives at 0 K, and
    that of germanium 0.27 eV above its 0.742 eV. The numerical error of each is 2 meV.

    That is no failure of the method as much as of the three printed numbers: when each form factor
    moves by 0.01 Ry, the gap moves by up to 0.63 eV (silicon) and 0.75 eV (germanium) added up,
    which includes the measured values. These gaps are not a prediction in the first place.
    Cohen and Bergstresser fitted their numbers to measured energies at Gamma, X, and L, and say
    that they agree to about 0.01 Ry (0.14 eV) near the gap; I did not find their own table of
    energies to compare with.
    """
    out = []
    for crystal, found in (("Si", _SI_GAP), ("Ge", _GE_GAP)):
        model = _ev(indirect_gap(crystal))
        miss = abs(middle(model) - middle(found / EV))
        reach = _sweep(_gap_estimate, crystal, 10)
        out.append(not agrees(model * EV, found) and miss > exact("0.1") and miss < reach)
    return all(out)


@theorem
def the_levels_at_gamma_x_and_l_are_held_against_the_ioffe_figures():
    """Silicon's Gamma_15 (3.399 eV above the valence top, against 3.40) and L_1 (2.008, against
    2.00) agree with the Ioffe archive's figure labels, which the fit used. Its X_1 (0.923, against
    1.20) does not, and neither does the direct gap of germanium at Gamma (1.242, against 0.80):
    the model is 0.28 eV low at X in silicon and 0.44 eV high at Gamma in germanium. The
    figure labels carry no uncertainty: see `_SI_GAP` for how it is read."""
    si, ge = valence_top("Si"), valence_top("Ge")
    return (
        agrees(in_ev(level("Si", GAMMA, 4, _CUT, halvings=13) - si), _SI_GAMMA15)
        and agrees(in_ev(level("Si", L, 4, _CUT, halvings=13) - si), _SI_L1)
        and not agrees(in_ev(level("Si", X, 4, _CUT, halvings=13) - si), _SI_X1)
        and not agrees(in_ev(level("Ge", GAMMA, 4, _CUT, halvings=13) - ge), _GE_GAMMA)
    )


@theorem
def the_curvature_of_the_valleys_gives_masses_that_cyclotron_resonance_did_not_feed_in():
    """The masses along and across a valley, from the bending of the band there (m = 2 c / E'',
    in a ball of plane waves of energy 10), are 0.861 and 0.181 for silicon, where Hensel and
    others measured 0.9163 and 0.1905: 6% and 5% light. The ratio of long to short, 4.76 +- 0.02, is
    4.81 +- 0.01 measured: 1% low, which is outside both errors. For germanium they are 1.436 and
    0.096, against Dresselhaus, Kip and Kittel's
    1.58 +- 0.04 and 0.082 +- 0.001: the long mass is 9% light and the short one 17% heavy.

    The fit did not use these numbers, so this is a real test. Moving each form factor by 0.01
    Ry moves the long masses by 0.024 (silicon) and 0.041 (germanium), added up, which does not
    reach the
    measurements. Nature disagrees with the model, as printed, by more than its form factors'
    stated accuracy.
    """
    (si_long, si_short), (ge_long, ge_short) = valley_masses("Si", 10), valley_masses("Ge", 10)
    (si_l, si_t), (ge_l, ge_t) = _SI_MASSES, _GE_MASSES
    si_reach, ge_reach = (_sweep(_axis_mass_estimate, c, 10) for c in ("Si", "Ge"))
    return (
        middle(si_long) < middle(si_l)
        and middle(si_short) < middle(si_t)
        and middle(ge_long) < middle(ge_l)
        and middle(ge_short) > middle(ge_t)
        and not agrees(si_long, si_l)
        and not agrees(ge_long, ge_l)
        and not agrees(si_long / si_short, si_l / si_t)
        and middle(si_long / si_short) < middle(si_l / si_t)
        and not agrees(ge_long / ge_short, ge_l / ge_t)
        and middle(si_l) - middle(si_long) > si_reach
        and middle(ge_l) - middle(ge_long) > ge_reach
    )


@theorem
def more_plane_waves_only_lower_the_levels_and_the_gap_is_not_yet_converged():
    """Each level of the matrix cut off at a larger energy is at most that of the smaller one,
    since a smaller matrix is a part of a larger one (Cauchy's interlacing). For silicon at Gamma
    and at L, from the ball of energy 4 to 8 to 12 the levels never rise.
    The gap at 0.85 falls from 1.03 eV at 8 to 0.80 at 12, so it is not converged
    the cut-offs here are as high as the run time allows, and larger ones were not run."""
    drops = []
    for index, k in ((3, GAMMA), (4, GAMMA), (4, L)):
        a, b, c = (middle(level("Si", k, index, cut, halvings=13)) for cut in (4, 8, _CUT))
        drops.append(a >= b >= c)
    now = _ev(level("Si", _BRANCH, 4, _CUT, halvings=13) - valence_top("Si"))
    before = _gap_estimate("Si", _ZERO)
    return all(drops) and middle(before) - middle(now) > exact("0.1")
