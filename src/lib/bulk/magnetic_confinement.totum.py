"""Hot plasma held in a ring by magnetic field: the safety factor of a tokamak.

A tokamak bends a column of plasma into a ring of major radius R and minor radius a. Coils make
a strong field B_t the long way round (toroidal); a current I in the plasma itself makes a
weaker field B_p round the short way (poloidal), mu_0 I / (2 pi r) at a distance r from the
middle of the column, as round any wire. Together they twist each field line into a helix. The
safety factor q is how many times a line goes the long way round for each time it goes the short
way: q = r B_t / (R B_p). At the edge of a column with a round cross section,
q(a) = 2 pi a^2 B_t / (mu_0 R I).

When q at the edge falls below 1, a line closes on itself after less than one turn the long way,
and the whole column can kink into a helix and hit the wall (Kruskal and Shafranov): too much
current for the field. Real machines shape the column tall, which raises q for the same
current; this round cylinder leaves that out.
"""

_magnetism = use("magnetism")
_mu0 = use("constants").vacuum_permeability


def poloidal_field(current, radius):
    """The field round the short way at `radius` from the middle of a column carrying `current`
    inside that radius: mu_0 I / (2 pi r), the field of a wire."""
    return _magnetism.field_of_wire(current, radius)


def safety_factor(radius, toroidal, major_radius, poloidal):
    """q = r B_t / (R B_p): turns the long way for each turn the short way."""
    return radius * toroidal / (major_radius * poloidal)


def edge_safety_factor(minor_radius, toroidal, major_radius, current):
    """q at the edge of a round column: 2 pi a^2 B_t / (mu_0 R I)."""
    return 2 * pi * minor_radius**2 * toroidal / (_mu0 * major_radius * current)


def kink_free(edge_q):
    """Whether a column is safe from the kink of its whole current: q at its edge above 1."""
    return edge_q > 1


def _a_thin_ring(edge_q, minor_radius, toroidal, major_radius, current):
    """The radii, the field, and the current are above zero, and the column is thinner than the
    ring is wide: a below R."""
    return (
        quantity("0 m") < minor_radius < major_radius
        and toroidal > quantity("0 T")
        and current > quantity("0 A")
    )


@law(
    when=_a_thin_ring,
    source=(
        "Kruskal and Schwarzschild, Proc. R. Soc. A 223, 348 (1954), "
        "doi:10.1098/rspa.1954.0120; Wesson, Tokamaks, chapter 3; q = r B_t / (R B_p) as in "
        "the Wikipedia article Safety factor (plasma physics)"
    ),
)
def cylinder_safety_factor(edge_q, minor_radius, toroidal, major_radius, current):
    """The safety factor at the edge of a round column agrees with `edge_safety_factor`,
    2 pi a^2 B_t / (mu_0 R I).

    Approximate: it treats the ring as a straight cylinder bent round, which needs a much
    smaller than R, and a round cross section; a column shaped tall has a larger q for the same
    current, and the toroidal field falls as 1/R across the column.
    """
    return agrees(edge_q, edge_safety_factor(minor_radius, toroidal, major_radius, current))


@theorem
def the_edge_q_is_the_pitch_of_the_field_of_the_current():
    """With the poloidal field of a wire at the edge, q = a B_t / (R B_p) is the edge formula:
    the safety factor is the field of the current, compared with the field of the coils."""
    a, b, r, i = quantity("0.5 m"), quantity("3 T"), quantity("2 m"), quantity("1 MA")
    q = safety_factor(a, b, r, poloidal_field(i, a))
    return cylinder_safety_factor(q, a, b, r, i)


# ITER's reference burn (Parail et al. 2013, table 1): R = 6.2 m, a = 2.0 m, B_t = 5.3 T on the
# axis, and 15 MA. These are design values, printed without errors; only their centres are used.
_iter = (quantity("2.0 m"), quantity("5.3 T"), quantity("6.2 m"), quantity("15 MA"))


@theorem
def a_round_iter_would_be_only_just_safe():
    """As a round cylinder, ITER's reference burn has q at the edge of 1.14: above 1, but only
    just. Twice the current, and it would kink."""
    a, b, r, i = _iter
    q = edge_safety_factor(a, b, r, i)
    return (
        cylinder_safety_factor(q, a, b, r, i)
        and exact("1.13") < q < exact("1.15")
        and kink_free(q)
        and not kink_free(edge_safety_factor(a, b, r, 2 * i))
    )


@theorem
def a_column_as_wide_as_its_ring_is_refused():
    """The column must be thinner than the ring: a = R is no torus."""
    a, b, r, i = _iter
    law = cylinder_safety_factor
    return law.applies(1, a, b, r, i) and not law.applies(1, r, b, r, i)
