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

Density has a limit too, which no theory yet gives. Fuel a tokamak harder and harder and, near
a line-averaged density of n_G = I / (pi a^2), in 10^20 per m^3 when I is in MA and a in m,
the edge cools, confinement falls, and the discharge often disrupts (Greenwald). This is a fit
to many machines, not a law of physics: a column held at n/n_G below 1 is in the range where
tokamaks run, and above it is where they mostly fail. For a round column it is the earlier
Hugill limit B_t / (q R) written with the current.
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


# Greenwald's scaling, n_G [10^20 m^-3] = I [MA] / (pi a^2 [m^2]), with its units made explicit.
_per_current_density = quantity("1e20 m^-3") / quantity("1 MA/m^2")


def greenwald_density(current, minor_radius):
    """n_G = I / (pi a^2): the line-averaged density, in 10^20 per m^3 for I in MA and a in m,
    near which a tokamak's density stops rising and its discharges tend to disrupt. A column with
    no current, or none of it, has no such limit, and is refused."""
    if not _a_column_with_current(None, current, minor_radius):
        raise ChemError("give a current and a minor radius above zero")
    return _per_current_density * current / (pi * minor_radius**2)


def greenwald_fraction(density, current, minor_radius):
    """n / n_G: the line-averaged density as a share of the Greenwald density."""
    return density / greenwald_density(current, minor_radius)


def below_greenwald(density, current, minor_radius):
    """Whether a line-averaged density is below the Greenwald density: n / n_G below 1."""
    return greenwald_fraction(density, current, minor_radius) < 1


def _a_column_with_current(limit, current, minor_radius):
    """The current and the minor radius are above zero."""
    return current > quantity("0 A") and minor_radius > quantity("0 m")


@law(
    when=_a_column_with_current,
    fitted_on=(
        "the density limits of a set of tokamaks, round and shaped (among them PBX and diverted "
        "DIII), compiled by Greenwald et al., Nucl. Fusion 28, 2199 (1988), "
        "doi:10.1088/0029-5515/28/12/009; the fit as eq. (1.3) and figs. 2 and 3 of Greenwald, "
        "Plasma Phys. Control. Fusion 44, R27 (2002), doi:10.1088/0741-3335/44/8/201"
    ),
)
def greenwald_limit(limit, current, minor_radius):
    """The density limit of a tokamak agrees with `greenwald_density`, I / (pi a^2) in
    10^20 per m^3 for I in MA and a in m.

    Approximate: it is an empirical fit to many tokamaks, with no derivation. It gives the
    line-averaged density, not the density at the middle, and machines have run above it for a
    while with peaked profiles or fuel from pellets.
    """
    return agrees(limit, greenwald_density(current, minor_radius))


@theorem
def a_round_column_meets_the_hugill_limit():
    """For a round column, I / (pi a^2) = 2 B_t / (mu_0 q R) with q at its edge: the Greenwald
    density is the Hugill limit B_t / (q R), written with the current in place of q."""
    a, b, r, i = _iter
    q = edge_safety_factor(a, b, r, i)
    return greenwald_limit(_per_current_density * 2 * b / (_mu0 * q * r), i, a)


@theorem
def iter_runs_just_below_its_density_limit():
    """ITER's 15 MA in a column of minor radius 2.0 m has n_G of 1.19e20 per m^3. Its design
    (ITER-FEAT, in Greenwald 2002) runs near n/n_G of 0.9, about 1.07e20 per m^3: below the
    limit, but not by much."""
    a, i = _iter[0], _iter[3]
    n_g = greenwald_density(i, a)
    n = exact("0.9") * n_g
    return (
        greenwald_limit(n_g, i, a)
        and quantity("1.19e20 m^-3") < n_g < quantity("1.20e20 m^-3")
        and quantity("1.07e20 m^-3") < n < quantity("1.08e20 m^-3")
        and below_greenwald(n, i, a)
        and not below_greenwald(exact("1.1") * n_g, i, a)
    )


@theorem
def a_column_without_current_has_no_limit():
    """The limit is held up by the current: with no current, the law does not apply."""
    a, i = _iter[0], _iter[3]
    law = greenwald_limit
    return law.applies(quantity("1e20 m^-3"), i, a) and not law.applies(
        quantity("1e20 m^-3"), quantity("0 MA"), a
    )
