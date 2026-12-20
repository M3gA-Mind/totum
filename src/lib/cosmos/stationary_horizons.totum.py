"""Killing horizons in regular stationary, axisymmetric charts.

A Killing horizon is a null hypersurface whose normal is a Killing vector. Here the chart
has coordinates (v, r, u, phi) and its metric depends only on r and u. At r = R the
generator is chi = ∂v + Ω ∂phi, where Ω is constant and the coefficient of the chosen
time translation is one. The caller supplies the time normalization. For Kerr-Newman
the time translation agrees with the unit time translation at infinity.

Use `kerr_newman_horizon(25, 3, -4).section(0)` for the surface gravity and squared
area density on the equator, in units G = c = 1. The inputs are outer radius R, spin
parameter a = J/M, and charge Q. This parameterization keeps the horizon exact for
rational inputs. It covers R > 0 and a² + Q² < R², with either sign of a and Q.

The geometric check is local to the supplied chart. Constancy across a patch is checked
by applying it with an unknown angular coordinate and proving a single value throughout
that patch. The first law here compares nearby subextremal Kerr-Newman solutions.
"""

_calculus = use("calculus")


class KillingHorizon:
    """A candidate r = radius surface with generator ∂v + angular_velocity ∂phi.

    Supply a smooth metric function of (r, u) for the coordinates (v, r, u, phi).
    Independence of v and phi makes the constant linear combination a Killing vector.
    The metric must be regular at the horizon and use signature (-+++).
    """

    def __init__(self, metric, radius, angular_velocity=0):
        self.metric = metric
        self.radius = radius
        self.angular_velocity = angular_velocity

    def section(self, u):
        """Check the horizon at u and return (surface gravity, squared area density).

        The metric must be symmetric. The lowered generator must be a nonzero
        multiple of dr, and the (u, phi) cut must be spacelike. These conditions
        also ensure the metric is nondegenerate and the surface is null.
        """
        r, angle = _calculus.variables(self.radius, u, order=1)
        series = self.metric(r, angle)
        if len(series) != 4 or any(len(row) != 4 for row in series):
            raise ChemError("give a four by four horizon metric")
        table = [
            [
                entry.value if isinstance(entry, _calculus.Series) else exact(1) * entry
                for entry in row
            ]
            for row in series
        ]
        if any(table[i][j] != table[j][i] for i in range(4) for j in range(i)):
            raise ChemError("give a symmetric horizon metric")
        omega = self.angular_velocity
        normal = [row[0] + omega * row[3] for row in table]
        if normal[0] != 0 or normal[2] != 0 or normal[3] != 0 or normal[1] == 0:
            raise ChemError("the horizon generator must be normal to r = radius and nonzero")
        cut = table[2][2] * table[3][3] - table[2][3] ** 2
        if not (table[2][2] > 0 and cut > 0):
            raise ChemError("give a spacelike horizon cut")

        # For a Killing vector, nabla_chi chi_flat = -d(chi^2)/2. Its tangential
        # derivatives vanish on a null patch, so the radial component determines κ.
        def norm_slope(direction):
            tt, tp, pp = (
                _calculus.derivative(entry, direction).value
                if isinstance(entry, _calculus.Series)
                else 0
                for entry in (series[0][0], series[0][3], series[3][3])
            )
            return tt + 2 * omega * tp + omega**2 * pp

        if norm_slope(1) != 0:
            raise ChemError("the squared generator norm must be constant along the cut")
        return -norm_slope(0) / (2 * normal[1]), cut


def _mass(radius, turn, charge_):
    """Solve Δ(R) = 0 for M. R > M then selects the outer root."""
    return (radius**2 + turn**2 + charge_**2) / (2 * radius)


def _area_scale(radius, turn):
    """The area divided by 4 pi, as checked from the induced metric below."""
    return radius**2 + turn**2


def _surface_gravity(radius, turn, mass_):
    """The radial surface gravity to be checked against the Killing generator."""
    return (radius - mass_) / _area_scale(radius, turn)


def _angular_velocity(radius, turn):
    """The coefficient of the axial Killing vector in the horizon generator."""
    return turn / _area_scale(radius, turn)


def _voltage(radius, turn, charge_):
    """The electric potential to be checked against -A(chi)."""
    return charge_ * radius / _area_scale(radius, turn)


def _potential(r, u, turn, charge_):
    """Components of the regular electric potential in the ingoing chart."""
    time = -(r * charge_) / (r**2 + turn**2 * u**2)
    return (time, 0, 0, -time * (turn * (1 - u**2)))


def _ingoing_metric(mass_, turn, charge_):
    """Kerr-Newman in ingoing coordinates, with u the cosine of colatitude.

    From Boyer-Lindquist coordinates use dv = dt + (r²+a²) dr/Δ and
    dphi = dphi_BL + a dr/Δ. The dr² coefficient cancels, leaving a smooth
    metric at Δ = 0 away from the polar axis. The potential in this chart
    drops the pure radial gauge term Qr dr/Δ and goes to zero at infinity.
    Source: Adamo and Newman, Scholarpedia 9(10):31791 (2014).
    """

    def metric(r, u):
        if not -1 < u.value < 1:
            raise ChemError("give a Kerr-Newman cut away from the polar axis, with -1 < u < 1")
        side = 1 - u**2
        around = r**2 + u**2 * turn**2
        pull = (r * (2 * mass_) - charge_**2) / around
        axial = side * turn
        drag = -pull * axial
        return [
            [pull - 1, 1, 0, drag],
            [1, 0, 0, -axial],
            [0, 0, around / side, 0],
            [drag, -axial, 0, (r**2 + turn**2 - drag * turn) * side],
        ]

    return metric


def _outer_radius(radius, turn, charge_):
    """Require the positive, strictly outer root of Δ."""
    if not (radius > 0 and radius**2 > turn**2 + charge_**2):
        raise ChemError("give an outer radius R > 0 with a^2 + Q^2 < R^2")


def kerr_newman_horizon(radius, turn, charge_):
    """The subextremal outer horizon with its asymptotically normalized generator.

    Give R > 0 and a² + Q² < R². Evaluate its section at -1 < u < 1.
    """
    _outer_radius(radius, turn, charge_)
    return KillingHorizon(
        _ingoing_metric(_mass(radius, turn, charge_), turn, charge_),
        radius,
        _angular_velocity(radius, turn),
    )


def kerr_newman_first_law(radius, turn, charge_, radius_rate, turn_rate, charge_rate):
    """Check dM = κ dA/(8 pi) + Ω dJ + Φ dQ for a subextremal KN variation.

    Vary R, a, and Q independently. Since ∂M/∂R = (R-M)/R > 0, these
    describe every tangent variation of M, a, and Q. A = 4 pi (R²+a²)
    and J = Ma. The geometry theorem checks κ, Ω and Φ in the same normalization.
    """
    _outer_radius(radius, turn, charge_)
    r, a, q = _calculus.variables(radius, turn, charge_, order=1)
    mass, area = _mass(r, a, q), _area_scale(r, a)
    rates = (radius_rate, turn_rate, charge_rate)

    def rate(series):
        return sum(_calculus.derivative(series, i).value * rates[i] for i in range(3))

    pull = _surface_gravity(radius, turn, mass.value)
    omega = _angular_velocity(radius, turn)
    voltage = _voltage(radius, turn, charge_)
    return rate(mass) == pull * rate(area) / 2 + omega * rate(mass * a) + voltage * charge_rate


@theorem
def kerr_newman_has_constant_surface_gravity_and_potential():
    """The regular outer horizon has κ = (R-M)/(R²+a²) and Φ = QR/(R²+a²).

    The induced area density is R²+a² in the cosine coordinate, giving
    A = 4 pi (R²+a²) over the sphere. Both signs of a and Q are included.
    """
    radius, turn, charge_ = unknown("R", above=0), unknown("a"), unknown("Q")
    u = unknown("u")
    with given(
        turn**2 + charge_**2 < radius**2,
        u > -1,
        u < 1,
        example=[radius == 25, turn == 3, charge_ == -4, u == exact("1/2")],
    ):
        horizon = kerr_newman_horizon(radius, turn, charge_)
        pull, area_squared = horizon.section(u)
        scale = _area_scale(radius, turn)
        mass = _mass(radius, turn, charge_)
        potential = _potential(radius, u, turn, charge_)
        return (
            show(radius**2 - 2 * mass * radius + turn**2 + charge_**2 == 0)
            and show(radius > mass)
            and show(pull == _surface_gravity(radius, turn, mass))
            and show(area_squared == scale**2)
            and show(
                -potential[0] - horizon.angular_velocity * potential[3]
                == _voltage(radius, turn, charge_)
            )
        )


@theorem
def the_charged_first_law_holds_for_every_subextremal_variation():
    """The electric work Φ dQ balances the first law for independent changes of R, a and Q."""
    radius, turn, charge_ = unknown("R", above=0), unknown("a"), unknown("Q")
    dr, da, dq = unknown("dR"), unknown("da"), unknown("dQ")
    with given(
        turn**2 + charge_**2 < radius**2,
        example=[radius == 25, turn == 3, charge_ == -4, dr == 0, da == 0, dq == 1],
    ):
        return show(kerr_newman_first_law(radius, turn, charge_, dr, da, dq))


@theorem
def scaling_the_charged_first_law_gives_smarrs_formula():
    """Along a common length scaling, M and Q have degree one while A and J have degree two."""
    radius, turn, charge_ = unknown("R", above=0), unknown("a"), unknown("Q")
    with given(
        turn**2 + charge_**2 < radius**2,
        example=[radius == 25, turn == 3, charge_ == -4],
    ):
        (length,) = _calculus.variables(1, order=1)
        r, a, q = length * radius, length * turn, length * charge_
        scaled_mass, scaled_area = _mass(r, a, q), _area_scale(r, a)
        mass, area, momentum = scaled_mass.value, scaled_area.value, scaled_mass.value * turn
        pull = _surface_gravity(radius, turn, mass)
        omega, voltage = _angular_velocity(radius, turn), _voltage(radius, turn, charge_)
        return (
            show(_calculus.derivative(scaled_mass, 0).value == mass)
            and show(_calculus.derivative(scaled_area, 0).value == 2 * area)
            and show(_calculus.derivative(scaled_mass * a, 0).value == 2 * momentum)
            and show(kerr_newman_first_law(radius, turn, charge_, radius, turn, charge_))
            and show(mass == pull * area + 2 * omega * momentum + voltage * charge_)
        )
