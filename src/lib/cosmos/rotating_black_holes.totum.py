"""Black holes that turn, and why they are warm.

A black hole has only a mass, a turn, and a charge. It drags space around with it. Its edge
never shrinks in a collision, just as disorder never shrinks, and quantum mechanics says that
this is no accident: a black hole has an entropy, a temperature, and an end.

Where no units are given, G = c = 1 and lengths are in units of the mass.
"""

from totum.units import middle

_calculus = use("calculus")
_constants = use("constants")
_boltzmann, _c = _constants.boltzmann, _constants.speed_of_light
_gravity, _hbar = _constants.gravitational, _constants.reduced_planck
_curved = use("curved_spacetime")
_einstein = use("einstein_equations")
_expansion = use("expansion")
_orbits = use("orbits")
_stars = use("stars")

# The Sun's mass, where the measurements come from, and a year.
_solar = _stars.solar_mass
_EHT = "Event Horizon Telescope, ApJL 875, L1 (2019)"
_PROBE = "Everitt et al., PRL 106, 221101 (2011)"
_year = quantity("1 yr")
_mas = _constants.arcsecond / 1000
"""A thousandth of an arcsecond."""


def horizon(mass_, turn):
    """How far out the edge is. `turn` is the angular momentum divided by the mass."""
    # The outer root of r^2 - 2 M r + a^2 = 0, the Delta of Kerr's metric.
    return mass_ + sqrt(mass_**2 - turn**2)


def edge_area(mass_, turn):
    """The area of the edge."""
    # 4 pi (r^2 + a^2), which is 8 pi M r at the edge.
    return 8 * pi * mass_ * horizon(mass_, turn)


def drag_at_edge(mass_, turn):
    """How fast the edge goes round, which everything that falls in must follow."""
    return turn / (2 * mass_ * horizon(mass_, turn))


def edge_gravity(mass_, turn):
    """The pull at the edge, as measured by a rope held from far away."""
    return (horizon(mass_, turn) - mass_) / (2 * mass_ * horizon(mass_, turn))


def orbit_pace(distance, turn):
    """The angle per time of a circular orbit around one unit of mass, over the equator."""
    return 1 / (sqrt(distance) ** 3 + turn)


def orbit_energy(distance, turn):
    """The energy of such an orbit, as a share of m c^2."""
    root = _calculus.root(distance)
    slow = turn / root**3
    return (1 - 2 / distance + slow) / _calculus.root(1 - 3 / distance + 2 * slow)


def turn_with_last_orbit(distance):
    """The turn for which this is the last circle that does not fall in (Bardeen and others)."""
    return sqrt(distance) * (4 - sqrt(3 * distance - 2)) / 3


def temperature(mass_):
    """How warm a black hole without turn looks from far away (Hawking, 1974)."""
    return _hbar * _c**3 / (8 * pi * _gravity * mass_ * _boltzmann)


def entropy(mass_):
    """The disorder of a black hole: a quarter of its edge, in the smallest areas (Bekenstein)."""
    # The Schwarzschild radius, and the Planck area, hbar G / c^3.
    radius = 2 * _gravity * mass_ / _c**2
    smallest = _hbar * _gravity / _c**3
    return _boltzmann * 4 * pi * radius**2 / (4 * smallest)


def life_left(mass_):
    """How long until it has shone itself away, if it gives out light alone and takes in none."""
    return 5120 * pi * _gravity**2 * mass_**3 / (_hbar * _c**4)


@law
def edges_never_shrink(before, after):
    """In a collision the total area of the edges cannot go down (Hawking, 1971).

    Each black hole is a mass and a turn. This leaves out the light that slowly escapes.
    """
    total = sum(edge_area(*hole) for hole in before)
    return agrees(total, edge_area(*after)) or total < edge_area(*after)


@law
def small_changes_balance(mass_, turn):
    """Energy in = warmth in + work of turning: dM = k dA / 8 pi + W dJ.

    It is the first law of thermodynamics, with the pull k at the edge in place of temperature.
    """
    # Mass and turning, as numbers that carry their own slopes.
    m, j = _calculus.variables(mass_, mass_ * turn, order=1)

    # The area over 8 pi, as a function of both.
    area = m**2 + _calculus.root(m**4 - j**2)

    # How the area grows with mass and with turning.
    by_mass, by_turn = (_calculus.derivative(area, i).value for i in (0, 1))
    pull, pace = edge_gravity(mass_, turn), drag_at_edge(mass_, turn)
    return agrees(pull * by_mass, 1) and agrees(pull * by_turn, -pace)


@theorem
def circles_follow_from_the_curvature():
    """An orbit at 4 and one at 9, around a hole with turn 3/5. No force is left over, exactly."""

    def left_over(distance, root):
        """The force left on a circle at this distance, the square of `root`."""
        turn = exact("3/5")
        pace = 1 / (exact(root) ** 3 + turn)
        paths = _einstein.Curvature(_einstein.kerr(1, turn), (0, distance, 0, 0)).paths[1]

        # The outward part of the path equation, for a circle at this pace.
        return paths[0][0] + 2 * pace * paths[0][3] + pace**2 * paths[3][3]

    return left_over(4, 2) == 0 == left_over(9, 3) and agrees(
        orbit_pace(exact(4), exact("3/5")), 1 / exact("8.6")
    )


@theorem
def inside_the_last_orbit_everything_falls():
    """The energy of a circle is least there. Without turn it is at 6, and at full turn, at 1."""
    radii = [exact(x) for x in ("2", "4", "6", "8")]

    def is_last(distance, turn):
        """Whether the energy of a circle is least at this distance."""
        return agrees(_calculus.slope(lambda r: orbit_energy(r, turn), distance), 0)

    return (
        all(
            is_last(x, turn_with_last_orbit(x))
            and agrees(orbit_energy(x, turn_with_last_orbit(x)) ** 2, 1 - 2 / (3 * x))
            for x in radii
        )
        and agrees(turn_with_last_orbit(exact(6)), 0)
        and agrees(turn_with_last_orbit(exact(1)), 1)
    )


@theorem
def falling_in_frees_more_than_fusion():
    """Gas that spirals in gives up 5.7% of its m c^2, and 42% at full turn. Fusion gives 0.7%."""
    # Gas on the last orbit, at r, keeps sqrt(1 - 2 / (3 r)) of its m c^2.
    still, full = (1 - sqrt(1 - 2 / (3 * exact(r))) for r in (6, 1))
    four_protons = 4 * use("particles").proton.mass * _c**2
    fusion = _stars.fusion_energy() / four_protons
    return (
        exact("0.057") < still < exact("0.058")
        and exact("0.42") < full < exact("0.43")
        and fusion < still / 8
    )


@theorem
def space_itself_is_dragged_round():
    """A thing dropped without any turn still goes round, and at the edge it keeps its pace."""
    # A hole of mass 5 and turn 3, whose edge is at 9, and a place just outside.
    hole, turn = exact(5), exact(3)
    near = 9 + exact("1e-9")
    table = _einstein.kerr(hole, turn)(0, near, exact(0), 0)

    # A thing with no turning of its own goes round at this pace.
    pace = -table[0][3] / table[3][3]
    return agrees(horizon(hole, turn), 9) and abs(pace - drag_at_edge(hole, turn)) < exact("1e-9")


@theorem
def the_laws_of_black_holes_are_those_of_heat():
    """Small changes of two holes balance as in the first law of heat."""
    return small_changes_balance(exact(5), exact(3)) and small_changes_balance(exact(13), exact(5))


@theorem
def a_turning_hole_stores_energy():
    """Slowing it down at a fixed area frees up to 29% of its mass (Penrose; Christodoulou)."""
    # The mass left once a hole at full turn is slowed, with its area kept.
    left = sqrt(edge_area(exact(1), exact(1)) / (16 * pi))
    return exact("0.292") < 1 - left < exact("0.293")


@theorem
def the_first_collision_seen_obeyed_the_area_law():
    """GW150914: 35.8 and 29.1 suns made 62.0 with a turn of 0.67 (PRL 116, 241102).

    The edges grew even if the first two did not turn, when they are largest. If all that was
    sent out had been the most that the law allows, only 46 suns would be left.
    """
    # Before, taken without turn, and after, with its turn in units of mass.
    before = [(exact("35.8"), 0), (exact("29.1"), 0)]
    after = (exact("62.0"), exact("0.67") * 62)

    # The least mass with the area of the first two.
    least = sqrt(exact("35.8") ** 2 + exact("29.1") ** 2)
    return (
        edges_never_shrink(before, after)
        and not edges_never_shrink(before, (exact(45), exact(0)))
        and exact(46) < least < exact(47)
    )


@theorem
def a_black_hole_of_one_sun_is_colder_than_space():
    """62 billionths of a kelvin. So today it takes in more than it gives out."""
    warmth = temperature(_solar)
    return quantity("6.1e-8 K") < warmth < quantity("6.2e-8 K") and (
        warmth < _expansion.background_temperature
    )


@theorem
def entropy_and_temperature_fit_together():
    """Adding energy E to a hole adds E / T to its entropy, as for anything warm."""
    slope = _calculus.slope(entropy, _solar)
    return agrees(slope * temperature(_solar) / _c**2, 1)


@theorem
def black_holes_fade_away():
    """The life follows from shining as a black body with the area of the edge.

    One of one sun lasts 2e67 years. One of 170 million tonnes, made at the beginning, would
    be ending about now.
    """

    def shining(mass_):
        """The light of a black body as large as the edge, and as warm."""
        return _stars.brightness(_curved.schwarzschild_radius(_gravity * mass_), temperature(mass_))

    # With a power that grows as 1 / M^2, it lasts M c^2 / (3 L).
    added = _solar * _c**2 / (3 * shining(_solar))

    # A hole of 170 million tonnes.
    small = life_left(quantity("1.7e11 kg"))
    return (
        agrees(added / life_left(_solar), 1)
        and exact("2.0e67") < life_left(_solar) / _year < exact("2.2e67")
        and quantity("1.2e10 day") * 365 < small < quantity("1.5e10 day") * 365
    )


@theorem
def light_can_circle_at_one_and_a_half_radii():
    """At r = 3 M light goes round, which makes the dark disk look 27^(1/2) M wide."""
    # Light on a circle at 3: its pace squared, from the metric.
    table = _einstein.Curvature(_einstein.kerr(1, 0), (0, 3, 0, 0))
    squared = -table.metric[0][0] / table.metric[3][3]
    return squared == exact("1/27") and (table.paths[1][0][0] + squared * table.paths[1][3][3] == 0)


@theorem
def the_picture_of_m87_has_the_right_size():
    """Stars that circle it say 6.2 billion suns (+1.1, -0.6), at 16.8(8) megaparsecs.

    That makes a shadow of 38 millionths of an arcsecond, give or take 10. Seen: a ring of 42(3).
    The gap is less than one standard error. The better known 6.5 billion suns come from the
    picture, so they cannot be used to test it.
    """
    mass_ = measured("6.2(11)e9", _EHT) * _solar  # The larger of the two errors.
    distance = measured("16.8(8)", _EHT) * _expansion.megaparsec

    # The shadow is sqrt(27) G M / c^2 in radius, in millionths of an arcsecond.
    across = 2 * sqrt(27) * _gravity * mass_ / (_c**2 * distance) / _mas * 1000
    seen = measured("42(3)", _EHT)

    # What is measured carries three standard errors.
    return 37 < middle(across) < 39 and abs(middle(across - seen)) < across.error / 3


@theorem
def gyroscopes_felt_the_earth_turn():
    """Gravity Probe B flew 642 km up from 2004 to 2005, with four balls that kept spinning.

    Curved space should tilt them by 6606 thousandths of an arcsecond a year, and the dragging
    by 39. Seen: 6601.8 and 37.2.
    """
    earth = _orbits.earth
    r = quantity("7027.4 km")  # Half the length of its orbit, from the press kit of the mission.

    # How fast curved space tilts a gyroscope in orbit at r.
    tilt = sqrt(earth.pull / r**3) * 3 * earth.pull / (2 * _c**2 * r)

    # How hard the Earth is to turn is 0.3307 M R^2 (IERS Conventions 2010).
    # Use the WGS 84 reference rotation rate.
    spin = exact("0.3307") * earth.pull * earth.radius**2 * _constants.earth_wgs84_angular_velocity
    star = cos(exact("16.84") * pi / 180)  # The guide star is this far from the equator.

    # How fast the Earth's turning drags the gyroscope round.
    drag = spin / (2 * _c**2 * r**3) * star
    return (
        agrees(tilt * _year / _mas, measured("6601.8(183)", _PROBE))
        and abs(tilt * _year / _mas - exact("6606.1")) < 20
        and agrees(drag * _year / _mas, measured("37.2(72)", _PROBE), within=22)
        and abs(drag * _year / _mas - exact("39.2")) < exact("0.5")
    )
