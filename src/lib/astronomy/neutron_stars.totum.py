"""Neutron stars whose neutrons also pull and push each other, as nucleons in a nucleus do.

Neutrons that only avoid each other's states hold up 0.71 suns (`compact_stars`), but a pulsar of
2.08 suns exists. The force between them makes up for it. `nuclear_matter` takes that force from
experiments on nuclei alone, so the masses and radii here are predictions, and no star was used to
choose them.

A heavier one may exist. J0952-0607 has 2.35(17) suns, weighed by the speed and the light of its
partner, and 2.08 is the most that was found by timing radio pulses. It would ask for matter stiffer
than the stiffest here, though two of its errors cover the gap. The pulsars do not all lean one way:
the size of J0437-4715 fits the middle of the range best, and the masses fit its stiff end.

Nuclei allow a range, from soft to stiff, and the middle of a heavy neutron star is up to ten times
denser than any of them. So this gives a range as well: the heaviest has between 1.5 and 2.1 suns.
How hard nuclei are to squeeze is not sure either, and moves each of these by about 0.1.

This model leaves out protons and the crust. See `neutron_star_crust` for a star built with
the cold SLy4 equation of state, with nuclei in its crust. Built with protons
and electrons, the heaviest star moves by less than 1%, and the radius of one of 1.4 suns shrinks by
up to 3%. That was worked out once outside the library, and is not checked here.

A star in a close pair is stretched by its partner's pull, and the waves of a merger carry how
much: Lambda = (2/3) k_2 (R c^2 / G M)^5, with the Love number k_2 from the tidal part of the
metric, followed out beside the structure (Hinderer). For a star of 1.4 suns, stiff matter gives
519, inside what GW170817 allows, and soft matter 60, just below it.

A separate model follows the spin of a rigid magnetic dipole in vacuum. It predicts a
braking index of 3, above the Crab's timing result of 2.519(2) for six years up to the 1975 glitch.
"""

use("sources")

_constants = use("constants")
_c, _gravity = _constants.speed_of_light, _constants.gravitational
_compact = use("compact_stars")
_matter = use("nuclear_matter")
_neutron = use("particles").neutron
_radiation = use("radiating_charges")
_simulation = use("simulation")
_middle = _simulation.middle
_solar = use("stars").solar_mass

# A MeV, and the rest energy of a neutron in MeV.
_MEV = quantity("1 MeV")
_rest = _middle(_neutron.mass * _c**2 / _MEV)

# Where the measured pulsars come from.

heavy_pulsar = measured("2.08(7)", "fonseca-2021")
"""The mass of J0740+6620 in suns, from how the gravity of its partner delays its radio pulses."""
heaviest_pulsar = measured("2.35(17)", "romani-2022")
"""The mass of J0952-0607 in suns, from the speed and the light of the star next to it."""
# The radius of J0437-4715 is 11.36 km, with an error of 0.95 upwards and 0.63 downwards.
_size_up = measured("11.36(95) km", "choudhury-2024")
_size_down = measured("11.36(63) km", "choudhury-2024")


def _one_error(seen):
    """One standard error of a measurement. Its bound holds three of them."""
    return _middle(seen) * seen.error / seen.value / 3


def _check(made):
    """Refuse anything that is not a kind of matter from `nuclear_matter`."""
    if getattr(made, "lone_push", None) is None:
        raise ChemError(f"the matter comes from `matter` in `nuclear_matter`, not {made!r}")


# Steps go along the energy of motion of the fastest neutron, as crowd^(2/3). It falls evenly
# to 0 at the surface, while the density there drops more and more steeply.
def _layer(made, motion):
    """The density, the pressure, and how fast the energy grows, at this energy of motion."""
    grows = made.grows
    if not motion > 0:
        return exact(0), exact(0), 5 * made.moving / 3 / _rest

    # The number of neutrons per volume goes as motion^(3/2). `each` times
    # the motion is the energy of one beyond its rest: the motion, less the
    # pull, plus the push.
    root = sqrt(motion)
    packed = motion * root
    pulls = made.lone_pull * root
    pushes = made.lone_push * exp((3 * grows / 2 - 1) * log(motion))
    each = made.moving - pulls + pushes

    # The pressure, and the density of energy with the rest energy in it.
    push = (2 * made.moving / 3 - pulls + grows * pushes) * motion
    dense = packed * (1 + each * motion / _rest)

    # How the energy to add one more neutron grows, next to that energy itself.
    steep = 5 * made.moving / 3 - 3 * pulls + 3 * grows * (grows + 1) * pushes / 2
    return dense, packed * push / _rest, steep / (_rest + each * motion + push)


def build(made, crowd, steps=48):
    """Build a star of neutrons from the middle outwards, with the gravity of Einstein.

    `made` is a kind of `nuclear_matter`, and `crowd` is the density in the middle, next to that of
    a nucleus. Refused if sound would outrun light there, as the formula means nothing then.

    With 48 shells, mass and radius are good to a part in 1000, compared with 192.

    The bounds of the result hold only the errors of constants such as that of gravity, about 2
    parts in 10,000. They leave out the shells, and above all the doubt about the matter. The
    stiffness of nuclei alone moves the heaviest mass by 0.1 suns, and soft and stiff matter are
    almost 0.5 apart.
    """
    _check(made)
    if steps not in range(12, 1001):
        raise ChemError(f"a star is built from 12 to 1000 shells, not {steps}")
    if not crowd > 0:
        raise ChemError(f"the density in the middle must be above zero, not {crowd}")
    if not _matter.sound_is_slower_than_light(made, crowd):
        raise ChemError(
            f"at {float(exact(crowd)):g} times the density of nuclei sound would outrun light in "
            "this matter, so use a lower density in the middle"
        )

    def layer(motion):
        """The density, the pressure, and how fast the energy grows, here."""
        return _layer(made, motion)

    # Clocks run faster further out, by as much as that energy falls (Tolman).
    def outwards(state):
        """How motion, distance squared, and mass over distance cubed change."""
        motion, square, inside = state
        dense, push, steep = layer(max(motion, exact(0)))
        further = -2 * (1 - 2 * square * inside) / (inside + push) * steep
        return exact(1), further, (dense - 3 * inside) / (2 * square) * further

    # The energy of motion in the middle goes as crowd^(2/3). It falls in equal
    # steps to 0.
    top = _middle(exp(2 * log(exact(crowd)) / 3))
    first = top / steps

    # Near the middle the density hardly changes, which gives the first shell.
    dense, push, steep = layer(top - first * exact("0.3"))
    start = (
        top - first,
        2 * first * steep / (dense / 3 + push),
        layer(top - first * exact("0.6"))[0] / 3,
    )
    start = tuple(_middle(x) for x in start)

    # Follow the shells out to the surface, and keep the last one.
    *_, (_, square, inside) = _simulation.follow(outwards, start, -start[0] / steps, steps)

    # The unit of length, in which 4 pi G = 1 and c = 1, at nuclear density.
    length = _c / sqrt(4 * pi * _gravity * made.density * _neutron.mass)
    radius = sqrt(square)
    return thing(
        "neutron star",
        crowd=exact(crowd),
        radius=radius * length,
        mass=inside * radius**3 * length * _c**2 / _gravity,
    )


def star_of(made, mass_):
    """Find the star of this matter that has this mass, if its middle is as dense as a nucleus.

    Past the heaviest star, more density gives less mass, and such a star would collapse. So it is
    looked for only below that. The search stops once the mass is right to 1 part in 10,000. What
    the bounds of `build` leave out, they leave out here too.
    """
    _check(made)
    wanted = _middle(mass_)
    if not wanted > 0 * wanted:
        raise ChemError(f"a star has a mass above zero, not {mass_}")

    # The lightest star here, with a middle as dense as a nucleus, and the
    # heaviest. Close enough is a part in 10,000.
    top, least = heaviest(made), build(made, exact(1))
    near = exact("0.0001")
    under, over = (_middle(star.mass / wanted) - 1 for star in (least, top))
    for star, gap in ((least, under), (top, over)):
        if abs(gap) <= near:
            return star
    if over < 0:
        raise ChemError(
            f"no star of this matter is that heavy: the heaviest has {top.mass / _solar} suns"
        )
    if under > 0:
        raise ChemError(
            f"no star of this matter is that light with a middle as dense as a nucleus, where it "
            f"has {least.mass / _solar} suns"
        )

    # A straight line between the two ends says where to look next. If one end stays twice in a row,
    # its gap counts for half, so that it moves as well.
    low, high = exact(1), top.crowd
    stayed = 0
    for _ in range(60):
        # Where the straight line through both ends reaches the mass.
        crowd = _middle(low - under * (high - low) / (over - under)).value
        found = build(made, crowd)
        gap = _middle(found.mass / wanted) - 1
        if abs(gap) <= near:
            return found
        if gap > 0:
            high, over = crowd, gap
            under = under / 2 if stayed == 1 else under
            stayed = 1
        else:
            low, under = crowd, gap
            over = over / 2 if stayed == -1 else over
            stayed = -1
    raise ChemError(f"no star was found with a mass of {wanted / _solar} suns")


# The heaviest star of each kind of matter, once it has been found.
_tops = {}


def _last_before_light(made, low, high):
    """The highest density where sound is still slower than light, to 1 part in a million.

    Sound is slower at `low` and not at `high`. It speeds up as neutrons are squeezed, so there is
    one such place between them.
    """
    while high - low > low / 1000000:
        # Halve the range, with sound still slower than light at `low`.
        crowd = (low + high) / 2
        if _matter.sound_is_slower_than_light(made, crowd):
            low = crowd
        else:
            high = crowd
    return low


def heaviest(made):
    """The heaviest star of this matter, with a middle at least as dense as a nucleus.

    The mass grows with that density up to a top, and then falls. First the top is passed in steps
    of one nuclear density, and then it is closed in on until its density is known to a fiftieth. So
    near the top the mass hardly changes, and this is right to 1 part in 10,000.

    In very stiff matter sound reaches the speed of light before the mass turns. Then the heaviest
    star is the one just below that density. It sits at the limit of the formula, and not at a turn
    of the mass: what matter does beyond is not known here. What the bounds of `build` leave out,
    they leave out here too.
    """
    _check(made)

    # Each kind of matter is known by its five numbers.
    key = tuple(
        getattr(made, of) for of in ("density", "grows", "moving", "lone_pull", "lone_push")
    )
    if key not in _tops:
        _tops[key] = _search_top(made)
    return _tops[key]


def _search_top(made):
    """Find the heaviest star: step up in density until the mass falls, then
    close in on the top.
    """

    def heavier(one, other):
        """The heavier of two stars."""
        return one if _middle(one.mass / other.mass) > 1 else other

    # Step up one nuclear density at a time, until the mass falls or sound would
    # outrun light.
    low, best = exact(1), build(made, exact(1))
    while True:
        high = best.crowd + 1
        outrun = not _matter.sound_is_slower_than_light(made, high)
        if outrun:
            high = _last_before_light(made, best.crowd, high)
        star = build(made, high)
        rises = heavier(star, best) is star
        if rises and not outrun:
            low, best = best.crowd, star
            continue
        best = heavier(star, best)
        break

    # The top is between `low` and `high`. Two stars inside say which end can go, and the golden
    # ratio lets one of them serve again in the next round.
    golden = exact("0.618034")

    def inside(part):
        """The star at this share of the way from `low` to `high`."""
        return build(made, (low + part * (high - low)).limit_denominator(10**6))

    left, right = inside(1 - golden), inside(golden)
    while high - low > low / 50:
        best = heavier(left, heavier(right, best))
        if heavier(left, right) is left:
            high, right = right.crowd, left
            left = inside(1 - golden)
        else:
            low, left = left.crowd, right
            right = inside(golden)
    return heavier(left, heavier(right, best))


# The heaviest stars of the softest and of the stiffest matter nuclei allow.
_softest, _stiffest = heaviest(_matter.soft), heaviest(_matter.stiff)


@theorem
def finer_shells_change_less_than_a_thousandth():
    """With 96 shells instead of 48, for a light star of stiff matter and a heavy one of soft."""

    def gaps(made, crowd):
        """How much mass and radius change, as shares, from 48 to 96 shells."""
        rough, fine = (build(made, exact(crowd), steps) for steps in (48, 96))
        return [
            abs(_middle(getattr(rough, of)) / _middle(getattr(fine, of)) - 1)
            for of in ("mass", "radius")
        ]

    return all(gap < exact("0.001") for gap in gaps(_matter.stiff, 2) + gaps(_matter.soft, 8))


@theorem
def without_the_force_the_star_is_the_one_of_free_neutrons():
    """`compact_stars` walks along another quantity, and counts neutrons at any speed.

    At a tenth of light speed both must give the same, and they do to 1%.
    """
    speed, usual = exact("1/10"), _matter.usual

    # Neutrons that neither pull nor push, and only avoid each other's states.
    free = thing(
        "free neutrons",
        density=usual.density,
        grows=exact(2),
        moving=usual.moving,
        pull=exact(0),
        push=exact(0),
        lone_pull=exact(0),
        lone_push=exact(0),
    )

    # The same density in the middle as `compact_stars` has at that speed.
    crowd = _middle(_compact.crowding(speed, _neutron.mass) / usual.density).value
    one, other = build(free, crowd), _compact.neutron_star(speed)
    return all(
        abs(_middle(getattr(one, of)) / _middle(getattr(other, of)) - 1) < exact("0.01")
        for of in ("mass", "radius")
    )


@theorem
def the_force_more_than_doubles_what_neutrons_can_hold():
    """The heaviest has 1.5 to 2.1 suns, from soft to stiff matter, and not 0.71."""
    low, high = (star.mass / _solar for star in (_softest, _stiffest))

    # The heaviest star of free neutrons.
    free = _compact.neutron_star(exact("0.83")).mass / _solar
    return 2 * free < low and exact("1.5") < low < high < exact("2.1")


@theorem
def a_heavy_pulsar_rules_out_the_softest_matter():
    """J0740+6620 has 2.08(7) suns. The softest matter falls short by over three of its errors.

    The stiffest comes within one. So a star says something about the force in nuclei that
    experiments on Earth leave open.
    """
    # One standard error below the measured mass.
    least = _middle(heavy_pulsar) - _one_error(heavy_pulsar)
    return _softest.mass < heavy_pulsar * _solar and _stiffest.mass > least * _solar


@theorem
def a_heavier_pulsar_asks_for_still_stiffer_matter():
    """J0952-0607 has 2.35(17) suns. The stiffest matter here falls short by 1.9 of its errors.

    That alone is no proof against it. But its authors add other pulsars that eat their partners,
    and find that the heaviest has over 2.09 suns, at three errors. With the usual stiffness nothing
    here holds that up. So either nuclei are stiffer than 240 MeV, or far from them the push grows
    faster than this formula says.
    """
    # How far the stiffest falls short, in standard errors.
    short = (_middle(heaviest_pulsar) - _middle(_stiffest.mass / _solar)) / _one_error(
        heaviest_pulsar
    )
    return 1 < short < 2


@theorem
def a_pulsar_nearby_has_the_size_that_nuclei_foretell():
    """J0437-4715 has 1.418 suns, and a radius from 10.73 to 12.31 km (one standard error).

    The telescope NICER found that from how its hot spots brighten and fade as it turns. Matter in
    the middle of what nuclei allow gives 11.2 km. Soft matter gives 9.2 km, over three
    errors too small.
    """
    # The radius at 1.418 suns, with usual matter and with soft.
    found, small = (
        star_of(made, exact("1.418") * _solar).radius for made in (_matter.usual, _matter.soft)
    )

    # The radius has a larger error upwards than downwards.
    nearest = _middle(_size_up)
    low, high = _one_error(_size_down), _one_error(_size_up)
    return nearest - low < found < nearest + high and small < nearest - 3 * low


@theorem
def a_heavier_neutron_star_is_not_larger():
    """From 1 to 1.8 suns, the radius of one of stiff matter changes by less than a twentieth."""
    light, heavy = (star_of(_matter.stiff, exact(m) * _solar) for m in ("1", "1.8"))
    return heavy.radius < light.radius and heavy.radius * 20 > light.radius * 19


@theorem
def its_middle_is_denser_than_any_nucleus():
    """For 1.4 suns it is between 2 and 8 times as dense, depending on the matter."""
    # 1.4 suns lies between the stars built with these densities in the middle.
    solar = exact("1.4") * _solar
    return (
        build(_matter.stiff, exact(2)).mass < solar < build(_matter.stiff, exact(4)).mass
        and build(_matter.soft, exact(6)).mass < solar < build(_matter.soft, exact(8)).mass
    )


@theorem
def a_middle_where_sound_outruns_light_is_refused():
    """In stiff matter that happens at 12 times the density of nuclei."""
    try:
        build(_matter.stiff, exact(12))
    except ChemError:
        return True
    return False


# How much a star stretches in the pull of its partner, the number a merger's waves carry.
_HINDERER = (
    "Hinderer, Tidal Love numbers of neutron stars, Astrophys. J. 677, 1216 (2008), erratum 697,"
    " 964 (2009), arXiv:0711.2420v4, eqs. 15, 16 and 23-26; Flanagan and Hinderer, Phys. Rev. D"
    " 77, 021502 (2008), doi:10.1103/PhysRevD.77.021502"
)


def love_number(compactness, ratio):
    """Hinderer's k_2 of a star of compactness C = G M / (R c^2), from y = R H'(R) / H(R) of the
    tidal part H of its metric at the surface (eq. 23)."""
    c, y = compactness, ratio
    top = 8 * c**5 / 5 * (1 - 2 * c) ** 2 * (2 + 2 * c * (y - 1) - y)
    bottom = (
        2 * c * (6 - 3 * y + 3 * c * (5 * y - 8))
        + 4 * c**3 * (13 - 11 * y + c * (3 * y - 2) + 2 * c**2 * (1 + y))
        + 3 * (1 - 2 * c) ** 2 * (2 - y + 2 * c * (y - 1)) * log(1 - 2 * c)
    )
    return top / bottom


def deformability(love, compactness):
    """Lambda = (2/3) k_2 / C^5: the quadrupole a star takes on in a tidal field, over G^4 M^5 /
    c^10."""
    return 2 * love / (3 * compactness**5)


def deformed(made, crowd, steps=48):
    """The star that `build` makes, with how much it stretches in a tidal field.

    Beside the structure it follows y = r H' / H of the l = 2 part H of the metric, as Hinderer's
    eq. 15 gives it, from y = 2 in the middle (eq. 16) to the surface, where the density has
    fallen to zero. The speed of sound needs no new derivative: the number of neutrons goes as
    the energy of motion to the 3/2, so dp/drho is 2/3 of that energy times how steeply the energy
    of one more neutron grows.
    """
    shape = build(made, crowd, steps)

    def outwards(state):
        """How motion, distance squared, mass over distance cubed, and y change."""
        motion, square, inside, ratio = state
        here = max(motion, exact(0))
        dense, push, steep = _layer(made, here)
        further = -2 * (1 - 2 * square * inside) / (inside + push) * steep
        stretch = 1 / (1 - 2 * square * inside)
        heavy = (dense + push) / (2 * here * steep / 3) if here > 0 else exact(0)
        bend = (
            stretch * square * (5 * dense + 9 * push + heavy)
            - 6 * stretch
            - 4 * stretch**2 * square**2 * (inside + push) ** 2
        )
        turns = -(ratio**2 + ratio * stretch * (1 + square * (push - dense)) + bend)
        return (
            exact(1),
            further,
            (dense - 3 * inside) / (2 * square) * further,
            turns * further / (2 * square),
        )

    top = _middle(exp(2 * log(exact(crowd)) / 3))
    first = top / steps
    dense, push, steep = _layer(made, top - first * exact("0.3"))
    start = (
        top - first,
        2 * first * steep / (dense / 3 + push),
        _layer(made, top - first * exact("0.6"))[0] / 3,
        exact(2),
    )
    start = tuple(_middle(x) for x in start)
    *_, (_, square, inside, ratio) = _simulation.follow(outwards, start, -start[0] / steps, steps)
    compactness = square * inside
    love = love_number(compactness, ratio)
    return thing(
        "stretched neutron star",
        crowd=shape.crowd,
        radius=shape.radius,
        mass=shape.mass,
        compactness=compactness,
        love=love,
        deformability=deformability(love, compactness),
    )


def _a_star_not_a_hole(stretch, love, compactness):
    """The compactness is above zero and below a half, and the Love number is not below zero.

    At C = 1/2 the surface is a horizon: a black hole has no matter to stretch, and the formula,
    with its 1 - 2C, has nothing left to say."""
    return 0 < compactness < exact("1/2") and love >= 0


@law(when=_a_star_not_a_hole, source=_HINDERER)
def tidal_deformability(stretch, love, compactness):
    """A star's tidal deformability is Lambda = (2/3) k_2 (R c^2 / G M)^5."""
    return agrees(stretch, deformability(love, compactness))


@theorem
def weak_gravity_gives_back_the_love_numbers_of_newton():
    """For a star of small compactness Hinderer's k_2 goes to Newton's (2 - y) / (2 (y + 3)) (eq.
    24): 3/4 for a ball of even density, whose y is -1, and -1/2 + 15 / (2 pi^2) = 0.2599 for a
    polytrope of index one, whose y is (pi^2 - 9) / 3 (eq. 26, as Brooker and Olle found)."""
    weak = exact("1e-4")
    polytrope = (pi**2 - 9) / 3
    newton = -exact("1/2") + 15 / (2 * pi**2)
    return (
        abs(love_number(weak, -1) - exact("3/4")) < exact("1e-3")
        and abs(love_number(weak, polytrope) - newton) < exact("1e-3")
        and abs(love_number(weak, 1) - exact("1/8")) < exact("1e-3")
        and exact("0.2599") < newton < exact("0.2600")
    )


@theorem
def the_waves_of_gw170817_allow_the_stiff_star_of_1_4_suns_and_not_the_soft():
    """LIGO and Virgo read from GW170817 that a star of 1.4 suns has Lambda = 190, between 70 and
    580 at 90%; the two sides are two measurements, as for the size of J0437-4715. Built from the
    matter of nuclei alone, the star of 1.4 suns of stiff matter is 12.4 km across with k_2 = 0.099
    and Lambda = 519, inside that range. Soft matter squeezes it to 9.3 km, k_2 = 0.049 and
    Lambda = 60, just below it: the waves, like the pulsar of 2.08 suns, ask for matter stiffer
    than the softest that nuclei allow. With 96 shells instead of 48 Lambda changes by less than
    1%. A black hole, of compactness a half, is refused."""
    up = measured("190(390)", "abbott-2018-gw170817")
    down = measured("190(120)", "abbott-2018-gw170817")
    low, high = _middle(down) - _one_error(down), _middle(up) + _one_error(up)
    heavy = 14 * _solar / 10
    soft, stiff = (
        deformed(made, star_of(made, heavy).crowd) for made in (_matter.soft, _matter.stiff)
    )
    fine = deformed(_matter.stiff, stiff.crowd, 96)
    law = tidal_deformability
    return (
        low < stiff.deformability < high
        and soft.deformability < low
        and exact("0.09") < stiff.love < exact("0.11")
        and exact("0.04") < soft.love < exact("0.06")
        and quantity("12.3 km") < stiff.radius < quantity("12.5 km")
        and quantity("9.2 km") < soft.radius < quantity("9.4 km")
        and abs(fine.deformability / stiff.deformability - 1) < exact("0.01")
        and law(stiff.deformability, stiff.love, stiff.compactness)
        and not law.applies(0, 0, exact("1/2"))
    )


_spin_rate = unknown("spin_rate", "s^-2")
_spin = unknown("spin", "s^-1")
_inertia = unknown("moment_of_inertia", "kg m^2")
_perpendicular_squared = unknown("perpendicular_moment_squared", "A^2 m^4")
_coefficient = unknown("magnetic_dipole_coefficient", "W s^4 A^-2 m^-4")
_radius = unknown("source_radius", "m")
_vacuum = unknown("vacuum")
_fixed_dipole = unknown("fixed_dipole")
_fixed_inertia = unknown("fixed_inertia")
_spin_args = (
    _spin_rate,
    _spin,
    _inertia,
    _perpendicular_squared,
    _coefficient,
    _radius,
    _vacuum,
    _fixed_dipole,
    _fixed_inertia,
)
_spin_case = [
    _spin_rate == quantity("-0.01 s^-2"),
    _spin == quantity("1 s^-1"),
    _inertia == quantity("1 kg m^2"),
    _perpendicular_squared == quantity("1 A^2 m^4"),
    _coefficient == quantity("0.01 W s^4 A^-2 m^-4"),
    _radius == quantity("1 m"),
    _vacuum == 1,
    _fixed_dipole == 1,
    _fixed_inertia == 1,
]


def _vacuum_spin_range(
    rate,
    omega,
    inertia,
    perpendicular_squared,
    coefficient,
    radius,
    vacuum,
    fixed_dipole,
    fixed_inertia,
):
    """Spin, inertia, squared transverse moment, vacuum coefficient and radius are positive.
    Surface speed is below c/40, and the magnitude of spin acceleration is at most Ω²/40.
    Vacuum, fixed dipole and fixed inertia must each be 1.
    """
    return (
        omega > 0,
        inertia > 0,
        perpendicular_squared > 0,
        coefficient > 0,
        radius > 0,
        40 * radius * omega < _c,
        -(omega**2) <= 40 * rate,
        40 * rate <= omega**2,
        vacuum == 1,
        fixed_dipole == 1,
        fixed_inertia == 1,
    )


@law(
    when=_vacuum_spin_range,
    over=_spin_args,
    from_=[
        (
            _radiation.magnetic_dipole_radiation,
            (
                -_inertia * _spin * _spin_rate,
                _perpendicular_squared * _spin**4,
                _coefficient,
                _radius * _spin / _c,
                0,
                _radius * _spin / _c,
            ),
        ),
    ],
    example=_spin_case,
    agreement=True,
)
def vacuum_dipole_spin_down(
    rate,
    omega,
    inertia,
    perpendicular_squared,
    coefficient,
    radius,
    vacuum,
    fixed_dipole,
    fixed_inertia,
):
    """A rigid vacuum dipole loses spin at Ω̇ = -μ₀ m⊥² Ω³/(6π I c³).

    All rotational energy lost, -I Ω Ω̇, goes into magnetic-dipole radiation.
    The magnetic field strength and inclination stay fixed, so m⊥ is constant.
    In the slow spin-down approximation, m̈ is the centripetal term of the rotating
    moment, with squared norm m⊥² Ω⁴. The omitted tangential term from Ω̇ is
    perpendicular to it and adds at most 1/1600 of this power in the stated range.
    Take the radiation in the far-zone limit and pass the coefficient from
    `radiating_charges.magnetic_dipole_coefficient`.
    """
    return inertia * rate, -coefficient * perpendicular_squared * omega**3


def _vacuum_braking_range(rate, *rest):
    """The vacuum spin-down range holds and the spin rate is decreasing (Ω̇ < 0)."""
    return (*_vacuum_spin_range(rate, *rest), rate < 0)


vacuum_dipole_index = 3
"""The braking index for leading magnetic-dipole losses with fixed torque coefficient."""


@law(
    when=_vacuum_braking_range,
    over=_spin_args,
    from_=[vacuum_dipole_spin_down],
    example=_spin_case,
    agreement=True,
)
def vacuum_dipole_braking_index(
    rate,
    omega,
    inertia,
    perpendicular_squared,
    coefficient,
    radius,
    vacuum,
    fixed_dipole,
    fixed_inertia,
):
    """The braking index Ω Ω̈ / Ω̇² equals 3 in the fixed vacuum dipole model.

    Take the time derivative of the cubic spin-down law. Only Ω changes on its
    right-hand side. Multiply through by I² Ω̇² to state the result without division.
    """
    inertia_times_acceleration = change(
        -coefficient * perpendicular_squared * omega**3, [(omega, rate)]
    )
    return inertia * omega * inertia_times_acceleration, vacuum_dipole_index * (inertia * rate) ** 2


@theorem
def the_vacuum_dipole_laws_stop_when_their_assumptions_fail():
    """A slowly rotating vacuum dipole spins down. Changing its field or inertia is outside."""
    rate, spin = quantity("-0.01 s^-2"), quantity("1 s^-1")
    inertia, moment_squared = quantity("1 kg m^2"), quantity("1 A^2 m^4")
    coefficient, radius = quantity("0.01 W s^4 A^-2 m^-4"), quantity("1 m")
    inputs = (spin, inertia, moment_squared, coefficient, radius)
    return (
        vacuum_dipole_spin_down(rate, *inputs, 1, 1, 1)
        and vacuum_dipole_braking_index(rate, *inputs, 1, 1, 1)
        and not vacuum_dipole_spin_down.applies(rate, *inputs, 0, 1, 1)
        and not vacuum_dipole_spin_down.applies(rate, *inputs, 1, 0, 1)
        and not vacuum_dipole_spin_down.applies(rate, *inputs, 1, 1, 0)
        and not vacuum_dipole_braking_index.applies(0 * rate, *inputs, 1, 1, 1)
    )


# Section 4, the six-year fit ending at the 1975 glitch.
crab_braking_index = measured("2.519(2)", "lyne-2015-crab")
"""The Crab's braking index from six years of timing up to MJD 42447 (the 1975 glitch)."""


@theorem
def the_crab_has_a_lower_braking_index_than_a_vacuum_dipole():
    """The six years of pulse timing up to the 1975 glitch give 2.519 ± 0.002, 0.481 below 3.

    Lyne et al. (2015), §4, fit the slope of the frequency derivative after correcting
    for persistent glitch steps. The index is computed from frequency and its derivatives alone.
    The miss rules out a fixed vacuum dipole as the whole spin-down model for this interval.
    The same paper gives a separate 1968 to 2013 mean of 2.342(1) across glitches.
    """
    miss = vacuum_dipole_index - crab_braking_index
    return exact("0.474") < miss < exact("0.488")
