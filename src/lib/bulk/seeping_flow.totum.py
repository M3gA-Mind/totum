"""Water seeping through sand: Darcy's law, and Kozeny and Carman's guess at the permeability.

Darcy found in 1856, by pouring water through sand filters in Dijon, that the flow is proportional
to the push and inversely proportional to the length of the sand. With a pressure gradient and a
viscosity it reads: flux = permeability / viscosity * gradient. Permeability depends on the sand
alone. Raw physics here is a bundle of narrow pipes, each one obeying Hagen and Poiseuille in
`viscous_flow`. Kozeny's guess says what the permeability of such a bundle is, from how much room
and how much wall it has.

The same slow, viscous water carries the stirring of a swimming cell: far from it the flow is
that of a force dipole, and falls off as 1 / r^2.
"""

from totum import *

use("sources")

_viscous = use("viscous_flow")
_fluids = use("fluids")
_gravity = use("constants").standard_gravity

# The page gives no uncertainty; each number is taken to be off by one unit in its last digit.
_VISCOSITY = measured("1.3077(5) mPa s", "wikipedia-water-data")
_DENSITY = measured("0.9997026(5) g/cm^3", "wikipedia-water-data")
_DAY = quantity("1 day")
_QUANTITY = type(quantity("1 m"))
_FRACTION = type(exact("0.5"))
_NO_UNIT = (quantity("1 m") / quantity("1 m")).dimension


def _need(x, unit, what):
    """Refuse anything that is not a quantity in `unit`, above zero."""
    if (
        isinstance(x, bool)
        or not isinstance(x, _QUANTITY)
        or x.dimension != quantity(f"1 {unit}").dimension
    ):
        raise ChemError(f'{what} must be a quantity in {unit}, such as quantity("1 {unit}")')
    if x.value <= 0:
        raise ChemError(f"{what} must be above zero")


def _share(x):
    """Refuse a porosity that is not a plain number between 0 and 1."""
    plain = isinstance(x, int | _FRACTION) or (isinstance(x, _QUANTITY) and x.dimension == _NO_UNIT)
    if isinstance(x, bool) or not plain:
        raise ChemError('a porosity is a plain number between 0 and 1, such as exact("0.38")')
    if not 0 < x < 1:
        raise ChemError("a pack needs a porosity between 0 and 1")


def _fits(*checks):
    """Whether every (value, unit) pair is a quantity above zero, for ranges, which never raise."""
    try:
        for x, unit in checks:
            _need(x, unit, "a value")
    except ChemError:
        return False
    return True


def _below(x, limit):
    """Whether `x` is surely below `limit`. A number that cannot be told from it is not."""
    try:
        return x < limit
    except ChemError:
        return False


def darcy_flux(permeability, viscosity, gradient):
    """The volume per time and area that crosses sand. `gradient` is pressure per length."""
    _need(permeability, "m^2", "the permeability")
    _need(viscosity, "Pa s", "the viscosity")
    _need(gradient, "Pa/m", "the pressure gradient")
    return permeability / viscosity * gradient


def _creeping(flux, permeability, viscosity, density, grain, gradient):
    """The Reynolds number of the grains is below 1, which is where flow between them is smooth.

    It is the density times the flux times the grain width over the viscosity. Above about 1 the
    water swirls in the pores and the flow no longer grows evenly with the push: the usual limit of
    Darcy's law, as in Wikipedia, "Kozeny-Carman equation". Hazen's sand shows the same (below).
    A case that is not made of positive quantities of the right units, or whose number cannot be
    told from 1, is outside.
    """
    units = [
        (flux, "m/s"),
        (permeability, "m^2"),
        (viscosity, "Pa s"),
        (density, "kg/m^3"),
        (grain, "m"),
        (gradient, "Pa/m"),
    ]
    return _fits(*units) and _below(_fluids.reynolds(density, flux, grain, viscosity), 1)


@law(
    when=_creeping,
    source="Wikipedia, Darcy's law, https://en.wikipedia.org/wiki/Darcy%27s_law",
)
def darcy(flux, permeability, viscosity, density, grain, gradient):
    """The flux is the permeability over the viscosity times the pressure gradient.

    Approximate: to 10% for a grain Reynolds number below 1. Hazen's sand with 0.75 mm grains was
    6% below the straight line at 1.0, and 14% below it at 1.4. His sand with 0.9 mm grains was
    8% below at 0.9 (6% to 11% once his rounding is allowed for), so the 10% is at its edge there.
    The 10% was set from these runs and is not an independent check: the shortfall grows as the
    square of the number, with a coefficient from 2% to 11% in the four sands, so a sand with
    a larger one would break it.
    """
    return abs(flux / darcy_flux(permeability, viscosity, gradient) - 1) < exact("0.1")


def carman_permeability(porosity, grain):
    """The permeability of packed equal spheres, d^2 p^3 / (180 (1 - p)^2), for porosity p."""
    _share(porosity)
    _need(grain, "m", "the grain width")
    return grain**2 * porosity**3 / (180 * (1 - porosity) ** 2)


def _open(permeability, porosity, grain):
    """The pores are open: the share of the volume that is empty is above 0 and below 1."""
    if not _fits((permeability, "m^2"), (grain, "m")):
        return False
    try:
        _share(porosity)
    except ChemError:
        return False
    return True


@law(
    when=_open,
    source=(
        "Wikipedia, Kozeny-Carman equation, "
        "https://en.wikipedia.org/wiki/Kozeny%E2%80%93Carman_equation; Carman, Chem. Eng. Res. "
        "Des. 75, S32 (1997), doi:10.1016/S0263-8762(97)80003-2"
    ),
)
def kozeny_carman(permeability, porosity, grain):
    """Packed equal spheres have a permeability of d^2 p^3 / (180 (1 - p)^2), for porosity p.

    Approximate: to a factor of 2. Kozeny and Carman model the gaps as curved pipes (Carman, 1937).
    Two measured packs of glass spheres lie within it. Beads of 0.5 to 2 mm, at a porosity of
    0.38 known only to 0.04, gave 6.1e-4 of the squared width, 23% under the guess of 7.9e-4, and
    that guess moves from 5.0e-4 to 12e-4 over the porosity's own error. Microspheres of 42 um, at
    0.36 known to 0.02, gave 1.21e-12 m^2, 8% over the guess of 1.12e-12 m^2. At 0.36 the guess
    is 6.3e-4, and Beavers and others measured 6.3e-4. No pack with a porosity known to 0.005 was
    found, so the factor of 2 is wider than these packs need; it is kept because their porosities
    allow nothing tighter, and a constant of 90 or 360 fails them.
    """
    guess = carman_permeability(porosity, grain)
    return guess / 2 < permeability < 2 * guess


def _pipes(radii, area):
    """Refuse pipes that are not a non-empty tuple of widths, or do not fit into the area."""
    if not isinstance(radii, tuple | list) or not radii:
        raise ChemError('a bundle needs pipes: give a tuple of radii, such as (quantity("50 um"),)')
    for r in radii:
        _need(r, "m", "a pipe radius")
    _need(area, "m^2", "the area")
    if pi * sum(r**2 for r in radii) >= area:
        raise ChemError("the pipes do not fit into that area: widen it or take narrower pipes")


def _bundle(radii, area, length, drop, viscosity):
    _pipes(radii, area)
    _need(length, "m", "the length")
    _need(drop, "Pa", "the pressure drop")
    _need(viscosity, "Pa s", "the viscosity")


def pour_through_pipes(radii, area, length, drop, viscosity):
    """Send water down straight pipes side by side, and add up what each one carries.

    Every pipe has its own radius, and the pressure `drop` is over `length`. The total volume per
    time is divided by the `area` of the block. It uses Hagen and Poiseuille, and not Darcy.
    """
    _bundle(radii, area, length, drop, viscosity)
    return sum(_viscous.pipe_flow(r, drop / length, viscosity) for r in radii) / area


def bundle_permeability(radii, area):
    """Kozeny's guess for pipes of different widths: porosity / (2 S^2), from room and wall.

    S is the wall of the pores per volume of the pores. A round pipe has 2 / r, and so a bundle of
    equal pipes gets porosity * r^2 / 8.
    """
    _pipes(radii, area)
    porosity = pi * sum(r**2 for r in radii) / area
    wall_per_room = 2 * sum(radii) / sum(r**2 for r in radii)
    return porosity / (2 * wall_per_room**2)


def _alike(radii, area, length, drop, viscosity):
    """The widest pipe is at most a fifth wider than the narrowest, and they fit in the area."""
    try:
        _bundle(radii, area, length, drop, viscosity)
    except ChemError:
        return False
    return 5 * max(radii) <= 6 * min(radii)


@reduction(
    of=pour_through_pipes,
    when=_alike,
    tried=[
        (
            tuple(quantity(f"{w} um") for w in widths),
            quantity("1 mm^2"),
            quantity("1 cm"),
            quantity("100 Pa"),
            quantity("1 mPa s"),
        )
        for widths in [
            (50, 50, 50),
            (50, 55, 60, 52),
            (50, 60, 50, 60, 50, 60),
            (50, 50, 50, 50, 60),
            (55, 60, 50, 50, 50, 50, 50),
        ]
    ],
    within=exact("0.03"),
)
def bundle_flux(radii, area, length, drop, viscosity):
    """Darcy's law, with the permeability that Kozeny's guess gives, replaces the sum over pipes.

    Approximate: the guess is lower than the sum, because wide pipes carry more than their share of
    wall suggests. For pipes at most a fifth wider than the narrowest it is under 2.5% lower (at
    most 2.45%, found by trying every mix of two widths with up to 60 pipes of each), so 3% holds.
    """
    _bundle(radii, area, length, drop, viscosity)
    return darcy_flux(bundle_permeability(radii, area), viscosity, drop / length)


# Hazen's sand III (0.75 mm grains), table 2 of Firdaouss, Guermond and Le Quere, J. Fluid
# Mech. 343, 331 (1997)
_GRAIN = quantity("0.75 mm")
# The slope of the water level per length (alpha) and the speed, in m/day, that Hazen's sand gave.
# The column of the table is headed "alpha x 10^2", and read so, its values would be 0.0005 to 0.1.
# That gives a conductivity of 40000 m/day (0.46 m/s) for sand of 0.75 mm, and a permeability
# 140 times what Kozeny and Carman give. Read as alpha itself (0.05 to 10, a head of 10 m over a
# 1 m bed, as in Darcy's own runs below) it is 400 m/day and 6e-10 m^2, between the 4e-10 and
# 7e-10 m^2 that Kozeny and Carman give for porosities 0.38 and 0.42 (the sand's porosity is not
# given). So the values are taken as alpha. This is a reading of a heading that could not be
# checked against Hazen's book; every claim below that uses these runs compares them with one
# another, and so does not depend on it.
# Speeds are given in whole m/day, so rounding alone leaves each off by up to 0.5 m/day. "20.0(2)"
# has a bound of three times 0.2, which is 0.6: just over the rounding. It is not one unit of the
# last digit (that would be 3 m/day, six times the rounding). The table gives no error of its own,
# so Hazen's real scatter may be larger. It does not give the water's temperature either. 10 C is
# taken, and the Reynolds numbers follow from that. The paper's own number for this sand, 9.0 at
# 1310 m/day, is 3.4% above the 8.7 that 10 C gives (it implies 1.26e-6 m^2/s, about 11.5 C), and
# its numbers for the 0.9 and 1.35 mm sands are 8% to 9% above those that 10 C gives (about
# 14 C). So the Reynolds numbers here may be low by up to 9%.
_HAZEN = [
    (exact("0.05"), measured("20.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
    (exact("0.1"), measured("41.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
    (exact("0.2"), measured("78.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
    (exact("0.4"), measured("150.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
    (exact("0.6"), measured("207.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
    (exact("1.0"), measured("300.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
]


# The same table for the 0.9 mm sand (experiment IV), first three runs.
_HAZEN_IV = [
    (exact("0.05"), measured("30.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
    (exact("0.1"), measured("58.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
    (exact("0.2"), measured("110.0(2) m", "firdaouss-guermond-le-quere-1997") / _DAY),
]


def _hazen_case(index, permeability):
    slope, speed = _HAZEN[index]
    gradient = _DENSITY * _gravity * slope
    return (speed, permeability, _VISCOSITY, _DENSITY, _GRAIN, gradient)


_SLOWEST = _HAZEN[0][1] * _VISCOSITY / (_DENSITY * _gravity * _HAZEN[0][0])


@theorem
def sand_is_proportional_when_the_water_creeps():
    """With the permeability of its slowest run, Hazen's sand gives the next two runs to 10%.

    Their grain Reynolds numbers are 0.27 and 0.52. The slowest run is rounded to 20 m/day,
    so its own error of 3% passes on.
    """
    return all(darcy(*_hazen_case(i, _SLOWEST)) for i in (1, 2))


@theorem
def at_a_reynolds_number_of_one_the_sand_is_below_the_line_but_within_10_percent():
    """The run at 150 m/day has a grain Reynolds number of 1.0. It is 6% below, from 3% to 10%.

    The number is 0.995 for water at 10 C and 1.03 for the water that the paper's own Reynolds
    number of 9.0 implies, so it sits on the edge of the range, and the claim does not use `darcy`.
    The wide error is the rounding of the slowest run, which sets the line.
    """
    c = _hazen_case(3, _SLOWEST)
    shortfall = 1 - c[0] / darcy_flux(c[1], c[2], c[5])
    return 0 < shortfall < exact("0.1")


@theorem
def sand_falls_below_the_line_when_the_water_swirls():
    """At grain Reynolds numbers of 1.4 and 2 the sand passes over 10% less than Darcy says."""
    far = [_hazen_case(i, _SLOWEST) for i in (4, 5)]
    return all(not darcy.applies(*c) for c in far) and all(
        abs(c[0] / darcy_flux(c[1], c[2], c[5]) - 1) > exact("0.1") for c in far
    )


@theorem
def wider_grains_of_hazen_fall_short_by_8_percent_before_a_number_of_one():
    """Hazen's 0.9 mm sand at Reynolds number 0.88 (110 m/day) is below the line of its slowest run.

    The shortfall is 8%, and rounding leaves it anywhere from 6% to 11%. So the 10% of `darcy`
    cannot be shown to hold here: this is the sand that puts it at its edge.
    """
    k = _HAZEN_IV[0][1] * _VISCOSITY / (_DENSITY * _gravity * _HAZEN_IV[0][0])
    slope, speed = _HAZEN_IV[2]
    gradient = _DENSITY * _gravity * slope
    shortfall = 1 - speed / darcy_flux(k, _VISCOSITY, gradient)
    number = _fluids.reynolds(_DENSITY, speed, quantity("0.9 mm"), _VISCOSITY)
    return _below(number, 1) and exact("0.05") < shortfall < exact("0.12")


@theorem
def a_permeability_off_by_a_quarter_is_refused_by_darcy():
    """A quarter more or less than the permeability of the slowest run gives a false law.

    It keeps the 10% from being loosened: a tolerance of 25% or more would accept these.
    """
    return not darcy(*_hazen_case(1, exact("1.25") * _SLOWEST)) and not darcy(
        *_hazen_case(1, _SLOWEST / exact("1.25"))
    )


@theorem
def a_wrong_permeability_is_refused_by_darcy():
    """Twice the permeability, or half, gives a false law in the range."""
    return not darcy(*_hazen_case(1, 2 * _SLOWEST)) and not darcy(*_hazen_case(1, _SLOWEST / 2))


@theorem
def senseless_grains_and_pushes_are_outside_darcy_and_refused_by_the_helpers():
    """Zero, negative, text, None, True and a wrong unit are outside the range, and are not flux."""
    case = list(_hazen_case(1, _SLOWEST))
    outside = all(
        not darcy.applies(*case[:i], bad, *case[i + 1 :])
        for i in range(6)
        for bad in (quantity("0 m"), quantity("-1 m"), "text", None, True, quantity("1 s"), 0, -1)
    )
    try:
        darcy_flux(_SLOWEST, quantity("0 Pa s"), case[5])
    except ChemError as err:
        return outside and "above zero" in str(err)
    return False


# Darcy 1856, in Firdaouss et al. 1997, Table 1
_RUNS = [
    (
        measured("3.600(2) L/min", "firdaouss-guermond-le-quere-1997"),
        measured("1.110(2) m", "firdaouss-guermond-le-quere-1997"),
    ),
    (
        measured("7.650(2) L/min", "firdaouss-guermond-le-quere-1997"),
        measured("2.360(2) m", "firdaouss-guermond-le-quere-1997"),
    ),
    (
        measured("29.400(2) L/min", "firdaouss-guermond-le-quere-1997"),
        measured("10.890(2) m", "firdaouss-guermond-le-quere-1997"),
    ),
]


@theorem
def darcys_own_first_runs_are_in_proportion_and_the_last_falls_short():
    """Runs 1 and 2 of Darcy's 0.58 m column agree to 2%, and run 10 gives 17% less flow per head.

    The numbers are Darcy's, from the table of Firdaouss, Guermond and Le Quere. They give two
    decimals, so each is taken to be off by up to 0.006 (rounding is 0.005). This shows that the
    flow per head fell by 17% while the flow grew eightfold (if the sand filled the 0.35 m column,
    from 54 to 440 m/day). It does not show why. The grain width of his sand is not known, so the
    Reynolds number of run 10 is not known and the range of `darcy` cannot be applied to it. Run 1
    is marked "Sand was not washed", and runs 5 to 9 have oscillations in the pressure column;
    Darcy put the drift down to such flaws. The paper reads it as a real nonlinear deviation, from
    few points.
    """
    (q1, h1), (q2, h2), (q10, h10) = _RUNS
    return (
        abs((q2 / h2) / (q1 / h1) - 1) < exact("0.02")
        and (q10 / h10) / (q1 / h1) < exact("0.85")
        and (q10 / h10) / (q1 / h1) > exact("0.80")
    )


@theorem
def a_whole_pipe_is_sand_of_permeability_r_squared_over_8():
    """Poiseuille's flow, per area of the pipe, is Darcy's law with a permeability of r^2 / 8."""
    r, drop, mu = quantity("1 mm"), quantity("50 Pa/m"), quantity("1 mPa s")
    flux = _viscous.pipe_flow(r, drop, mu) / (pi * r**2)
    return agrees(flux, darcy_flux(r**2 / 8, mu, drop))


@theorem
def a_bundle_of_equal_pipes_is_kozeny_exactly():
    """With one width, the guess is porosity * r^2 / 8, and the flow is the sum over the pipes."""
    r, area = quantity("50 um"), quantity("1 mm^2")
    porosity = 10 * pi * r**2 / area
    return agrees(bundle_permeability((r,) * 10, area), porosity * r**2 / 8)


@theorem
def very_unequal_pipes_are_outside_the_range_of_the_guess():
    """Pipes of 20 and 60 um are too different for the guess: it is under the sum by over 20%."""
    wide = (quantity("20 um"), quantity("60 um"))
    case = (wide, quantity("1 mm^2"), quantity("1 cm"), quantity("100 Pa"), quantity("1 mPa s"))
    return not bundle_flux.applies(*case) and bundle_flux.gap(*case) > exact("0.2")


@theorem
def pipes_a_third_wider_are_outside_the_range_and_over_3_percent_off():
    """Five pipes of 50 um and five of 65 um: the guess is over 3% under the sum, and not claimed.

    This is the edge of the range: pipes a fifth wider are inside it and under 2.5% off.
    """
    case = (
        (quantity("50 um"),) * 5 + (quantity("65 um"),) * 5,
        quantity("1 mm^2"),
        quantity("1 cm"),
        quantity("100 Pa"),
        quantity("1 mPa s"),
    )
    return not bundle_flux.applies(*case) and bundle_flux.gap(*case) > exact("0.03")


@theorem
def a_pipe_that_cannot_fit_is_refused():
    try:
        pour_through_pipes(
            (quantity("1 mm"),),
            quantity("1 mm^2"),
            quantity("1 cm"),
            quantity("1 Pa"),
            quantity("1 mPa s"),
        )
    except ChemError as err:
        return "do not fit" in str(err)
    return False


@theorem
def the_guess_is_never_above_the_sum_of_two_pipes():
    """Kozeny's guess is never above the sum over two pipes, whatever their widths."""
    a, b = unknown("a", "m", above=0), unknown("b", "m", above=0)
    return show((a**4 + b**4) * (a + b) ** 2 >= (a**2 + b**2) ** 3, using=[a * b, (a - b) ** 2])


@theorem
def the_constant_180_is_five_times_the_surface_of_spheres_squared():
    """Carman took Kozeny's constant to be 5: porosity^3 / (5 S^2), with S = 6 (1 - p) / d.

    S is the surface of the grains per volume of the pack. For each of these porosities it gives the
    guess above, and a different power of (1 - p) would not.
    """
    d = quantity("2 mm")
    return all(
        carman_permeability(p, d) == p**3 / (5 * (6 * (1 - p) / d) ** 2)
        for p in (exact("0.3"), exact("0.38"), exact("0.45"))
    )


_BEAD_PERMEABILITY = measured(
    "6.1(7)e-4", "glass-beads-1103-4338"
)  # kappa / D^2, no unit. Mean over three bead sizes.
# The pack's porosity is 0.38 +- 0.04 for the packing (the paper's own words). A porosity that wide
# is kept out of `measured`, whose bound is three times the 0.04 and decides nothing. The two ends
# stand in for it, and the claims are tried at each.
_BEAD_POROSITY = exact("0.38")
_BEAD_POROSITY_ENDS = (exact("0.34"), exact("0.38"))

# arXiv:1202.3818 (soda lime glass microspheres, 42 um), Section 3
_MICROSPHERE_PERMEABILITY = measured("1.21(7)e-12 m^2", "glass-microspheres-1202-3818")
# The mean diameter is given as 42 um with a spread of 7 um between spheres, no error on the mean:
# one unit in its last digit. The spheres are not all one size, so the guess is a little low.
_MICROSPHERE_WIDTH = measured("42(1) um", "glass-microspheres-1202-3818")
# Porosity 0.36 +- 0.02, by weighing a beaker dry and wet. Tried at its middle and at both ends.
_MICROSPHERE_POROSITY = (exact("0.34"), exact("0.36"), exact("0.38"))
# Beavers, Sparrow and Rodenz (J. Appl. Mech. 40, 655, 1973) as quoted by arXiv:1103.4338, Eq. 2:
# 6.3e-4 of the squared width for random close packing, porosity "approximately 0.36". The quote
# gives no error: one unit in the last digit. The original paper was not opened.
_BEAVERS = measured("6.3(1)e-4", "glass-beads-1103-4338")


@theorem
def beads_are_within_a_factor_of_two_of_kozeny_and_carman():
    """Measured beads gave 6.1e-4 of the squared width, and Kozeny and Carman give 5.0e-4 to 7.9e-4.

    That is for the porosity 0.34 to 0.38, which is only known to 0.04. At 0.42, the other end, the
    formula gives 12e-4 and the factor of 2 is just reached, so it is not claimed.
    """
    d = quantity("1 mm")
    return all(kozeny_carman(_BEAD_PERMEABILITY * d**2, p, d) for p in _BEAD_POROSITY_ENDS)


@theorem
def microspheres_are_within_a_factor_of_two_of_kozeny_and_carman_at_each_porosity():
    """Spheres of 42 um, measured at 1.21e-12 m^2, against the porosity 0.36 +- 0.02."""
    return all(
        kozeny_carman(_MICROSPHERE_PERMEABILITY, p, _MICROSPHERE_WIDTH)
        for p in _MICROSPHERE_POROSITY
    )


@theorem
def at_the_porosity_of_random_close_packing_two_measured_packs_agree_with_the_formula():
    """At porosity 0.36 the formula gives 6.3e-4 of the squared width, the same as measured.

    Beavers and others measured 6.3e-4, and the microspheres 1.21e-12 m^2 against 1.1e-12 m^2.
    Both porosities are only known to about 0.02, which is 25% in the formula, so this is
    a check to that size and not to the few percent it looks like. A formula with half or twice the
    constant would fail both.
    """
    p, d = exact("0.36"), quantity("1 mm")
    beads = agrees(carman_permeability(p, d), _BEAVERS * d**2, within=quantity("1e-10 m^2"))
    spheres = agrees(
        carman_permeability(p, _MICROSPHERE_WIDTH),
        _MICROSPHERE_PERMEABILITY,
        within=quantity("5e-13 m^2"),
    )
    return beads and spheres


@theorem
def a_straight_pipe_guess_for_beads_is_twenty_times_too_high():
    """Beads are no straight pipes: porosity * d^2 / 32 is 20 times the measured permeability."""
    d = quantity("1 mm")
    return not kozeny_carman(_BEAD_POROSITY * d**2 / 32, _BEAD_POROSITY, d)


@theorem
def closed_pores_are_outside_kozeny_and_carman():
    d = quantity("1 mm")
    return (
        not kozeny_carman.applies(d**2 / 1000, exact(1), d)
        and not kozeny_carman.applies(d**2 / 1000, exact(0), d)
        and not kozeny_carman.applies(d**2 / 1000, "text", d)
        and not kozeny_carman.applies(d**2 / 1000, True, d)
        and not kozeny_carman.applies(d**2 / 1000, exact("0.4"), quantity("0 m"))
    )


# Squeezing wet ground: the push on the pores seeps away as a diffusion.
_POROELASTIC = (
    "Merxhani, An introduction to linear poroelasticity, arXiv:1607.04274 (2016), eqs. 101,"
    " 109 and 112 to 114, after Biot, General theory of three-dimensional consolidation,"
    " J. Appl. Phys. 12, 155 (1941), doi:10.1063/1.1712886, and Terzaghi (1925)"
)


def _need_ratio(biot):
    """Refuse a Biot coefficient that is not a plain number above 0 and at most 1."""
    plain = isinstance(biot, int | _FRACTION) or (
        isinstance(biot, _QUANTITY) and biot.dimension == _NO_UNIT
    )
    if isinstance(biot, bool) or not plain or not 0 < biot <= 1:
        raise ChemError("Biot's coefficient is a plain number above 0 and at most 1")


def _need_storativity(storativity):
    """Refuse a storativity that is not a quantity in 1/Pa, or that is below zero."""
    if (
        isinstance(storativity, bool)
        or not isinstance(storativity, _QUANTITY)
        or storativity.dimension != quantity("1 Pa^-1").dimension
    ):
        raise ChemError(
            'the storativity must be a quantity in 1/Pa, such as quantity("1e-10 Pa^-1")'
        )
    if storativity.value < 0:
        raise ChemError("the storativity must not be below zero")


def uniaxial_storage(storativity, biot, constrained):
    """The water a squeezed layer gives up per unit of pore pressure: S = S_e + alpha^2 / (l + 2G).

    `storativity` S_e is what the pores hold per pascal when the ground does not move,
    `biot` is Biot's coefficient alpha, and `constrained` is the modulus lambda + 2G of the
    ground squeezed with its sides held (eqs. 109 and 114).
    """
    _need_storativity(storativity)
    _need_ratio(biot)
    _need(constrained, "Pa", "the constrained modulus")
    return storativity + biot**2 / constrained


def consolidation_coefficient(permeability, viscosity, storage):
    """c = k / (mu S): how fast the pore pressure spreads, in m^2/s (eq. 113)."""
    _need(permeability, "m^2", "the permeability")
    _need(viscosity, "Pa s", "the viscosity")
    _need(storage, "Pa^-1", "the storage")
    return permeability / (viscosity * storage)


def consolidation_time(coefficient, drainage):
    """H^2 / c: the time over which a layer drained over a length H gives up its water."""
    _need(coefficient, "m^2/s", "the consolidation coefficient")
    _need(drainage, "m", "the drainage length")
    return drainage**2 / coefficient


def _wet_ground(coefficient, permeability, viscosity, storativity, biot, constrained):
    """The permeability, viscosity and constrained modulus are above zero, the storativity is not
    below zero, and Biot's coefficient is above 0 and at most 1."""
    if not _fits((permeability, "m^2"), (viscosity, "Pa s"), (constrained, "Pa")):
        return False
    try:
        _need_storativity(storativity)
        _need_ratio(biot)
    except ChemError:
        return False
    return True


@law(when=_wet_ground, source=_POROELASTIC)
def biot_consolidation(coefficient, permeability, viscosity, storativity, biot, constrained):
    """Pore pressure in squeezed wet ground spreads at c = k M / (mu (alpha^2 + M S_e)).

    Here M = lambda + 2G is the constrained modulus. That is Biot's coefficient of consolidation
    (eq. 101), with Darcy's k / mu for the water's ease of flow. Pressure then obeys dp/dt = c
    d^2p/dz^2 in a layer held at its sides under a steady load (eq. 112). With incompressible
    grains and water, alpha = 1 and S_e = 0, it is Terzaghi's c = k (l + 2G) / mu. The theory is
    linear: small strains, and k unchanged by them.
    """
    stiff = constrained / (biot**2 + constrained * storativity)
    return agrees(coefficient, permeability * stiff / viscosity)


@theorem
def biots_coefficient_is_darcys_flow_over_the_uniaxial_storage():
    """For every positive k, mu, l + 2G, S_e and alpha, eq. 101 is k / (mu S) with eq. 114's S.

    So the two ways the source writes the coefficient agree exactly, and with alpha = 1 and
    S_e = 0 it falls to Terzaghi's k (l + 2G) / mu."""
    k, mu = unknown("k", "m^2"), unknown("mu", "Pa s")
    modulus, held = unknown("M", "Pa"), unknown("S_e", "Pa^-1")
    alpha = unknown("alpha")
    with given(k > 0, mu > 0, modulus > 0, held >= 0, alpha > 0):
        same = show(
            k * modulus / (mu * (alpha**2 + modulus * held))
            == k / (mu * (held + alpha**2 / modulus))
        )
    with given(k > 0, mu > 0, modulus > 0):
        terzaghi = show(k / (mu * (0 * held + 1 / modulus)) == k * modulus / mu)
    return same and terzaghi


_clay = (quantity("1e-18 m^2"), quantity("10 MPa"))
_rock = quantity("30 GPa")
# About what the pores of ground half full of water hold per pascal: half of 1 / (2.2 GPa).
_wet = quantity("2.3e-10 Pa^-1")


@theorem
def a_clay_layer_ten_metres_thick_takes_about_a_century_to_settle():
    """Clay of permeability 1e-18 m^2 and constrained modulus 10 MPa, under water at 10 C, has
    c = 7.6e-9 m^2/s. Drained at top and bottom, a 10 m layer has H = 5 m, and H^2 / c is 104
    years. These are round numbers for a soft clay, not a measured one. The water's own give
    changes c by 0.2% in clay, and by a factor of 7.9 in rock 3000 times as stiff."""
    permeability, modulus = _clay
    stiff = _rock
    held, loose = uniaxial_storage(0 * _wet, 1, modulus), uniaxial_storage(_wet, 1, modulus)
    terzaghi = consolidation_coefficient(permeability, _VISCOSITY, held)
    wet = consolidation_coefficient(permeability, _VISCOSITY, loose)
    # The water's give changes c by the ratio of the storages, which does not need the viscosity.
    in_clay = held / loose
    in_rock = uniaxial_storage(_wet, 1, stiff) / uniaxial_storage(0 * _wet, 1, stiff)
    years = consolidation_time(terzaghi, quantity("5 m")) / quantity("1 yr")
    return (
        quantity("7.5e-9 m^2/s") < terzaghi < quantity("7.7e-9 m^2/s")
        and 100 < years < 108
        and exact("0.997") < in_clay < exact("0.999")
        and exact("7.8") < in_rock < exact("8.0")
        and biot_consolidation(terzaghi, permeability, _VISCOSITY, 0 * _wet, 1, modulus)
        and biot_consolidation(wet, permeability, _VISCOSITY, _wet, 1, modulus)
        and not biot_consolidation(terzaghi, permeability, _VISCOSITY, _wet, 1, stiff)
        and not biot_consolidation.applies(terzaghi, permeability, _VISCOSITY, -_wet, 1, modulus)
        and not biot_consolidation.applies(terzaghi, permeability, _VISCOSITY, _wet, 2, modulus)
    )


# The swimmer's far field. A cell swimming through water at a low Reynolds number pushes on the
# water as hard as the water pushes on it, and so exerts no net force and no net torque. Far
# away, the flow it makes is then that of two equal and opposite forces a little apart: a force
# dipole, or stresslet, of strength p along the swimming direction, which falls off as 1 / r^2
# (Lauga and Powers 2009, sections 3.3 and 7.1). Lighthill's squirmer (1952) is the first such
# swimmer solved exactly.
_LAUGA_POWERS = (
    "Lauga and Powers, The hydrodynamics of swimming microorganisms, Rep. Prog. Phys. 72, "
    "096601 (2009), doi:10.1088/0034-4885/72/9/096601, arXiv:0812.2887, section 7.1, "
    "eq. dipoleU; after Lighthill, Comm. Pure Appl. Math. 5, 109 (1952), "
    "doi:10.1002/cpa.3160050201"
)
_calculus = use("calculus")


def _spread(angle):
    """3 cos^2 theta - 1: how the dipole's flow is shared out by angle. It also takes a series,
    so that its slope can be found."""
    if hasattr(angle, "order"):
        return 3 * _calculus.cosine(angle) ** 2 - 1
    return 3 * cos(angle) ** 2 - 1


def swimmer_flow(dipole, viscosity, distance, angle):
    """How fast the water moves straight out from a swimmer, at a distance r and an angle theta
    from the way it swims: p (3 cos^2 theta - 1) / (8 pi eta r^2). Below zero it moves in."""
    if not (isinstance(dipole, _QUANTITY) and dipole.dimension == quantity("1 N m").dimension):
        raise ChemError('the dipole must be a force times a length, such as quantity("1 pN um")')
    _need(viscosity, "Pa s", "the viscosity")
    _need(distance, "m", "the distance")
    return dipole * _spread(angle) / (8 * pi * viscosity * distance**2)


def _far_from_the_swimmer(speed, dipole, viscosity, distance, angle, length):
    """The viscosity, the swimmer's length and the distance are quantities above zero, the dipole
    is a force times a length, and the distance is at least ten lengths: a rule of thumb for far
    away, not a bound on the terms left out, which fall off as 1 / r^3 and are not set by the
    dipole."""
    return (
        _fits((viscosity, "Pa s"), (distance, "m"), (length, "m"))
        and isinstance(dipole, _QUANTITY)
        and dipole.dimension == quantity("1 N m").dimension
        and isinstance(speed, _QUANTITY)
        and speed.dimension == quantity("1 m/s").dimension
        and distance >= 10 * length
    )


@law(when=_far_from_the_swimmer, source=_LAUGA_POWERS)
def swimmers_stir_as_force_dipoles(speed, dipole, viscosity, distance, angle, length):
    """Far from a swimmer, the water moves straight out from it at p (3 cos^2 theta - 1) /
    (8 pi eta r^2).

    A pusher (p > 0), such as E. coli or a sperm cell, throws water out ahead and behind and
    draws it in at the sides; a puller (p < 0), such as the alga Chlamydomonas, does the
    reverse. Approximate: only the leading term, for a cell in water far from walls and other
    cells, at a Reynolds number so low that the water has no inertia. Nearer in, force
    quadrupoles and source dipoles, which fall as 1 / r^3, add to it.
    """
    return agrees(speed, swimmer_flow(dipole, viscosity, distance, angle))


@theorem
def pushers_throw_water_out_ahead_and_draw_it_in_at_the_sides():
    """A pusher of 1 pN um in water of 1 mPa s, 100 um away: straight ahead the water moves out
    at 1 / (40 pi) um/s, at the side it moves in at half that, and a puller does the reverse."""
    p, eta, r = quantity("1 pN um"), quantity("1 mPa s"), quantity("100 um")
    ahead = swimmer_flow(p, eta, r, exact(0))
    side = swimmer_flow(p, eta, r, pi / 2)
    return (
        agrees(ahead, quantity("1 um/s") / (40 * pi))
        and agrees(side, -ahead / 2)
        and agrees(swimmer_flow(-p, eta, r, exact(0)), -ahead)
        and swimmer_flow(-p, eta, r, pi / 2) > 0 * ahead
    )


@theorem
def the_far_field_falls_off_as_the_square_of_the_distance():
    """Twice as far, the water moves a quarter as fast; a towed body, which pushes with a net
    force, makes a flow that falls off only as 1 / r, so a swimmer's wake fades faster."""
    p, eta, r = quantity("1 pN um"), quantity("1 mPa s"), quantity("100 um")
    near, far = swimmer_flow(p, eta, r, exact(0)), swimmer_flow(p, eta, 2 * r, exact(0))
    return agrees(far, near / 4)


@theorem
def the_spin_of_the_water_is_the_one_lauga_and_powers_give():
    """The water turns at a rate, the vorticity, of minus the slope of the outward flow with
    angle over r. From 3 cos^2 theta - 1 that is 3 p cos theta sin theta / (4 pi eta r^3),
    Lauga and Powers' eq. dipoleO, checked here at theta = 1 radian."""
    at = exact(1)
    (x,) = _calculus.variables(at, order=1)
    slope = _calculus.derivative(_spread(x), 0).value
    p, eta, r = quantity("1 pN um"), quantity("1 mPa s"), quantity("100 um")
    spin = -p / (8 * pi * eta * r**2) * slope / r
    return agrees(spin, 3 * p * cos(at) * sin(at) / (4 * pi * eta * r**3))


@theorem
def the_dipole_alone_is_only_the_flow_far_away():
    """Ten lengths of the cell away the law applies; five lengths away, and for a dipole that is
    a bare force, it does not."""
    law = swimmers_stir_as_force_dipoles
    p, eta, cell = quantity("1 pN um"), quantity("1 mPa s"), quantity("10 um")
    u = swimmer_flow(p, eta, 10 * cell, exact(0))
    return (
        law.applies(u, p, eta, 10 * cell, exact(0), cell)
        and law(u, p, eta, 10 * cell, exact(0), cell)
        and not law.applies(u, p, eta, 5 * cell, exact(0), cell)
        and not law.applies(u, quantity("1 pN"), eta, 10 * cell, exact(0), cell)
    )


# A thin fluid pushing a thick one between two plates: its front breaks into fingers.
_FINGERS = (
    "Saffman and Taylor, The penetration of a fluid into a porous medium or Hele-Shaw cell"
    " containing a more viscous liquid, Proc. R. Soc. A 245, 312 (1958),"
    " doi:10.1098/rspa.1958.0085, with the surface tension of Chuoke, van Meurs and van der Poel,"
    " Trans. AIME 216, 188 (1959), as written in Pouplard and Tsai, arXiv:2205.08008 (2022),"
    " eqs. 2 and 3, with no taper and Newtonian fluids"
)


def finger_growth(speed, pushing, pushed, gap, tension, wavenumber):
    """How fast a ripple of the front grows: k / (mu1 + mu2) ((mu2 - mu1) U - b^2 g k^2 / 12).

    The fluid of viscosity `pushing` (mu1) drives the one of viscosity `pushed` (mu2) at the
    speed U between plates a `gap` b apart, and `tension` g is that of the surface between them.
    A ripple of `wavenumber` k grows as e^(s t), and below zero s means it dies away.
    """
    _need(speed, "m/s", "the speed")
    _need(pushing, "Pa s", "the viscosity of the pushing fluid")
    _need(pushed, "Pa s", "the viscosity of the pushed fluid")
    _need(gap, "m", "the gap")
    _need(tension, "N/m", "the surface tension")
    _need(wavenumber, "m^-1", "the wavenumber")
    drive = (pushed - pushing) * speed
    held = gap**2 / 12 * tension * wavenumber**2
    return wavenumber / (pushing + pushed) * (drive - held)


def _a_front_between_plates(growth, speed, pushing, pushed, gap, tension, wavenumber):
    """The speed, both viscosities, the gap, the surface tension and the wavenumber are above
    zero, and the growth is a rate in 1/s."""
    if not _fits(
        (speed, "m/s"),
        (pushing, "Pa s"),
        (pushed, "Pa s"),
        (gap, "m"),
        (tension, "N/m"),
        (wavenumber, "m^-1"),
    ):
        return False
    return isinstance(growth, _QUANTITY) and growth.dimension == quantity("1 s^-1").dimension


@law(when=_a_front_between_plates, source=_FINGERS)
def saffman_taylor(growth, speed, pushing, pushed, gap, tension, wavenumber):
    """A ripple of a front grows at s = k / (mu1 + mu2) ((mu2 - mu1) U - b^2 g k^2 / 12).

    The speed, both viscosities, the gap, the surface tension and the wavenumber are above
    zero, and the growth is a rate in 1/s. Darcy's law with the permeability b^2 / 12 of two
    plates gives each fluid its pressure; a front pushed at U carries ripples whose pressure
    pushes them out when the thinner fluid leads, and the surface tension pulls them flat. So
    the front breaks only when mu1 < mu2, and then only into ripples longer than
    2 pi / k_c, with k_c^2 = 12 (mu2 - mu1) U / (b^2 g). The fastest have k_c / sqrt 3. It is
    linear in the ripple, for a flat front, with no gravity, and leaves out the film the
    pushed fluid leaves on the plates.
    """
    return agrees(growth, finger_growth(speed, pushing, pushed, gap, tension, wavenumber))


# Water pushing an oil a hundred times thicker between plates 1 mm apart, at 0.1 mm/s: round
# numbers for a cell in a laboratory, not a measured one.
_WATER = quantity("1 mPa s")
_OIL = quantity("100 mPa s")
_PLATES = quantity("1 mm")
_SKIN = quantity("33 mN/m")
_PUSH = quantity("0.1 mm/s")


def _ripple(k, pushing=_WATER, pushed=_OIL):
    return finger_growth(_PUSH, pushing, pushed, _PLATES, _SKIN, quantity(f"{k} m^-1"))


@theorem
def water_breaks_into_oil_in_ripples_longer_than_ten_centimetres():
    """Here k_c^2 = 12 * 0.099 Pa s * 0.1 mm/s / (1 mm^2 * 33 mN/m) = 3600 per square metre.

    So ripples with k = 60 per metre, 10.5 cm long, neither grow nor die, longer ones grow and
    shorter ones die. The law holds at each.
    """
    rate = quantity("1 s^-1")
    k_c = quantity("60 m^-1")
    return (
        k_c**2 == 12 * (_OIL - _WATER) * _PUSH / (_PLATES**2 * _SKIN)
        and _ripple(60) == 0 * rate
        and _ripple(30) > 0 * rate
        and _ripple(120) < 0 * rate
        and all(
            saffman_taylor(_ripple(k), _PUSH, _WATER, _OIL, _PLATES, _SKIN, quantity(f"{k} m^-1"))
            for k in (30, 60, 120)
        )
    )


@theorem
def the_fastest_ripple_is_the_cutoff_over_root_three():
    """k_c / sqrt 3 = 34.64 per metre: ripples of 34 and 35 outgrow those of 33 and 36.

    The fastest grows about e-fold in 7.4 minutes.
    """
    fast, slow = (_ripple(34), _ripple(35)), (_ripple(33), _ripple(36))
    minutes = 1 / (_ripple(35) * quantity("1 min"))
    return (
        min(fast) > max(slow)
        and exact("34") ** 2 < exact(3600) / 3 < exact("35") ** 2
        and exact("7.3") < minutes < exact("7.5")
    )


@theorem
def oil_pushing_water_keeps_a_flat_front():
    """With the thicker fluid behind, every ripple dies, so the front stays flat."""
    rate = quantity("1 s^-1")
    return all(_ripple(k, _OIL, _WATER) < 0 * rate for k in (1, 10, 34, 60, 1000))


@theorem
def senseless_fronts_are_outside_saffman_and_taylor():
    """A front with no gap, no tension, or a growth that is not a rate is refused."""
    k, rate = quantity("30 m^-1"), quantity("1 s^-1")
    return (
        not saffman_taylor.applies(rate, _PUSH, _WATER, _OIL, 0 * _PLATES, _SKIN, k)
        and not saffman_taylor.applies(rate, _PUSH, _WATER, _OIL, _PLATES, 0 * _SKIN, k)
        and not saffman_taylor.applies(_PUSH, _PUSH, _WATER, _OIL, _PLATES, _SKIN, k)
        and not saffman_taylor.applies(rate, _PUSH, _WATER, _OIL, _PLATES, _SKIN, True)
    )
