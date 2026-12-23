"""Heat that a moving fluid carries: a layer that churns, a body cooled by a flow, and boiling.

A layer of fluid warmed from below stays still until buoyancy beats viscosity and the spreading of
heat, which is the Rayleigh number passing a critical value. For two free surfaces that value is
worked out here, exactly: 27 pi^4 / 4. For two rigid plates it is bounded from above by a Ritz
calculation in exact fractions, and its lower side is still the published number, which `heat_flow`
uses with a band that it does not decide. A body in a flow loses heat at a rate set by a
heat-transfer coefficient, which a Nusselt correlation gives (Newton's law of cooling, with
the coefficient found and not given). Boiling takes the latent heat of `phases`, passes through the
regimes of Nukiyama's curve, and has a largest heat flux, which
Zuber's hydrodynamic argument gives.

What this program does not do: the correlations for the Nusselt number (Pohlhausen) and the
critical heat flux (Zuber) are not derived here. Zuber's is compared with one measurement, of a
heater too small for its range. Pohlhausen's is compared with none: no table of measured laminar
flat-plate heat transfer could be read at its source (the paper that reviews the data was refused
to the tool that fetched it, and the 1931 report of Elias is a scan whose numbers do not read).
Both are called approximate, and the program says so.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_heat = use("heat_flow")
_phases = use("phases")
_simulation = use("simulation")
_surfaces = use("surfaces")

# ---------------------------------------------------------------------------------------------
# When a warmed layer churns
# ---------------------------------------------------------------------------------------------


def free_surface_rayleigh(wavenumber_squared):
    """The Rayleigh number at which a layer between two free surfaces just churns, in waves with
    this squared wavenumber (in units of the depth): (pi^2 + k^2)^3 / k^2 (Rayleigh, 1916).

    A wave of this squared wavenumber grows when the layer's Rayleigh number is above this number.
    The layer first churns at the wave where this is least.
    """
    if not wavenumber_squared > 0:
        raise ChemError(f"the squared wavenumber must be above zero: it is {wavenumber_squared}")
    return (pi**2 + wavenumber_squared) ** 3 / wavenumber_squared


# The wave in which a layer between free surfaces first churns: k^2 = pi^2 / 2, where the
# derivative of the number above is zero (shown below for every case).
free_surface_wave_squared = pi**2 / 2

# The least Rayleigh number at which such a layer churns, 27 pi^4 / 4, about 657.5.
free_surface_critical_rayleigh = 27 * pi**4 / 4


def _polynomial_times(one, other):
    """The product of two polynomials, each a list of coefficients from the constant term up."""
    out = [exact(0)] * (len(one) + len(other) - 1)
    for i, a in enumerate(one):
        for j, b in enumerate(other):
            out[i + j] += a * b
    return out


def _polynomial_plus(one, other):
    """The sum of two polynomials, as coefficient lists."""
    size = max(len(one), len(other))
    one, other = one + [exact(0)] * (size - len(one)), other + [exact(0)] * (size - len(other))
    return [a + b for a, b in zip(one, other, strict=True)]


def _scaled(polynomial, factor):
    """A polynomial times a number."""
    return [factor * a for a in polynomial]


def _derivative(polynomial):
    """The derivative of a polynomial, as a coefficient list."""
    return [i * a for i, a in enumerate(polynomial)][1:] or [exact(0)]


def _integral_to_one(polynomial):
    """The integral from 0 to 1 of a polynomial: the sum of a / (n + 1)."""
    return sum((a / (i + 1) for i, a in enumerate(polynomial)), exact(0))


def _power_of_offset(count):
    """(z - 1/2) to the power `count`, as a coefficient list in z."""
    out = [exact(1)]
    for _ in range(count):
        out = _polynomial_times(out, [exact("-1/2"), exact(1)])
    return out


# z (1 - z), and its square: the shapes that are zero at both plates, and for the second
# also flat there, as a fluid held still by a rigid plate is.
_PINNED = [exact(0), exact(1), exact(-1)]
_FLAT = _polynomial_times(_PINNED, _PINNED)


def _combination(prefix, coefficients):
    """The sum of coefficient * prefix * (z - 1/2)^(2 i), a shape between the plates."""
    total = [exact(0)]
    for i, c in enumerate(coefficients):
        total = _polynomial_plus(
            total, _scaled(_polynomial_times(prefix, _power_of_offset(2 * i)), c)
        )
    return total


# The shapes of the up-and-down speed W and the temperature change T that were tried, as
# coefficients of 1, (z - 1/2)^2, (z - 1/2)^4 times the shape that holds them at the plates.
# They came from a search that was kept out of this program: any numbers would be valid here, and
# these happen to be close to the best ones.
_SPEED = [exact(1), exact("0.07"), exact("0.18")]
_TEMPERATURE = [exact(1), exact("-1.83"), exact("2.23")]


def rigid_rayleigh_bound(wavenumber_squared, speed=_SPEED, temperature=_TEMPERATURE):
    """A number that the least Rayleigh number of a layer between rigid plates cannot exceed.

    For a wave of squared wavenumber k^2 (in units of the depth), and any up-and-down speed W
    that is zero at both plates with zero slope, and any temperature change T that is zero at
    both, the Rayleigh number of the layer's wave is at most
    k^-2 times ||W'' - k^2 W||^2 ||T'||^2 + k^2 ||T||^2 over <W, T>^2.
    The sums are over the depth (Chandrasekhar, Hydrodynamic and Hydromagnetic Stability, chapter
    2: the Rayleigh number of the wave is the least of this over every W and T). The numbers are
    worked out in exact fractions, so the answer is exact for the shapes tried. That the least
    over every shape is the Rayleigh number is the principle that this bound rests on, and it is
    not proved here. The layer first churns at its least value over waves, so a bound for one
    wave is a bound for that least value.
    """
    if not wavenumber_squared > 0:
        raise ChemError(f"the squared wavenumber must be above zero: it is {wavenumber_squared}")
    w = _combination(_FLAT, speed)
    t = _combination(_PINNED, temperature)
    # W'' - k^2 W, squared and added up; T' squared plus k^2 T squared; and W times T.
    lw = _polynomial_plus(_derivative(_derivative(w)), _scaled(w, -wavenumber_squared))
    bending = _integral_to_one(_polynomial_times(lw, lw))
    dt = _derivative(t)
    energy = _integral_to_one(_polynomial_times(dt, dt)) + wavenumber_squared * _integral_to_one(
        _polynomial_times(t, t)
    )
    together = _integral_to_one(_polynomial_times(w, t))
    return bending * energy / (wavenumber_squared * together**2)


# A squared wavenumber near where a layer between rigid plates first churns: (3.117)^2.
_RIGID_WAVE_SQUARED = exact("9.715689")

# The published number (Chandrasekhar, ch. II, eq. 217), as printed: 1707.762. `heat_flow` holds it.
rigid_published_rayleigh = _heat.rigid_rayleigh_published


@theorem
def free_surfaces_first_churn_at_27_pi_4_over_4():
    """For every positive pi^2 (a) and k^2 (u), (a + u)^3 / u is at least 27 a^2 / 4, and equal
    only at u = a / 2.

    That is the whole of Rayleigh's number: 4 (a + u)^3 - 27 a^2 u = (2 u - a)^2 (u + 4 a), which
    is not below zero, and zero only at u = a / 2. Put a = pi^2.
    """
    a, u = unknown("a", "", above=0), unknown("u", "", above=0)
    square = (2 * u - a) ** 2
    at_least = show(4 * (a + u) ** 3 >= 27 * a**2 * u, using=[square * u >= 0, square * a >= 0])
    with given(2 * u != a):
        only_there = show(4 * (a + u) ** 3 > 27 * a**2 * u)
    # The bound is met at the wave k^2 = pi^2 / 2, and the value there is 27 pi^4 / 4.
    return (
        at_least
        and only_there
        and agrees(free_surface_rayleigh(free_surface_wave_squared), free_surface_critical_rayleigh)
        and abs(free_surface_critical_rayleigh - exact("657.5114")) < exact("0.001")
        # Waves a little longer or shorter need more.
        and free_surface_rayleigh(free_surface_wave_squared * exact("0.9"))
        > free_surface_critical_rayleigh
        and free_surface_rayleigh(free_surface_wave_squared * exact("1.1"))
        > free_surface_critical_rayleigh
    )


@theorem
def rigid_plates_need_no_more_than_1707_7627_which_is_the_published_number():
    """Exact fractions, for a wave of 3.117 depths: at most 1707.7627, so at most 1708 for sure.

    The published number is 1707.762, which is 0.0007 below. So every layer between rigid plates
    with a Rayleigh number above 1707.7627 churns, and `heat_flow.convection_onset` says so: this
    bound is the number it holds as `rigid_rayleigh_proved_above`, and this theorem fails if the
    bound rises above it. A layer below 1707.7615, the published number less half of its last
    digit, rests, on the word of the publication. This program can bound the number from above and
    cannot bound it from below, so `convection_onset` does not decide the band between the two.
    The whole number 1708, the published one rounded up, is above the true one and is not used.
    """
    bound = rigid_rayleigh_bound(_RIGID_WAVE_SQUARED)
    flat_shapes = rigid_rayleigh_bound(_RIGID_WAVE_SQUARED, [exact(1), 0, 0], [exact(1), 0, 0])
    return (
        bound < _heat.rigid_rayleigh_proved_above
        and _heat.rigid_rayleigh_proved_above < 1708
        and bound > _heat.rigid_rayleigh_published_below
        and bound - rigid_published_rayleigh < exact("0.001")
        # A bound is never below the true value, so below the published one it would be a lie.
        and bound > rigid_published_rayleigh
        # Shapes that are worse give a larger bound: this is a bound and not a fit.
        and flat_shapes > exact("1749")
        # A different wave gives a bound too, and a larger one near here.
        and rigid_rayleigh_bound(exact("16")) > bound
        and rigid_rayleigh_bound(exact("4")) > bound
        # Two rigid plates hold the fluid more than two free surfaces do.
        and bound > free_surface_critical_rayleigh
    )


# ---------------------------------------------------------------------------------------------
# When the flow between two turning cylinders breaks into vortices
# ---------------------------------------------------------------------------------------------

_TAYLOR_SOURCE = "Taylor, Phil. Trans. R. Soc. A 223, 289 (1923), eqs. 5.43 and 7.11"


def _taylor_root(ratio, inner_radius, outer_radius):
    """Taylor's eq. 7.11: the greatest root P of his determinant, to about 1 per cent."""
    main = (1 + ratio) / (1 - ratio) - exact("0.652") * (outer_radius - inner_radius) / inner_radius
    return exact("0.0571") * main + exact("0.00056") / main


def taylor_onset_squared(ratio, inner_radius, outer_radius, viscosity):
    """The square of the inner cylinder's turning rate at which vortices appear.

    `ratio` is the outer rate over the inner, mu. Taylor's eq. 5.43 defines
    P = pi^4 nu^2 (R1 + R2) / (2 Omega1^2 d^3 R1^2 (1 - R2^2 mu / R1^2) (1 - mu)); the flow is
    unstable once P falls to the root of eq. 7.11, and this solves that for Omega1^2.
    """
    gap = outer_radius - inner_radius
    turning = (1 - outer_radius**2 * ratio / inner_radius**2) * (1 - ratio)
    root = _taylor_root(ratio, inner_radius, outer_radius)
    return (
        pi**4
        * viscosity**2
        * (inner_radius + outer_radius)
        / (2 * gap**3 * inner_radius**2 * turning * root)
    )


def _taylor_range(onset_rate, ratio, inner_radius, outer_radius, viscosity):
    """The cylinders turn one way, mu below R1^2/R2^2, and the gap is at most a quarter of R1."""
    return (
        0 <= ratio < inner_radius** 2 / outer_radius** 2
        and inner_radius < outer_radius <= inner_radius * exact("5/4")
    )


@law(when=_taylor_range, source=_TAYLOR_SOURCE)
def taylor_onset(onset_rate, ratio, inner_radius, outer_radius, viscosity):
    """The inner cylinder's rate where vortices appear is Taylor's, to his 1 per cent.

    Fluid between an inner cylinder turning at Omega1 and an outer one at mu Omega1 flows in
    circles until the inner rate passes `taylor_onset_squared`'s root. Taylor solved his
    determinant to 1 per cent, and checked the d/R1 correction up to a quarter. Past
    mu = R1^2/R2^2 the angular momentum grows outwards and the flow never breaks (Rayleigh), so
    the law refuses; turning the other way it needs more of the determinant than eq. 7.11 holds.
    The rate is checked squared, to keep it exact.
    """
    onset = taylor_onset_squared(ratio, inner_radius, outer_radius, viscosity)
    return exact("0.99") ** 2 <= onset_rate**2 / onset <= exact("1.01") ** 2


def _rate(value):
    """A turning rate over a viscosity of 1 cm^2/s, so it reads as Taylor's Omega/nu."""
    return quantity(f"{value} s^-1")


def _cylinders(inner):
    """Taylor's apparatus: the outer radius was 4.035 cm, and speeds were divided by nu."""
    return quantity(inner), quantity("4.035 cm"), quantity("1 cm^2/s")


@theorem
def taylor_calculated_the_rates_at_which_his_cylinders_broke_into_vortices():
    """Tables X and XI print the rates of eq. 7.11, and these are they, to 1 per cent.

    Omega1/nu is in cm^-2. With the outer cylinder still, his readings for R1 = 3.80 cm were 190.8,
    189.2 and 193.1, and for 3.55 cm, 70.7: each within the 2 per cent he gives for repeating a
    reading. With R1 = 3.00 cm the gap is a third of R1, and the law refuses; Taylor found his
    approximation there "getting appreciably inaccurate".
    """
    wide, narrow = _cylinders("3.80 cm"), _cylinders("3.55 cm")
    printed = [
        (wide, "0", "191.5"),
        (wide, "0.274", "203"),
        (wide, "0.666", "294"),
        (narrow, "0", "69.8"),
        (narrow, "0.569", "105.3"),
    ]
    seen = [(wide, "190.8"), (wide, "189.2"), (wide, "193.1"), (narrow, "70.7")]
    within_two = all(
        exact("0.98") ** 2
        <= _rate(r) ** 2 / taylor_onset_squared(exact(0), *c)
        <= exact("1.02") ** 2
        for c, r in seen
    )
    wider_than_a_quarter = _cylinders("3.00 cm")
    return (
        all(taylor_onset(_rate(r), exact(mu), *c) for c, mu, r in printed)
        and within_two
        and not taylor_onset.applies(_rate("27.6"), exact(0), *wider_than_a_quarter)
    )


@theorem
def nearly_equal_rotation_is_the_rigid_layer_that_churns():
    """As mu nears 1, Taylor's root 0.0571 is pi^4 over the rigid-plate Rayleigh number.

    Taylor notes that as mu tends to 1 his root is that of the first term alone, P' = 0.0571, and
    pi^4 / 0.0571 is within his 1 per cent of 1707.762, the number for a layer warmed from below.
    Spinning the outer cylinder at R1^2/R2^2 of the inner one is refused: by Rayleigh's criterion
    that flow is stable at every speed.
    """
    churn = pi**4 / exact("0.0571")
    wide = _cylinders("3.80 cm")
    still = (wide[0] / wide[1]) ** 2
    return abs(churn / rigid_published_rayleigh - 1) < exact("0.01") and not taylor_onset.applies(
        quantity("1000 s^-1"), still, *wide
    )


# ---------------------------------------------------------------------------------------------
# A body in a flow
# ---------------------------------------------------------------------------------------------


def _range_of_plate(nusselt, reynolds, prandtl):
    """The flow stays smooth along the plate: a Reynolds number below 500,000 (from the length),
    and motion spreads in the fluid at least 0.6 times as fast as heat does: a Prandtl number of
    at least 0.6.
    """
    return 0 < reynolds < 500000 and prandtl >= exact("0.6")


@law(
    when=_range_of_plate,
    source="Pohlhausen, ZAMM 1, 115 (1921), doi:10.1002/zamm.19210010205",
)
def laminar_plate(nusselt, reynolds, prandtl):
    """The average Nusselt number of a smooth flat plate, held at one temperature, is
    0.664 Re^(1/2) Pr^(1/3) (Pohlhausen, 1921; see Incropera, Fundamentals of Heat and Mass
    Transfer, chapter 7).

    The Nusselt number is the heat-transfer coefficient times the length over the conductivity.
    Approximate: this is the result of a boundary-layer calculation, not worked out here, and it
    was not compared with a measured value in this program, as no table of measurements could be
    read at its source. It needs a smooth, laminar boundary layer, which ends near a Reynolds
    number of 500,000 for a plate with a sharp front.
    """
    predicted = exact("0.664") * sqrt(reynolds) * exp(log(prandtl) / 3)
    return agrees(nusselt, predicted)


def reynolds_number(density, speed, length, viscosity):
    """The speed times the length, over the kinematic viscosity: the fluid's density times speed
    times length over its (dynamic) viscosity."""
    return density * speed * length / viscosity


def prandtl_number(heat_capacity, viscosity, conductivity):
    """How fast motion spreads in a fluid, against how fast heat does: c mu / k."""
    return heat_capacity * viscosity / conductivity


def plate_nusselt(reynolds, prandtl):
    """The Nusselt number that `laminar_plate` says, for a flow in its range."""
    if not laminar_plate.applies(exact("0.664") * sqrt(reynolds), reynolds, prandtl):
        raise ChemError(
            f"a laminar plate needs a Reynolds number below 500,000 and a Prandtl number of "
            f"at least 0.6: they are {reynolds} and {prandtl}"
        )
    return exact("0.664") * sqrt(reynolds) * exp(log(prandtl) / 3)


def transfer_coefficient(nusselt, conductivity, length):
    """The heat-transfer coefficient, in watts per square metre per kelvin: Nu k / L."""
    if not (conductivity > 0 * conductivity and length > 0 * length):
        raise ChemError("the conductivity and the length must be above zero")
    return nusselt * conductivity / length


def cooling_time_constant(heat_capacity, coefficient, area):
    """The time that a body of this heat capacity takes to lose a share 1 - 1/e of its excess
    temperature, if it loses heat only as `coefficient` times `area` times the excess: C / (h A).
    """
    if not (heat_capacity > 0 * heat_capacity and coefficient > 0 * coefficient):
        raise ChemError("the heat capacity and the coefficient must be above zero")
    return heat_capacity / (coefficient * area)


# Liquid water at 20 C, from Wikipedia, "Water (data page)", the 20 C row, as in `heat_flow`:
# volume 1.0018 dm^3/kg, heat capacity 4.183 kJ/(kg K), conductivity 598.4 mW/(m K), viscosity
# 1001 uPa s. One unit in the last digit each.
# Wikipedia, Water (data page), 20 C row
_water_density = 1 / measured("1.0018(1)e-3 m^3/kg", "wikipedia-water-data")
_water_capacity = measured("4183(1) J kg^-1 K^-1", "wikipedia-water-data")
_water_conductivity = measured("0.5984(1) W m^-1 K^-1", "wikipedia-water-data")
_water_viscosity = measured("1001(1)e-6 Pa s", "wikipedia-water-data")


def _a_slab_in_a_flow(amplitude, half, conductivity, heat_per_volume, coefficient, time):
    """Cut half of a slab into 6 cells, from its middle to a face that loses heat to a flow.

    The middle is shut off. A cell passes heat to its neighbours, in proportion to the
    conductivity. The face loses `coefficient` times how much warmer it is than the flow, which
    is at 0. The mean over the cells is read after the time.

    The last cell's middle is half a cell from the face, so the heat has that much of the slab to
    cross before it meets the flow: the two resistances, 1 / h and half a cell over k, are in
    series. Without the second, the face would be taken at the middle of the cell, and the slab
    would cool too fast, by 1.5% at Biot 0.1 and 2 time constants.
    `six_cells_are_as_good_as_twelve_at_the_edge` holds the cells to a finer cut.
    """
    return _slab_in_cells(amplitude, half, conductivity, heat_per_volume, coefficient, time, 6)


def _slab_in_cells(amplitude, half, conductivity, heat_per_volume, coefficient, time, cells):
    """`_a_slab_in_a_flow` with any number of cells."""
    width = half / cells
    pass_on = conductivity / (heat_per_volume * width**2)
    through = 1 / (1 / coefficient + width / (2 * conductivity))
    lose = through / (heat_per_volume * width)

    def rule(state):
        """How fast each cell cools: by what its neighbours have more than it, and
        at the face by the flow."""
        ghosts = (state[0], *state, state[-1])
        slopes = [pass_on * (ghosts[i] - 2 * ghosts[i + 1] + ghosts[i + 2]) for i in range(cells)]
        # The face cell has no neighbour outside: the flow takes heat there instead.
        slopes[-1] = pass_on * (state[-2] - state[-1]) - lose * state[-1]
        return tuple(slopes)

    count = 2 + int(middle(2 * time * pass_on).value)
    final = _simulation.follow(rule, [amplitude] * cells, time / count, count)[-1]
    return sum(final[1:], final[0]) / cells


def _thin_enough(amplitude, half, conductivity, heat_per_volume, coefficient, time):
    """The Biot number, h times the half thickness over k, is at most 1/10: the inside of the
    body is nearly as warm as its face, and the time is from nothing up to 2 time constants. The
    half thickness, the conductivity, the heat per volume, and the coefficient are above zero.
    """
    if not (
        half > 0 * half
        and conductivity > 0 * conductivity
        and heat_per_volume > 0 * heat_per_volume
        and coefficient > 0 * coefficient
        and time >= 0 * time
    ):
        return False
    return (
        10 * coefficient * half <= conductivity and time * coefficient <= 2 * heat_per_volume * half
    )


@reduction(
    of=_a_slab_in_a_flow,
    when=_thin_enough,
    tried=[
        (
            quantity("10 K"),
            quantity("5 mm"),
            quantity("237 W m^-1 K^-1"),
            quantity("2.4e6 J m^-3 K^-1"),
            quantity("400 W m^-2 K^-1"),
            quantity("30 s"),
        ),
        (
            quantity("10 K"),
            quantity("5 mm"),
            quantity("20 W m^-1 K^-1"),
            quantity("2.4e6 J m^-3 K^-1"),
            quantity("400 W m^-2 K^-1"),
            quantity("30 s"),
        ),
        (
            quantity("10 K"),
            quantity("5 mm"),
            quantity("20 W m^-1 K^-1"),
            quantity("2.4e6 J m^-3 K^-1"),
            quantity("400 W m^-2 K^-1"),
            quantity("60 s"),
        ),
    ],
    # The limit is the estimate below at the edge of the range: a third of the Biot number, 1/30,
    # times 2 time constants, which is 1/15. It does not come from the gaps that were seen.
    within=exact("1/15"),
)
def lumped_cooling(amplitude, half, conductivity, heat_per_volume, coefficient, time):
    """A body in a flow, if it is thin or conducts well, fades at the pace h / (rho c L), as
    one lump: Newton's law of cooling, e^(-t / tau), with tau = rho c L / h.

    Approximate: the middle stays a little warmer than the face, which slows the true cooling.
    The slowest wave of the slab fades at a rate that is lower than this one by about a third of
    the Biot number Bi (it is Bi (1 - Bi / 3) for small Bi: the root of x tan(x) = Bi). So the
    exponent t / tau is off by Bi / 3 of itself, and the mean excess by a share Bi t / (3 tau) of
    itself, which is 1/15 at the edge of the range, Bi = 1/10 and t = 2 tau. The limit is that
    estimate, and a gap above it would show the estimate wrong. The range ends there because the
    same estimate gives 1/10 at 3 time constants, and the formula is not claimed beyond what the
    estimate bounds; the cells show 9.4% there, so the estimate holds.
    """
    return amplitude * exp(-coefficient * time / (heat_per_volume * half))


@theorem
def six_cells_are_as_good_as_twelve_at_the_edge():
    """At Biot 0.1 and 2 time constants, 6 cells and 12 cells differ by far less than the margin.

    The limit of `lumped_cooling` is 1/15, and the gap against 6 cells is 6.35%, so the margin
    is 0.3%. A cut that moved by more than that between 6 and 12 cells would say that the cells,
    and not the formula, were being judged. They differ by 0.07%, and the gap falls a little
    with the finer cut, from 6.35% to 6.29%, as a cut converging to the slab does.
    """
    amplitude, half = quantity("10 K"), quantity("5 mm")
    h, c = quantity("400 W m^-2 K^-1"), quantity("2.4e6 J m^-3 K^-1")
    conductivity = 10 * h * half
    time = 2 * c * half / h
    six = _slab_in_cells(amplitude, half, conductivity, c, h, time, 6)
    twelve = _slab_in_cells(amplitude, half, conductivity, c, h, time, 12)
    lump = lumped_cooling(amplitude, half, conductivity, c, h, time)
    margin = exact("1/15") - abs(lump - six) / six
    return (
        _thin_enough(amplitude, half, conductivity, c, h, time)
        and abs(six - twelve) / six < margin
        and abs(lump - twelve) / twelve < abs(lump - six) / six
    )


@theorem
def a_plate_in_a_water_flow_cools_with_a_coefficient_that_the_flow_sets():
    """Water at 20 C at 0.5 m/s along a copper plate 10 cm long: Re ~ 5e4, Pr ~ 7, Nu ~ 280,
    h ~ 1700 W/(m^2 K). The plate is 2 mm thick and cools with a time constant of about 2 s.

    All numbers of the water are those of the table above.
    """
    length = quantity("0.1 m")
    re = reynolds_number(_water_density, quantity("0.5 m/s"), length, _water_viscosity)
    pr = prandtl_number(_water_capacity, _water_viscosity, _water_conductivity)
    nu = plate_nusselt(re, pr)
    h = transfer_coefficient(nu, _water_conductivity, length)
    # Two faces of a copper plate, 2 mm thick, per square metre: 8960 kg/m^3 times 385 J/(kg K).
    capacity = quantity("0.002 m^3") * quantity("8960 kg/m^3") * quantity("385 J kg^-1 K^-1")
    tau = cooling_time_constant(capacity, h, 2 * quantity("1 m^2"))
    return (
        laminar_plate(nu, re, pr)
        and abs(re - exact("49800")) < exact("500")
        and abs(pr - exact("7.0")) < exact("0.1")
        and abs(h - quantity("1700 W m^-2 K^-1")) < quantity("30 W m^-2 K^-1")
        and quantity("1.9 s") < tau < quantity("2.2 s")
        # Four times the speed doubles the Reynolds number's root, so the coefficient.
        and agrees(plate_nusselt(4 * re, pr), 2 * nu)
        # A flow that is too fast, or a fluid that is too conducting, is outside the law.
        and not laminar_plate.applies(nu, exact("600000"), pr)
        and not laminar_plate.applies(nu, re, exact("0.01"))
    )


@theorem
def a_flat_plate_has_a_biot_number_below_a_tenth_if_it_is_thin_or_copper():
    """Copper (k = 401 W/(m K)) in this flow: a plate of 2 mm has Bi = h L / k of about 0.004,
    so one lump is the right picture, and Newton's cooling, with the coefficient above, fades the
    excess as `heat_flow.newton_cooling` says. A plate of glass is not."""
    h = quantity("1700 W m^-2 K^-1")
    half = quantity("1 mm")
    copper, glass = quantity("401 W m^-1 K^-1"), quantity("1 W m^-1 K^-1")
    c = quantity("3.45e6 J m^-3 K^-1")
    near = (quantity("5 K"), half, copper, c, h, quantity("1 s"))
    far = (quantity("5 K"), half, glass, c, h, quantity("1 s"))
    # The time constant of one lump, rho c L / h, and the excess after a second.
    tau = c * half / h
    surroundings = quantity("300 K")
    now = surroundings + lumped_cooling(*near)
    return (
        lumped_cooling.applies(*near)
        and not lumped_cooling.applies(*far)
        and _heat.newton_cooling(now, quantity("305 K"), surroundings, tau, quantity("1 s"))
    )


# ---------------------------------------------------------------------------------------------
# Boiling
# ---------------------------------------------------------------------------------------------

# Saturated water at 0.1 MPa (372.76 K), from the NIST Chemistry WebBook, fluid properties
# (IAPWS-95 formulation), row at 0.10000 MPa. One unit in the last digit. 1 atm is 1.3% more
# pressure, which raises the vapour density by 1.3% and the critical flux by under 1%.
# NIST Chemistry WebBook, saturated water, 0.10000 MPa row
liquid_density_at_boiling = measured("958.63(1) kg/m^3", "nist-webbook-fluids")
vapour_density_at_boiling = measured("0.59034(1) kg/m^3", "nist-webbook-fluids")
tension_at_boiling = measured("0.058988(1) N/m", "nist-webbook-fluids")
# The heat of boiling in the NIST table is 2257.4 kJ/kg. `phases` gives it from OpenStax,
# 40.656 kJ/mol, over the molar mass: a second value to compare, and the one used.


def latent_heat_per_mass(substance):
    """The heat that boiling takes for each kilogram: the heat per mole of `phases`, over the
    mass of a mole."""
    return _phases.points(substance).boiling_heat / (mass(substance) * quantity("1 g/mol"))


def heat_to_boil(substance, boiled):
    """The heat that boils this mass of a substance, which stays at its boiling point."""
    return boiled * latent_heat_per_mass(substance)


def boiling_regime(excess):
    """The regime of Nukiyama's curve for water at 1 atm, from how far a hot surface is above 100 C.

    Below about 5 K the water only churns by buoyancy (natural convection). Up to about 30 K bubbles
    form and rise, which carries heat better than anything else (nucleate boiling), up to the
    critical heat flux. Above it, patches of vapour film come and go (transition boiling), until a
    steady film of vapour covers the surface above about 120 K (film boiling), which insulates it.
    These bounds are approximate, read from Incropera, Fundamentals of Heat and Mass Transfer,
    chapter 10, for water at 1 atm. They are quoted, and not worked out, and they move with the
    surface and the pressure.
    """
    if excess <= 0 * excess:
        raise ChemError(f"the surface is not above the boiling point: it is {excess} above it")
    for name, upper in (
        ("natural convection", quantity("5 K")),
        ("nucleate boiling", quantity("30 K")),
        ("transition boiling", quantity("120 K")),
    ):
        if excess < upper:
            return name
    return "film boiling"


def _large_surface(flux, latent, vapour, liquid, tension, size):
    """The surface is at least ten times as wide as the capillary length, so the vapour leaves by
    waves and not by one bubble. The heat of boiling, the densities, and the tension are above
    zero, and the liquid is denser than its vapour.

    That the pool is at its boiling point, and not colder, is not checked: the numbers are those of
    the saturated liquid and its vapour, and the law says nothing for a pool that is subcooled.
    """
    if not (
        latent > 0 * latent
        and vapour > 0 * vapour
        and tension > 0 * tension
        and liquid > vapour
        and size > 0 * size
    ):
        return False
    return size >= 10 * _surfaces.capillary_length(tension, liquid - vapour)


@law(
    when=_large_surface,
    source=(
        "Zuber, Hydrodynamic Aspects of Boiling Heat Transfer, thesis (1959), doi:10.2172/4175511"
    ),
)
def zuber(flux, latent, vapour, liquid, tension, size):
    """The largest heat flux that a boiling surface can pass is 0.131 h_fg sqrt(rho_v)
    (sigma g (rho_l - rho_v))^(1/4) (Zuber, 1959): above it vapour leaves too slowly for liquid to
    come back.

    Approximate: the constant 0.131 is Zuber's theoretical one, for a surface that is large;
    Lienhard and Dhir (1973) found 0.149 for a large flat plate, 14% more (1.14 times, in their
    paper; both constants are listed in table 1 of Liang and Mudawar, 2018). The one measurement
    here is of a heater below its range, and lies above this law and near the other constant.
    Small heaters, and ones with a rough or a coated face, can pass more.
    It is written with the fourth power on both sides, which keeps it exact.
    """
    return agrees(flux**4, zuber_flux_to_the_fourth(latent, vapour, liquid, tension))


def zuber_flux_to_the_fourth(latent, vapour, liquid, tension):
    """The fourth power of the flux that `zuber` says.

    It is 0.131^4 h_fg^4 rho_v^2 sigma g (rho_l - rho_v).

    The flux itself is a fourth root, which is not exact, so claims are made about this.
    """
    return (
        exact("0.131") ** 4
        * latent**4
        * vapour**2
        * tension
        * _constants.standard_gravity
        * (liquid - vapour)
    )


@theorem
def water_boiling_at_one_atmosphere_cannot_pass_much_more_than_1_1_megawatts_per_square_metre():
    """Zuber's flux for saturated water at 0.1 MPa is between 1.10 and 1.12 MW/m^2.

    The heat of boiling is 2257 kJ/kg, from `phases` (OpenStax: 40.656 kJ/mol over 18.015 g/mol),
    and the NIST table gives 2257.4. The flux is a prediction, not a measurement. It matches what
    Wikipedia ("Critical heat flux") calls "approximately 1000 kW/m^2" for 1 atm, which is also a
    computation and not a measurement.
    """
    latent = latent_heat_per_mass(water)
    args = (latent, vapour_density_at_boiling, liquid_density_at_boiling, tension_at_boiling)
    fourth = zuber_flux_to_the_fourth(*args)
    # The fourth power has a unit that is a square of a square, so it has a root of a root.
    flux = sqrt(sqrt(fourth))
    size = quantity("0.1 m")
    return (
        abs(latent - quantity("2257.4 kJ/kg")) < quantity("1 kJ/kg")
        and quantity("1.10 MW/m^2") < flux < quantity("1.12 MW/m^2")
        # The law accepts that flux, and not twice it, and not a heater of 1 mm.
        and zuber(flux, *args, size)
        and not zuber(2 * flux, *args, size)
        and not zuber.applies(flux, *args, quantity("1 mm"))
        # Four times the vapour density multiplies the fourth power by 16 (15.97, as the liquid is
        # less dense by the extra vapour): the flux doubles.
        and abs(zuber_flux_to_the_fourth(latent, 4 * args[1], *args[2:]) - 16 * fourth)
        < fourth / 20
    )


# Measured: Sakashita, Int. J. Heat Mass Transfer 55, 7312 (2012), read in full (the author's copy,
# Hokkaido University repository). The uncoated surface is the Ni-plated top of a 12 mm copper
# block in a flange, in de-ionized water at atmospheric pressure, boiled 30 min to drive off gas.
# Two runs both gave a critical heat flux of 1.31 MW/m^2 (fig. 6). The paper states no error for
# it, so the bound is one unit of the last printed digit as a standard uncertainty, which does not
# include the thermocouples or the heat lost from the block: it is a floor for the true error.
measured_flux_of_a_small_heater = measured("1.31(1) MW/m^2", "sakashita-2012")
heater_width = quantity("12 mm")


@theorem
def a_measured_heater_of_water_passes_more_than_zuber_says_and_is_closer_to_lienhard_and_dhir():
    """A 12 mm heater in boiling water passed 1.31 MW/m^2, 19% above Zuber's 1.10 and 4% above 1.25.

    The measurement is Sakashita (2012): the copper face of a block 12 mm across, in saturated
    water at 1 atm, two runs of 1.31 MW/m^2. The two constants are 0.131 (Zuber, 1959) and 0.149
    (Lienhard and Dhir, 1973); the review of Liang and Mudawar (Int. J. Heat Mass Transfer 117,
    1352, 2018, table 1), read in full, lists both as the constants for an upward-facing surface,
    and Lienhard and Dhir (J. Heat Transfer 95, 152, 1973) give their law as 1.14 times Zuber's.
    The heater is 4.8 capillary lengths across, and `zuber` is for ten or more, so it is outside
    the range of the law, which the theorem checks. Nature does not agree with Zuber's number
    here, and the program says so: the measured flux is above it by more than its bounds, and
    nearer to Lienhard and Dhir's. That is the direction that the docstring of `zuber` gives for
    other reasons (a heater that is small or of another face passes more), so this is not a test
    of the law in its range. No measurement of a large, clean plate in water could be read here.
    The 12 mm heater is one source, with a printed error that is only its last digit.
    """
    latent = latent_heat_per_mass(water)
    args = (latent, vapour_density_at_boiling, liquid_density_at_boiling, tension_at_boiling)
    flux = sqrt(sqrt(zuber_flux_to_the_fourth(*args)))
    lienhard_dhir = flux * exact("0.149") / exact("0.131")
    flux_measured = measured_flux_of_a_small_heater
    return (
        not zuber.applies(flux, *args, heater_width)
        and heater_width < 10 * _surfaces.capillary_length(args[3], args[2] - args[1])
        and flux_measured > flux
        and abs(flux_measured - lienhard_dhir) < abs(flux_measured - flux)
    )


@theorem
def a_surface_goes_through_the_regimes_of_the_boiling_curve_as_it_gets_hotter():
    """Nukiyama's curve for water at 1 atm: convection, bubbles, a patchy film, a film of vapour."""
    return [
        boiling_regime(quantity(x)) for x in ("2 K", "10 K", "29 K", "50 K", "119 K", "130 K")
    ] == [
        "natural convection",
        "nucleate boiling",
        "nucleate boiling",
        "transition boiling",
        "transition boiling",
        "film boiling",
    ]
