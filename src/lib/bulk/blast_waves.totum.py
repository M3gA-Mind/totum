"""A great explosion in air, from very little matter: the blast wave of Taylor and Sedov.

Once the blast has swept up far more air than the bomb or star weighed, only three numbers
still matter: the energy, the density of the air ahead, and the time. Just one length can be
made from them, so the radius has to grow as (energy * time^2 / density)^(1/5). Taylor worked
this out in 1941, and von Neumann and Sedov found the flow inside as an exact formula.

This program does not take that formula on trust. It puts the flow into the equations of a
moving gas, checks what happens at the front, and adds up the energy inside.

A place inside is named by a number `x`: 0 in the middle and 1 at the front. `index` is the
ratio of the two heat capacities of the gas, and 7/5 suits air that is not too hot.
"""

_calculus = use("calculus")
_mechanics = use("mechanics")
_euler = use("compressible_flow")
_shocks = use("normal_shocks")
_exp, _log = _calculus.exponential, _calculus.logarithm

# The ratio of heat capacities of air, 7/5, as for a gas of two-atom
# molecules.
air_index = exact("7/5")


class Blast:
    """The exact flow inside a strong blast, for a gas with this ratio of heat capacities.

    Sizes are compared with the front: radius 1, and density 1 for the air ahead of it. The
    formula is from Landau and Lifshitz, Fluid Mechanics, section 106.
    """

    def __init__(self, index):
        """Work out the powers in the formula."""
        if not 1 < index < 2:
            raise ChemError(f"the ratio of heat capacities must be between 1 and 2, not {index}")

        # The powers in the formula of Landau and Lifshitz, all set by the
        # ratio of heat capacities.
        g = self.index = index
        first = -(13 * g**2 - 7 * g + 12) / ((3 * g - 1) * (2 * g + 1))
        self._radius_powers = (exact(-2), first, 5 * (g - 1) / (2 * g + 1))
        self._density_powers = (3 / (2 * g + 1), -first / (2 - g), -2 / (2 - g))

        # A strong front squeezes the gas (g + 1) / (g - 1) times: one over
        # this step.
        self._step = (g - 1) / (g + 1)

    def pace(self, x):
        """The speed of the gas, compared with a point that keeps its share of the radius."""
        return (1 + self._step * x) / self.index

    def _logs(self, x):
        """Logarithms of three parts of the formula, each of them smooth and 0 at the front."""
        g, pace = self.index, self.pace(x)
        return (
            _log((g + 1) / 2 * pace),
            _log((g + 1) / (7 - g) * (5 - (3 * g - 1) * pace)),
            _log((1 - pace) / self._step),
        )

    def log_radius(self, x):
        """The logarithm of the distance from the middle, as a share of the radius."""
        speed, spread, _ = self._logs(x)
        a, b, c = self._radius_powers
        return (a * speed + b * spread + c * _log(x)) / 5

    def density(self, x):
        """The density, compared with the air ahead."""
        _, spread, rest = self._logs(x)
        a, b, c = self._density_powers
        return _exp(a * _log(x) + b * spread + c * rest) / self._step

    def _heat_times_x(self, x):
        """The heat times x, which unlike the heat is finite in the middle."""
        pace = self.pace(x)
        return (self.index - 1) * (1 - pace) * pace**2 / (2 * self._step)

    def heat(self, x):
        """Pressure over density, in units of the squared speed of a point that keeps its share."""
        return self._heat_times_x(x) / x

    def flow(self, x, time):
        """Place, density, speed, and pressure, as series of place and time.

        The radius of the front is time^(2/5) here. The formula gives the place for each x, so it
        is turned around: one step of Newton's method is exact to first order.
        """
        # The place that the formula gives, as a series in x.
        (u,) = _calculus.variables(x, order=1)
        place = self.log_radius(u)

        # The front is at time^(2/5). r and t are the place and the time, as
        # series.
        front = exp(exact("2/5") * log(time))
        r, t = _calculus.variables(front * exp(place.value), time, order=1)

        # How far x is off at r and t, and one step of Newton's method to
        # put it right.
        off = _log(r) - exact("2/5") * _log(t) - place.value
        there = x + off / _calculus.derivative(place, 0).value

        # The speed of a point that keeps its share of the radius, as r
        # grows like t^(2/5).
        keeps = exact("2/5") * r / t
        density = self.density(there)
        return r, density, keeps * self.pace(there), density * self.heat(there) * keeps**2

    def _add_shells(self, radii, per_mass, hot=0):
        """Add up density * radius^(radii - 1) * per_mass / x^hot over the whole radius.

        Near the middle the sum goes as x to some power. That power is split off, because the
        rest is smooth there, and `integral_from_zero` needs it so.
        """
        g = self.index
        a, b, c = self._radius_powers
        thin, spreading, thick = self._density_powers
        share = exact(radii) / 5

        def smooth(x):
            """What each x adds, with the power of x at the middle split off."""
            pace = self.pace(x)
            speed, spread, rest = self._logs(x)

            # How fast radius^5 grows with x: its own slope, times x, divided by itself.
            gain = self._step * x / g
            widening = a * gain / pace - b * (3 * g - 1) * gain / (5 - (3 * g - 1) * pace) + c
            logs = share * (a * speed + b * spread) + spreading * spread + thick * rest
            return _exp(logs) / self._step * per_mass(x) * widening / 5

        return _calculus.integral_from_zero(smooth, thin + share * c - hot, exact(1))

    def mass(self):
        """All the gas inside the front."""
        return 4 * pi * self._add_shells(3, lambda x: 1)

    def energy_number(self):
        """The energy of the blast, divided by density * radius^5 / time^2.

        It adds up the energy of motion and of heat over every shell. In the middle the gas is
        endlessly hot, as 1 / x, so one power of x is taken out of the energy per mass.
        """

        def per_mass(x):
            """Energy of motion and of heat per unit of mass at x, times x."""
            return x * self.pace(x) ** 2 / 2 + self._heat_times_x(x) / (self.index - 1)

        return 16 * pi / 25 * self._add_shells(5, per_mass, hot=1)


# The blast in air, and its energy number, which the formulas below
# use unless told otherwise.
air = Blast(air_index)
_air_number = air.energy_number()


def blast_energy(density, radius, time, energy_number=_air_number):
    """The energy of an explosion, from how far its front has come at one moment."""
    return energy_number * density * radius**5 / time**2


def front_speed(radius, time):
    """How fast the front moves. It slows down, as it has ever more gas to push."""
    return exact("2/5") * radius / time


def front_pressure(density, radius, time, index=air_index):
    """The pressure just behind the front."""
    return 2 / (index + 1) * density * front_speed(radius, time) ** 2


def _strong(energy, density, radius, time, outside):
    """The pressure behind the front is over 10 times the pressure `outside`, ahead of it."""
    return front_pressure(density, radius, time) > 10 * outside


@law(
    when=_strong,
    source="G. I. Taylor, Proc. R. Soc. A 201, 159 (1950), doi:10.1098/rspa.1950.0049",
)
def blast_wave(energy, density, radius, time, outside):
    """The fifth power of the radius grows as energy * time^2 / density (Taylor and Sedov).

    It holds for an explosion from a point that loses no light, in a gas whose ratio of heat
    capacities is 7/5. Air at thousands of degrees is not quite like that.
    """
    return agrees(energy, blast_energy(density, radius, time))


def _d(x, by):
    """A slope as a number, by place (0) or by time (1)."""
    return _calculus.derivative(x, by).value


def _a_round_flow(flow):
    """The flow is a place, a density, a speed, and a pressure, with the place, the density, and
    the pressure above zero.
    """
    return len(flow) == 4 and flow[0].value > 0 and flow[1].value > 0 and flow[3].value > 0


@law(
    when=_a_round_flow,
    source="G. I. Taylor, Proc. R. Soc. A 201, 159 (1950), doi:10.1098/rspa.1950.0049",
)
def gas_is_kept(flow):
    """The gas in a shell changes only by what flows in and out.

    For round flows: `flow` gives place, density, speed, and pressure as series of place and time.
    """
    r, density, speed, _ = flow
    return agrees(_d(density, 1) + _d(r**2 * density * speed, 0) / r.value**2, 0)


@law(
    when=_a_round_flow,
    source="G. I. Taylor, Proc. R. Soc. A 201, 159 (1950), doi:10.1098/rspa.1950.0049",
)
def pressure_moves_gas(flow):
    """The second law of Newton for a small piece of gas, with no friction (Euler)."""
    _, density, speed, pressure = flow
    gaining = _d(speed, 1) + speed.value * _d(speed, 0)
    # Convert the nondimensional equation to the units of Newton's second law
    # by taking a reference volume whose unit density gives one kilogram.
    return _mechanics.newton_second(
        -_d(pressure, 0) * quantity("1 N"),
        density.value * quantity("1 kg"),
        gaining * quantity("1 m/s^2"),
    )


def _a_round_flow_of_a_gas(flow, index):
    """The flow is a place, a density, a speed, and a pressure, with the place, the density, and
    the pressure above zero, and the ratio of heat capacities is above 1.
    """
    return _a_round_flow(flow) and index > 1


@law(
    when=_a_round_flow_of_a_gas,
    source="G. I. Taylor, Proc. R. Soc. A 201, 159 (1950), doi:10.1098/rspa.1950.0049",
)
def no_heat_is_exchanged(flow, index):
    """Behind the front, pressure / density^index stays the same for each piece of gas."""
    _, density, speed, pressure = flow
    mixed = _log(pressure) - index * _log(density)
    return agrees(_d(mixed, 1) + speed.value * _d(mixed, 0), 0)


def _front_range(index, density, speed, pressure):
    """The heat capacity ratio exceeds one, density is positive, lab speed lies
    strictly between zero and the front speed, and pressure is nonnegative.
    """
    return index > 1 and density > 0 and 0 < speed < 1 and pressure >= 0


@law(
    when=_front_range,
    source=(
        "NACA Report 1135, Equations, Tables, and Charts for Compressible Flow, "
        "https://ntrs.nasa.gov/citations/19930091059, normal shock waves, equations (84)-(86)"
    ),
)
def front_keeps_everything(index, density, speed, pressure):
    """Check the cold-upstream limit of the normal-shock jump in the frame of the front.

    The upstream gas is at rest in the lab frame. Normalize the front speed and upstream
    density to one, then subtract the lab-frame gas speed from the front speed.
    The finite-Mach speed and pressure are affine in q, the upstream pressure in units
    of upstream ram pressure. At fixed gamma > 1 the speed tends to (gamma - 1)/(gamma + 1)
    and the pressure to 2/(gamma + 1) as q tends to zero. The density ratio is the reciprocal
    of the front-frame speed ratio, so it tends to (gamma + 1)/(gamma - 1).
    """
    front_speed_unit = quantity("1 m/s")
    rho = quantity("1 kg/m^3")
    before = (rho, front_speed_unit, quantity("0 Pa"))
    after = (density * rho, (1 - speed) * front_speed_unit, pressure * quantity("1 Pa"))
    return (
        _euler.euler_mass_flux(*before[:2], *after[:2])
        and _euler.euler_momentum_flux(*before, *after)
        and _euler.euler_energy_flux(index, *before, *after)
    )


@theorem
def the_normal_shock_limit_obeys_the_front_fluxes():
    """At zero upstream pressure the strong-shock state conserves all three fluxes for any gamma."""
    index = unknown("gamma")
    compression = unknown("compression")
    speed_ratio = unknown("front_speed_ratio")
    scaled_pressure = unknown("scaled_pressure")
    with given(
        index > 1,
        compression > 0,
        speed_ratio > 0,
        scaled_pressure >= 0,
        (index - 1) * compression == index + 1,
        (index + 1) * speed_ratio == index - 1,
        (index + 1) * scaled_pressure == 2,
        example=[
            index == air_index,
            compression == 6,
            speed_ratio == exact("1/6"),
            scaled_pressure == exact("5/6"),
        ],
    ):
        rho = quantity("1 kg/m^3")
        speed = quantity("1 m/s")
        pressure = quantity("1 Pa")
        before = (rho, speed, 0 * pressure)
        after = (rho * compression, speed * speed_ratio, pressure * scaled_pressure)
        return (
            show(_euler.euler_mass_flux(*before[:2], *after[:2]))
            and show(_euler.euler_momentum_flux(*before, *after))
            and show(_euler.euler_energy_flux(index, *before, *after))
        )


@theorem
def the_cold_front_accepts_bounded_gas_states():
    """A bounded value for the calibrated heat capacity ratio keeps its uncertainty."""
    # 7/5 is the diatomic ideal-gas value. A bounded fraction tests agreement
    # arithmetic without introducing an experimental claim.
    index = Quantity.bounded(exact("7/5"), (0,) * 7, exact("0.001"))
    return front_keeps_everything(index, 6, exact("5/6"), exact("5/6"))


# Three gases: one with a ratio of 6/5, air, and a gas of single
# atoms, with 5/3.
_indices = (exact("6/5"), air_index, exact("5/3"))


@theorem
def the_flow_obeys_the_equations_of_a_moving_gas():
    """At places from the front to deep inside, for three different gases."""

    def obeys(blast, x):
        """Whether the flow at x, at time 3/2, keeps its gas, obeys Newton,
        and keeps its heat.
        """
        flow = blast.flow(exact(x), exact("3/2"))
        return (
            gas_is_kept(flow)
            and pressure_moves_gas(flow)
            and no_heat_is_exchanged(flow, blast.index)
        )

    return all(obeys(Blast(g), x) for g in _indices for x in ("9/10", "1/3", "1e-2", "1e-9"))


@theorem
def the_front_keeps_mass_momentum_and_energy():
    """With numbers that are exact, so nothing hides in an error bound."""

    def jump(g):
        """Whether the gas just behind the front is squeezed as it must be,
        and keeps its mass, momentum, and energy.
        """
        blast, front = Blast(g), exact(1)
        pace, density = blast.pace(front), blast.density(front)
        pressure = density * blast.heat(front)
        limit = (g, 0, density, 1 - pace, pressure)
        return (
            _shocks.normal_shock_velocity(*limit)
            and _shocks.normal_shock_pressure(*limit)
            and _shocks.normal_shock_density(*limit)
            and front_keeps_everything(g, density, pace, pressure)
            and not front_keeps_everything.applies(g, density, 0, pressure)
        )

    return all(jump(g) for g in _indices)


@theorem
def a_flow_is_four_series_and_a_gas_has_a_ratio_above_one():
    """Three series, or a ratio of 1, are no flow of a gas, so the laws refuse them."""
    flow = air.flow(exact("1/3"), exact("3/2"))
    return (
        gas_is_kept.applies(flow)
        and pressure_moves_gas.applies(flow)
        and no_heat_is_exchanged.applies(flow, air_index)
        and not any(
            (
                gas_is_kept.applies(flow[:3]),
                pressure_moves_gas.applies(flow[:3]),
                no_heat_is_exchanged.applies(flow, exact(1)),
            )
        )
    )


@theorem
def a_slightly_different_flow_is_caught():
    """Faster gas would not obey the equations, so the checks above mean something."""
    r, density, speed, pressure = air.flow(exact("1/3"), exact("3/2"))

    # The same flow, with the gas moving 0.1% faster.
    faster = r, density, speed * exact("1.001"), pressure
    return not gas_is_kept(faster) and not pressure_moves_gas(faster)


@theorem
def the_energy_number_is_the_one_of_taylor():
    """Step by step and by hand, he found 0.856 for 7/5, and 0.487 for a gas of single atoms.

    The exact flow gives 0.851 and 0.493, so he was within 1.5% (Proc. R. Soc. A 201, 175, table 3).
    """
    return abs(_air_number - exact("0.8511")) < exact("0.0001") and all(
        abs(Blast(exact(g)).energy_number() / exact(found) - 1) < exact("0.015")
        for g, found in (("7/5", "0.856"), ("5/3", "0.487"))
    )


@theorem
def all_the_gas_is_still_there():
    """The formula does not say so, and one wrong power in it would show up here."""
    return all(
        agrees(found, 4 * pi / 3) and abs(found - 4 * pi / 3) < exact("1e-4")
        for found in (Blast(g).mass() for g in _indices)
    )


@theorem
def the_middle_is_thin_and_hot_but_keeps_its_pressure():
    """Over the inner half of the ball the pressure hardly changes, while the gas thins out."""
    # Pressure is density times heat, and heat is counted in the squared speed
    # of a point that keeps its share, which grows as the square of its radius.
    outer, inner = exact("1e-3"), exact("1e-9")
    pressures = [air.density(x) * air.heat(x) * exp(2 * air.log_radius(x)) for x in (outer, inner)]
    return (
        exp(air.log_radius(outer)) < exact("1/2")
        and abs(pressures[0] / pressures[1] - 1) < exact("0.01")
        and air.density(inner) < air.density(outer) / 1000
        and air.heat(inner) > 1000 * air.heat(outer)
    )


@theorem
def a_dead_star_spreads_the_same_way():
    """An estimate for a supernova of 1e44 J in thin gas, with one hydrogen atom per cm^3.

    It takes some 850 years to reach a radius of 5 parsecs, or 16.3 light-years.
    """
    # The mass of one hydrogen atom: its molar mass, over a mole
    # (6.022e23 of anything).
    atom = quantity("1.008 g/mol") / use("constants").avogadro
    density, radius = atom / quantity("1 cm^3"), quantity("16.3 ly")

    # Turn the blast law around for the time:
    # time^2 = number * density * radius^5 / energy.
    squared = Blast(exact("5/3")).energy_number() * density * radius**5 / quantity("1e44 J")
    return quantity("800 yr") < sqrt(squared) < quantity("900 yr")


@theorem
def a_strong_blast_is_accepted_and_a_weak_one_refused():
    """After the front has slowed to about the speed of sound, the air ahead pushes back."""
    # Air near room temperature, with a density of about 1.2 kg/m^3,
    # at one atmosphere.
    density, outside = quantity("1.2 kg m^-3"), quantity("1 atm")

    def accepted(radius, time):
        """Whether the law holds for a front at this radius at this time."""
        energy = blast_energy(density, radius, time)
        return blast_wave.applies(energy, density, radius, time, outside)

    # A front 100 m out after 10 ms is still strong. At 1 km after 2 s,
    # it is too slow.
    return accepted(quantity("100 m"), quantity("10 ms")) and not accepted(
        quantity("1 km"), quantity("2 s")
    )
