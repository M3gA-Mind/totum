"""Gas that pushes gas, followed shell by shell: an explosion, worked out from nothing but Newton.

The air around an explosion is cut into thin round shells. Each has a mass, a place, a speed, and
heat. A shell with more pressure behind it than ahead speeds up, and one that is squeezed gets
hotter by the work done on it. That is all the rules there are. A front forms by itself.

At the front the gas changes within a few molecules' flight, far less than a shell. Von Neumann and
Richtmyer (J. Appl. Phys. 21, 232, 1950) showed what to do: give shells that run into each other
some friction. It turns motion into heat as a real front does, spread over a few shells.

This is a simulation, so its numbers are estimates. It uses rational arithmetic within each step
and rounds the updated state. Speeds are rounded to a grid spaced at 2^-80 of the initial hot
gas sound speed, so tiny simulated motions do not grow the fractions indefinitely. The shell width
also affects the result: the radius is about 2% off for shells of 1 m around an explosion of 70 TJ.
The model leaves out light and takes the two heat capacities of air to have a fixed ratio, which
very hot air does not.
"""

from itertools import pairwise as _pairwise

from totum.numbers.units import middle as _middle

_blast_waves = use("blast_waves")
_mechanics = use("mechanics")

_METRE, _SECOND = quantity("1 m"), quantity("1 s")

# The ratio of the two heat capacities of air, 7/5, as for a gas of molecules of
# two atoms.
_AIR = exact("7/5")

# How strong the friction between shells that run into each other is, in the
# rule of von Neumann and Richtmyer.
_FRICTION = 2

# Each step lasts a quarter of the time that sound, or a closing shell, takes to
# cross a shell.
_PACE = exact("1/4")


def _plain(x, unit):
    """The middle of a quantity as a plain number in the given unit."""
    return _middle(x / unit).value


class Burst:
    """A ball of hot gas in still air, and what becomes of it."""

    def __init__(self, energy, density, pressure, hot, width, shells, index=_AIR):
        """Put `energy` into the innermost `hot` shells. All shells start out equally thick."""
        # The ratio of heat capacities, less one: what turns heat per kilogram
        # into pressure.
        self._extra = index - 1

        # Each shell lies between two edges, which move. The speeds are those of
        # the edges.
        self._edges = [_plain(width, _METRE) * i for i in range(shells + 1)]
        self._speeds = [exact(0)] * (shells + 1)
        rho = _plain(density, quantity("1 kg m^-3"))
        cubes = [edge**3 for edge in self._edges]

        # All amounts are for one unit of solid angle, so that 4 pi is left out until the end.
        self._masses = [rho * (b - a) / 3 for a, b in _pairwise(cubes)]

        # The heat per kilogram of the still air, from its pressure, and the
        # extra heat per kilogram that the explosion puts into the innermost
        # shells.
        cold = _plain(pressure, quantity("1 Pa")) / (rho * self._extra)
        added = _plain(energy / (4 * pi), quantity("1 J")) / sum(self._masses[:hot])
        self._heats = [_middle(cold + added if i < hot else cold) for i in range(shells)]
        self._speed_unit = self._sound(max(self._heats)) / 2**80
        self._rooms = [1 / rho] * shells  # The volume of each kilogram.

        # The pressure of each shell, and the friction it feels, which is none
        # at the start.
        self._pushes = [self._extra * heat * rho for heat in self._heats]
        self._rubs = [exact(0)] * shells

        # Shells past `_far` are still at rest, so each step leaves them out.
        self._time, self._far = exact(0), hot + 3
        self._cold = _middle(cold)

    def _sound(self, heat):
        """The estimated speed of sound at this heat per kilogram."""
        return _middle(sqrt((1 + self._extra) * self._extra * heat)).value

    @property
    def time(self):
        """The time since the start."""
        return self._time * _SECOND

    @property
    def front(self):
        """The middle of the shell where the gas is being squeezed hardest."""
        # The friction is largest where the gas is squeezed fastest, which is at
        # the front.
        at = max(range(self._far), key=self._rubs.__getitem__)
        return ((self._edges[at] + self._edges[at + 1]) / 2) * _METRE

    @property
    def energy(self):
        """Heat and motion together, above that of the still air."""
        # Speeds are known at the edges, so a shell's energy of motion averages
        # the squared speeds of its two edges.
        heat = sum(m * (e - self._cold) for m, e in zip(self._masses, self._heats, strict=True))
        motion = sum(
            m * (a**2 + b**2) / 4
            for m, a, b in zip(self._masses, self._speeds, self._speeds[1:], strict=False)
        )
        return 4 * pi * (heat + motion) * quantity("1 J")

    def step(self):
        """Let every shell push its neighbours for a moment, and give way."""
        far, edges, speeds = self._far, self._edges, self._speeds

        # The step is short enough that sound, at sqrt(index (index - 1) heat),
        # or a shell closing in, cannot cross any shell in it.
        wait = min(
            (edges[i + 1] - edges[i])
            / (self._sound(self._heats[i]) + 4 * abs(speeds[i + 1] - speeds[i]))
            for i in range(far)
        )
        wait = _middle(wait * _PACE)  # No sound may cross a shell in one step.

        # Newton: each edge speeds up by the difference in pressure and friction
        # across it, times the area r^2, over the mass of half a shell on either
        # side.
        total = [p + q for p, q in zip(self._pushes[: far + 1], self._rubs, strict=False)]
        for i in range(1, far + 1):
            mass_ = (self._masses[i - 1] + self._masses[i]) / 2
            gained = wait * edges[i] ** 2 * (total[i - 1] - total[i]) / mass_
            # Round to the nearest grid point, losing at most half a speed unit.
            speeds[i] += round(gained / self._speed_unit) * self._speed_unit

        # Then every edge moves at its new speed, and each shell takes a new
        # volume per kilogram.
        for i in range(1, far + 1):
            edges[i] = _middle(edges[i] + wait * speeds[i])
        cubes = [edge**3 for edge in edges[: far + 2]]
        for i in range(far + 1):
            room = (cubes[i + 1] - cubes[i]) / (3 * self._masses[i])
            change, closing = room - self._rooms[i], speeds[i] - speeds[i + 1]

            # Friction acts only on a shell being squeezed, and grows as the
            # square of how fast.
            rub = _FRICTION * closing**2 / room if closing > 0 else exact(0)

            # The work done on the shell, with the pressure halfway between before and after.
            work = (self._pushes[i] / 2 + rub) * change

            # The new pressure is part of that halfway pressure, so solve for
            # the new heat.
            heat = (self._heats[i] - work) / (1 + self._extra * change / (2 * room))
            heat = _middle(heat)
            self._heats[i], self._rooms[i] = heat, room
            self._pushes[i], self._rubs[i] = self._extra * heat / room, _middle(rub)
        self._time = _middle(self._time + wait)

        # Once the outermost moving shell is squeezed or moves, the next one
        # joins in.
        if self._rubs[far] > 0 or speeds[far] > 0:
            self._far += 1
        if self._far + 2 > len(self._masses):
            raise ChemError("the front has reached the last shell; give the air more shells")

    def radii(self, times):
        """The radius of the front at each of these times, which must be in order."""
        found, before = [], (exact(0) * _SECOND, self.front)
        for time in times:
            while self.time < time:
                before = (self.time, self.front)
                self.step()

            # Step past each time, then read the radius between the steps on
            # either side of it.
            (early, small), (late, large) = before, (self.time, self.front)
            found.append(small + (large - small) * ((time - early) / (late - early)))
        return found


# An explosion of 70 TJ, in air about as dense as air near the ground.
_energy, _density = quantity("70 TJ"), quantity("1.25 kg m^-3")
_thin = quantity("100 Pa")  # Next to no pressure ahead, as in the formula of Taylor.

# The front is compared with the formula of Taylor at these moments.
_times = [quantity(f"{t} ms") for t in (1, 2, 4)]


def _too_far(width):
    """How much further than in the formula of Taylor the front is, on average over some times."""
    # Enough shells of this width to reach 80 m, with the explosion in the
    # innermost four.
    burst = Burst(_energy, _density, _thin, 4, width, round((80 * _METRE / width).value))
    shares = [
        # The energy goes as the fifth power of the radius.
        exp(log(_blast_waves.blast_energy(_density, radius, time) / _energy) / 5) - 1
        for radius, time in zip(burst.radii(_times), _times, strict=True)
    ]
    return sum(shares) / len(shares), burst


# How far ahead of Taylor's front the shells run, with shells of 1 m and of half
# a metre.
_coarse, _ = _too_far(quantity("1 m"))
_fine, _burst = _too_far(quantity("0.5 m"))


def _radius(energy, density, time):
    """Where the energy that `blast_waves` reads off a front is this one. It goes as radius^5."""
    one = quantity("1 m")
    return exp(log(energy / _blast_waves.blast_energy(density, one, time)) / 5) * one


def _push_shells(energy, density, time, outside):
    """Cut the air into shells of 1 m, heat the innermost, and let them push each other.

    The front must not get further than 90 m.
    """
    return Burst(energy, density, outside, 4, quantity("1 m"), 110).radii([time])[0]


def _still_strong(energy, density, time, outside):
    """The pressure behind the front is over 10 times the pressure `outside`, ahead of it."""
    # Taylor's formula needs a strong front: it takes the pressure ahead to be
    # nothing.
    radius = _radius(energy, density, time)
    return _blast_waves.front_pressure(density, radius, time) > 10 * outside


# The pressure of the air at sea level: one standard atmosphere.
_air_now = quantity("1 atm")


@reduction(
    of=_push_shells,
    when=_still_strong,
    # The full explosion early and late, one ten times weaker, and one in air
    # four times thinner.
    tried=[
        (_energy, _density, quantity("1 ms"), _air_now),
        (_energy, _density, quantity("4 ms"), _air_now),
        (_energy / 10, _density, quantity("4 ms"), _air_now),
        (_energy, _density / 4, quantity("2 ms"), _air_now),
    ],
    within=exact("0.03"),
)
def front_radius(energy, density, time, outside):
    """How far the front of an explosion has come, from the law of Taylor and Sedov.

    Most of the difference from the shells is their thickness, as two theorems below show.
    """
    return _radius(energy, density, time)


@theorem
def a_tired_front_is_refused():
    """After two seconds the front of this explosion is a loud bang, with air pushing back."""
    return not front_radius.applies(_energy, _density, quantity("2 s"), _air_now)


@theorem
def the_front_grows_as_taylor_said():
    """The shells know nothing of his formula, and come within 1.2% of it with half a metre each."""
    return 0 < _fine < exact("0.012")


@theorem
def thinner_shells_come_closer():
    """Half the thickness leaves half the gap, so endlessly thin ones would leave none."""
    # The gap shrinks by a factor between 0.4 and 0.6, and twice the fine gap is
    # the coarse one.
    return exact("0.4") < _fine / _coarse < exact("0.6") and abs(2 * _fine - _coarse) < exact(
        "0.004"
    )


@theorem
def the_energy_is_still_there():
    """It changes by less than 1% on the way, though nothing in the rules forces it to."""
    return abs(_burst.energy / _energy - 1) < exact("0.01")


@theorem
def still_air_stays_still():
    """With nothing added, no shell moves."""
    # Twelve shells of still air at one atmosphere, stepped twenty times.
    calm = Burst(quantity("0 J"), _density, quantity("1 atm"), 2, quantity("1 m"), 12)
    for _ in range(20):
        calm.step()
    return abs(calm.energy) < quantity("1e-9 J")


@theorem
def a_shell_follows_the_second_law_of_newton():
    """One step of a shell edge, against force = mass * acceleration, with the pressure of a gas."""
    burst = Burst(_energy, _density, quantity("1 atm"), 2, quantity("1 m"), 12)
    burst.step()

    # The pressure of the two hot shells of 1 m: (index - 1) times the energy
    # over their volume. Beside that, the one atmosphere ahead of them is too
    # small to count.
    hot = _energy / (4 * pi / 3 * quantity("8 m^3")) * exact("2/5")

    # The edge at 2 m carries half of the shell inside it and half of the one
    # outside, per unit of solid angle, and the force on it is the pressure
    # times its area, r^2 = 4 m^2.
    weighs = (quantity("8 m^3") - quantity("1 m^3")) + (quantity("27 m^3") - quantity("8 m^3"))
    moved = _density * weighs / 3 / 2
    gained = burst._speeds[2] * quantity("1 m/s") / burst.time
    force = hot * quantity("4 m^2")
    return abs(force / (moved * gained) - 1) < exact("1e-6") and _mechanics.newton_second(
        _middle(force), _middle(force) / gained, gained
    )
