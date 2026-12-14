"""Gas that pushes gas, followed shell by shell: an explosion, worked out from nothing but Newton.

The air around an explosion is cut into thin round shells. Each has a mass, a place, a speed, and
heat. A shell with more pressure behind it than ahead speeds up, and one that is squeezed gets
hotter by the work done on it. That is all the rules there are. A front forms by itself.

At the front the gas changes within a few molecules' flight, far less than a shell. Von Neumann and
Richtmyer (J. Appl. Phys. 21, 232, 1950) showed what to do: give shells that run into each other
some friction. It turns motion into heat as a real front does, spread over a few shells.

This is a simulation, so its numbers are estimates. They are kept to 28 digits, and the error comes
from the width of the shells: 2% of the radius for shells of 1 m around an explosion of 70 TJ. It
leaves out light, and takes the two heat capacities of air to have a fixed ratio, which very hot
air does not.
"""

from decimal import Decimal as _Decimal
from itertools import pairwise as _pairwise

from totum import *

_blast_waves = use("blast_waves")
_mechanics = use("mechanics")
_simulation = use("simulation")

_METRE, _SECOND = quantity("1 m"), quantity("1 s")
_AIR = exact("7/5")
_FRICTION = _Decimal(2)
_PACE = _Decimal(1) / 4


def _plain(x, unit):
    """A quantity as a plain number of some unit, to 28 digits."""
    value = _simulation.middle(x / unit).value
    return _Decimal(value.numerator) / value.denominator


class Burst:
    """A ball of hot gas in still air, and what becomes of it."""

    def __init__(self, energy, density, pressure, hot, width, shells, index=_AIR):
        """Put `energy` into the innermost `hot` shells. All shells start out equally thick."""
        self._extra = _Decimal(index.numerator) / index.denominator - 1
        self._edges = [_plain(width, _METRE) * i for i in range(shells + 1)]
        self._speeds = [_Decimal(0)] * (shells + 1)
        rho = _plain(density, quantity("1 kg m^-3"))
        cubes = [edge**3 for edge in self._edges]
        # All amounts are for one unit of solid angle, so that 4 pi is left out until the end.
        self._masses = [rho * (b - a) / 3 for a, b in _pairwise(cubes)]
        cold = _plain(pressure, quantity("1 Pa")) / (rho * self._extra)
        added = _plain(energy / (4 * pi), quantity("1 J")) / sum(self._masses[:hot])
        self._heats = [cold + added if i < hot else cold for i in range(shells)]
        self._rooms = [1 / rho] * shells  # The volume of each kilogram.
        self._pushes = [self._extra * heat * rho for heat in self._heats]
        self._rubs = [_Decimal(0)] * shells
        self._time, self._far = _Decimal(0), hot + 3
        self._cold = cold

    @property
    def time(self):
        """The time since the start."""
        return exact(str(self._time)) * _SECOND

    @property
    def front(self):
        """The middle of the shell where the gas is being squeezed hardest."""
        at = max(range(self._far), key=self._rubs.__getitem__)
        return exact(str((self._edges[at] + self._edges[at + 1]) / 2)) * _METRE

    @property
    def energy(self):
        """Heat and motion together, above that of the still air."""
        heat = sum(m * (e - self._cold) for m, e in zip(self._masses, self._heats, strict=True))
        motion = sum(
            m * (a**2 + b**2) / 4
            for m, a, b in zip(self._masses, self._speeds, self._speeds[1:], strict=False)
        )
        return 4 * pi * exact(str(heat + motion)) * quantity("1 J")

    def step(self):
        """Let every shell push its neighbours for a moment, and give way."""
        far, edges, speeds = self._far, self._edges, self._speeds
        wait = min(
            (edges[i + 1] - edges[i])
            / (
                ((1 + self._extra) * self._extra * self._heats[i]).sqrt()
                + 4 * abs(speeds[i + 1] - speeds[i])
            )
            for i in range(far)
        )
        wait *= _PACE  # No sound may cross a shell in one step.
        total = [p + q for p, q in zip(self._pushes[: far + 1], self._rubs, strict=False)]
        for i in range(1, far + 1):
            mass_ = (self._masses[i - 1] + self._masses[i]) / 2
            speeds[i] -= wait * edges[i] ** 2 * (total[i] - total[i - 1]) / mass_
        for i in range(1, far + 1):
            edges[i] += wait * speeds[i]
        cubes = [edge**3 for edge in edges[: far + 2]]
        for i in range(far + 1):
            room = (cubes[i + 1] - cubes[i]) / (3 * self._masses[i])
            change, closing = room - self._rooms[i], speeds[i] - speeds[i + 1]
            rub = _FRICTION * closing**2 / room if closing > 0 else _Decimal(0)
            # The work done on the shell, with the pressure halfway between before and after.
            work = (self._pushes[i] / 2 + rub) * change
            heat = (self._heats[i] - work) / (1 + self._extra * change / (2 * room))
            self._heats[i], self._rooms[i] = heat, room
            self._pushes[i], self._rubs[i] = self._extra * heat / room, rub
        self._time += wait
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
            (early, small), (late, large) = before, (self.time, self.front)
            found.append(small + (large - small) * ((time - early) / (late - early)))
        return found


_energy, _density = quantity("70 TJ"), quantity("1.25 kg m^-3")
_thin = quantity("100 Pa")  # Next to no pressure ahead, as in the formula of Taylor.
_times = [quantity(f"{t} ms") for t in (1, 2, 4)]


def _too_far(width):
    """How much further than in the formula of Taylor the front is, on average over some times."""
    burst = Burst(_energy, _density, _thin, 4, width, round((80 * _METRE / width).value))
    shares = [
        # The energy goes as the fifth power of the radius.
        exp(log(_blast_waves.blast_energy(_density, radius, time) / _energy) / 5) - 1
        for radius, time in zip(burst.radii(_times), _times, strict=True)
    ]
    return sum(shares) / len(shares), burst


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
    radius = _radius(energy, density, time)
    return _blast_waves.front_pressure(density, radius, time) > 10 * outside


_air_now = quantity("1 atm")


@reduction(
    of=_push_shells,
    when=_still_strong,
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
    calm = Burst(quantity("0 J"), _density, quantity("1 atm"), 2, quantity("1 m"), 12)
    for _ in range(20):
        calm.step()
    return abs(calm.energy) < quantity("1e-9 J")


@theorem
def a_shell_follows_the_second_law_of_newton():
    """One step of a shell edge, against force = mass * acceleration, with the pressure of a gas."""
    burst = Burst(_energy, _density, quantity("1 atm"), 2, quantity("1 m"), 12)
    burst.step()
    hot = _energy / (4 * pi / 3 * quantity("8 m^3")) * exact("2/5")
    weighs = (quantity("8 m^3") - quantity("1 m^3")) + (quantity("27 m^3") - quantity("8 m^3"))
    moved = _density * weighs / 3 / 2
    gained = exact(str(burst._speeds[2])) * quantity("1 m/s") / burst.time
    force = hot * quantity("4 m^2")
    return abs(force / (moved * gained) - 1) < exact("1e-6") and _mechanics.newton_second(
        _simulation.middle(force), _simulation.middle(force) / gained, gained
    )
