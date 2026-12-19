"""How a star like the Sun gets its power, and why it grows brighter as it ages.

Four things hold at every layer of a star. The gas takes up room. Pressure carries the weight above.
Fusion adds power. And heat moves outwards, either as light that fights its way through the gas, or,
where light is too slow, with gas that boils up and sinks. Here all four are solved together, for
every layer at once. Only the mass and what the star is made of go in. How bright, hot, and large it
is comes out.

Then time passes. Each layer burns its hydrogen at the pace that its own heat sets. Four nuclei and
their electrons become one nucleus with two, so fewer particles are left to carry the weight. The
middle shrinks and heats up until they can, and burns faster. So the young Sun was fainter by 30%.

One number is taken from the Sun itself, as in all models of it: how hot the gas is that boils up to
its surface. It is set so that the Sun has its size today, with 60 layers. Its power hardly depends
on that. But the size of any star from 0.9 to 1.2 suns does, as that gas is taken to be the same in
all of them and at any age. So their sizes are no prediction. The new Sun comes out with 0.97 of its
radius today, and detailed models say 0.87 to 0.89.

The power of the Sun comes out 6% low. Part of that may be the opacity: its tables are for 2% of
atoms heavier than helium, and the Sun was born with 1.9% (Bahcall and others, 2001). Fewer of them
let more light through. Helium and the cut into layers matter as well.

Stars here burn hydrogen in their middle, and do not turn, lose gas, or have magnetic fields. The
gas has lost all of its electrons, and helium does not sink. Bounds do not say what the cut into
layers and steps leaves out. Twice as many layers move the power of the Sun by 2%. In heavier stars
they move the power by up to 1%, the radius by 2%, the hydrogen left in the middle by 4%, and the
size of the part that boils there by 5%. Against 722 layers, in a separate program outside of the
library, the last two are off by 5% and 6%.
"""

from dataclasses import dataclass
from fractions import Fraction
from itertools import pairwise

from totum.units import middle

_constants = use("constants")
_c, _gravity = _constants.speed_of_light, _constants.gravitational
_boltzmann, _dalton = _constants.boltzmann, _constants.dalton
_fusion = use("star_fusion")
_interiors = use("star_interiors")
_opacity = use("star_opacity")
_orbits = use("orbits")
_stars = use("stars")

# The Sun, and its mass.
_sun, _solar = _orbits.sun, _stars.solar_mass

# Found from how the Sun trembles, without a model of how bright it is.
_SERENELLI = "Serenelli and Basu, ApJ 719, 865 (2010), arXiv:1006.0244, eq. 11"

# The share of the Sun's mass that was helium at its birth. `metals` is the
# share in heavier atoms, and the rest was hydrogen.
helium_at_birth = measured("0.278(6)", _SERENELLI)
metals = _opacity.metals
hydrogen_at_birth = middle(1 - helium_at_birth - metals)
sun_age = quantity("4.57e9 yr")
"""How old the Sun is, from the oldest grains in meteorites (as Bahcall and others use it, 2001)."""

# Each layer is four plain numbers: the logarithms of its distance in radii of the Sun, its pressure
# in units of 10^16 Pa, and its heat in millions of kelvin, and the power from inside it in suns.
# Masses are in suns, and times in billions of years.
_PUSH, _HOT, _AGE = quantity("1e16 Pa"), quantity("1e6 K"), quantity("1e9 yr")

# Units of density, and the radiation constant a = 4 sigma / c.
_THIN = quantity("1 kg/m^3")
_light = 4 * _constants.stefan_boltzmann / _c

# What the four rules need in these units: how much room the gas takes, how hard
# its weight presses, how hard light presses, and how dense the gas is.
_ROOM = middle(_solar / (4 * pi * _sun.radius**3 * _THIN))
_WEIGHT = middle(_gravity * _solar**2 / (4 * pi * _sun.radius**4 * _PUSH))
_SHINE = middle(_light * _HOT**4 / 3 / _PUSH)
_GAS = middle(_PUSH * _dalton / (_boltzmann * _HOT) / _THIN)

# How steeply the heat must fall for light to carry the power out, for an
# opacity of 1 cm^2/g.
_STUCK = middle(
    3
    * quantity("1 cm^2/g")
    * _sun.brightness
    * _PUSH
    / (16 * pi * _light * _c * _gravity * _solar * _HOT**4)
)

# A height in radii of the Sun: k T over the weight of a dalton at its surface.
_LIFT = middle(_boltzmann * _HOT * _sun.radius / (_dalton * _gravity * _solar))

# The Sun's power per mass, and the energy that a mass of hydrogen gives by each
# way of burning, in these units.
_POWER = _sun.brightness / _solar
_KEPT = [middle(x() / _POWER / _AGE) for x in (_fusion.kept_by_protons, _fusion.kept_by_carbon)]

# ln 10, to turn natural logarithms into those of base 10.
_TEN = middle(log(exact(10)))

# Where light alone carries the heat through the skin of a star, ln T grows by 4/17 of ln P. That
# follows if the opacity goes as density / T^3.5, as it nearly does there (Kramers).
_CLEAR = exact("4/17")

# In gas that boils, T^2.5 / P stays the same. This is P / T^2.5 in the skin of the Sun, in the
# units above. It is the one number that was chosen, to give the Sun its size today.
boiling = exact("6.87e-5")


def _burning_table():
    """The logarithm of the power of both ways to burn, for 1 kg/m^3 of pure hydrogen.

    The help that electrons give is taken out, as it depends on the density. Between two rows, which
    are 4% apart in temperature, a straight line is good to one part in 1000.

    The rate of protons is known up to 27 million kelvin. Beyond that the last line goes on. Stars
    so hot get under a fiftieth of their power from protons, so an error there hardly counts.
    """
    rows = []

    # Rows from 3 million kelvin up, each 4% hotter than the last.
    for i in range(61):
        heat = middle(3 * exp(exact(i) / 25))
        gas = _THIN, heat * _HOT, exact(1)
        help_ = _help(1, heat, 1)
        carbon = _fusion.power_of_carbon(*gas, exact(1)) / _POWER

        # Up to row 55, about 27 million kelvin, the rate of protons is known.
        if i <= 55:
            protons = middle(log(_fusion.power_of_protons(*gas) / _POWER) - help_)
        else:
            protons = 2 * rows[-1][0] - rows[-2][0]

        # Electrons help by the product of the charges: 1 for two protons, and 7
        # for a proton and nitrogen.
        rows.append((protons, middle(log(carbon) - 7 * help_)))
    return rows


def _help(density, heat, hydrogen):
    """The logarithm of how much more often protons meet thanks to electrons (Salpeter)."""
    # The help grows as the root of the density, and falls as heat^(3/2).
    return _HELP * sqrt(density * (3 + hydrogen) / 4) / (heat * sqrt(heat))


# How much electrons help pure hydrogen at 1 kg/m^3 and a million kelvin.
_HELP = middle(log(_fusion.helped_by_electrons(_fusion.protons, _THIN, _HOT, exact(1))))

# The table is made once. Carbon burns with the helpers of the Sun's middle.
_BURNING = _burning_table()
_helpers = middle(_fusion.sun_middle.helpers)


def _burn(density, heat, hydrogen):
    """The power per mass of both ways to burn, and how each changes with ln density and ln heat."""
    if heat < 3 or hydrogen <= 0:
        return ((exact(0),) * 3,) * 2

    # Which row of the table, and how far past it.
    row = 25 * log(heat / 3)
    i = min(int(middle(row).value), 59)
    part = row - i
    help_ = _help(density, heat, hydrogen)
    found = []

    # For each way: how many pairs meet, and the product of their charges.
    for way, amount, charges in (
        (0, density * hydrogen**2, 1),
        (1, density * hydrogen * _helpers, 7),
    ):
        # A straight line between two rows, with the help of electrons added.
        low, high = _BURNING[i][way], _BURNING[i + 1][way]
        gained = charges * help_
        power = amount * exp(low + part * (high - low) + gained)

        # The power, and how it changes with ln density and with ln heat.
        found.append((power, 1 + gained / 2, 25 * (high - low) - 3 * gained / 2))
    return tuple(found)


def _layer(state, inside, hydrogen):
    """What one layer is like, and how its four numbers change with the mass inside it."""
    # Its distance, pressure, and heat, from their logarithms, and the power
    # from inside it.
    away, push, heat = (exp(x) for x in state[:3])
    power = state[3]

    # The shares of the pressure that light and gas give.
    fourth = heat**4
    light = _SHINE * fourth / push
    gas = 1 - light

    # The mean mass of a particle in daltons, and the density by the gas law.
    particle = 1 / (2 * hydrogen + exact("3/4") * (1 - hydrogen - metals) + metals / 2)
    density = push * gas * particle * _GAS / heat

    # How the logarithm of the density changes with those of pressure and heat.
    by_push, by_heat = 1 / gas, -1 - 4 * light / gas
    log_heat = state[2] / _TEN + 6

    # R in the opacity tables is in g/cm^3.
    log_ratio = log(density / 1000) / _TEN - 3 * (log_heat - 6)
    stops, with_heat, with_ratio = _opacity.read(log_heat, log_ratio, hydrogen)
    with_heat = with_heat - 3 * with_ratio

    # How fast each way burns here.
    protons, carbon = _burn(density, heat, hydrogen)

    # The first two rules: how far out the next mass reaches, and how much the
    # pressure falls under its weight.
    room = _ROOM / (away**3 * density)
    weight = -_WEIGHT * inside / (away**4 * push)

    # How steeply the heat must fall for light to carry all the power, and how steeply it can fall
    # before the gas boils, with light holding up its share (Kippenhahn and Weigert, 1990).
    wanted = _STUCK * exp(stops * _TEN) * power * push / (inside * fourth)

    # The steepest fall before gas boils: 2/5 for gas alone, and less where
    # light holds up a share.
    more = (1 - gas) * (4 + gas) / gas**2
    most = (1 + more) / (exact("5/2") + 4 * more)
    boils = wanted > most
    fall = most if boils else wanted

    # How each change depends on the four numbers, as Newton's way needs.
    by_layer = (
        (-3 * room, -by_push * room, -by_heat * room, 0),
        (-4 * weight, -weight, 0, 0),
        (
            -4 * fall * weight,
            (-1 if boils else with_ratio * by_push) * fall * weight,
            (0 if boils else with_heat + with_ratio * by_heat - 4) * fall * weight,
            0 if boils else fall * weight / power,
        ),
        (
            0,
            sum(way[0] * way[1] for way in (protons, carbon)) * by_push,
            sum(way[0] * (way[1] * by_heat + way[2]) for way in (protons, carbon)),
            0,
        ),
    )
    return thing(
        "layer",
        change=(room, weight, fall * weight, protons[0] + carbon[0]),
        by=by_layer,
        density=density,
        by_density=(by_push, by_heat),
        particle=particle,
        wanted=wanted,
        most=most,
        boils=boils,
        with_heat=with_heat,
        with_ratio=with_ratio,
        burned=protons[0] / _KEPT[0] + carbon[0] / _KEPT[1],
    )


def _centre(state, inside, layer):
    """Two rules for the first layer: it fills a ball, and its power is what that ball makes."""
    # Each rule is a row: how it changes with each of the four numbers, and
    # last, how far off it is now.
    power, by = layer.change[3], layer.by[3]
    push, heat = layer.by_density
    return [
        [1, push / 3, heat / 3, 0, -(state[0] - log(3 * _ROOM * inside / layer.density) / 3)],
        [0, -inside * by[1], -inside * by[2], 1, -(state[3] - inside * power)],
    ]


def _skin(state, star, layer):
    """Two rules for the last layer: it carries what lies above, and its heat fits the skin.

    That is the heat of the gas that boils up in the Sun, or else what light needs to get out.
    """
    # The last layer carries the weight of the gas above it.
    above = star.suns - star.inside[-1]
    push = log(_WEIGHT * star.suns * above) - 4 * state[0]
    rules = [[4, 1, 0, 0, -(state[1] - push)]]
    if star.boiling is None:
        # `wanted` is for the heat there is. The skin needs the one that makes it 4/17.
        heat = state[2] + (log(layer.wanted * star.suns**0 / _CLEAR) + push - state[1]) / 4
        ratio, with_heat = layer.with_ratio, layer.with_heat
        by_push, by_heat = layer.by_density
        with_heat = with_heat + ratio * by_heat
        rules.append(
            [1, -ratio * by_push / 4, 1 - with_heat / 4, -1 / state[3] / 4, heat - state[2]]
        )
    else:
        # In gas that boils, P / T^2.5 is the Sun's number `boiling`.
        heat = (push - log(star.boiling)) * exact("2/5")
        rules.append([exact("8/5"), 0, 1, 0, heat - state[2]])
    return rules


# Newton's way only needs a guess, so its equations are solved in whole numbers: each number x is
# held as the whole number nearest to x * 2^256, and each product and quotient is rounded to that.
# So each is off by at most 2^-256, about 1e-77. In the stars here, the numbers in those equations
# that are not zero are above 1e-30, so they keep more than 150 bits. Their middles, from `middle`,
# keep 80.
_BITS = 256
_HALF = 1 << (_BITS - 1)


def _whole(x):
    """The whole number nearest to x * 2^_BITS. Any bound on the error of x is left behind."""
    if isinstance(x, Quantity) and x.ball is not None:
        middle_, _, exponent = x.ball
        shift = exponent + _BITS
        if shift >= 0:
            return middle_ << shift
        return (middle_ + (1 << (-shift - 1))) >> -shift
    x = x.value if isinstance(x, Quantity) else x
    return _over(x.numerator, x.denominator)


def _times(a, b):
    """The product of two such whole numbers, as one."""
    return (a * b + _HALF) >> _BITS


def _over(a, b):
    """The quotient of two such whole numbers, as one."""
    return ((a << (_BITS + 1)) // b + 1) >> 1


def _wholes(rows):
    """Each number of some rows as such a whole number, and whether any of them was measured."""
    marked = any(isinstance(x, Quantity) and x.measured for row in rows for x in row)
    return [[_whole(x) for x in row] for row in rows], marked


def _cleared(rows, count):
    """Work the first `count` unknowns out of some equations, with the largest factor first.

    Gives the rows that say what each of them is, and the rows that are left. Bounds on the error
    are dropped, as they would grow from layer to layer until a division seems to be by zero. That
    does no harm: this only finds the next guess, and a guess is judged by whether its layers fit.
    """
    done = []

    # Each time the row with the largest factor goes first, and is taken out of
    # the others.
    for i in range(count):
        best = max(range(len(rows)), key=lambda k: abs(rows[k][i]))
        pivot = rows.pop(best)
        for row in rows:
            if row[i]:
                part = _over(row[i], pivot[i])
                for j in range(i + 1, len(row)):
                    # Where the pivot has a zero, nothing is taken away.
                    if pivot[j]:
                        row[j] -= _times(part, pivot[j])
        done.append(pivot)
    return done, rows


def _better(star):
    """One step of Newton's way to the star whose layers all fit (Henyey, 1959).

    Two neighbours must differ by what the four rules say for the mean of both.
    """
    layers, states = star.layers(), star.states

    # Each layer's changes, and how they depend on its four numbers, as whole numbers.
    changes, marked = _wholes([layer.change for layer in layers])
    by, measured_ = _wholes([x for layer in layers for x in layer.by])
    states_, measured = _wholes(states)
    marked = marked or measured_ or measured
    one = 1 << _BITS

    # The rules for the middle come first.
    rows, measured_ = _wholes(_centre(states[0], star.inside[0], layers[0]))
    marked = marked or measured_
    known = []
    for i in range(len(states) - 1):
        # Between neighbours, each number changes by half the mass between them
        # times the sum of its changes at both.
        half = _whole((star.inside[i + 1] - star.inside[i]) / 2)
        here, there = by[4 * i : 4 * i + 4], by[4 * i + 4 : 4 * i + 8]
        block = [[*row[:4], 0, 0, 0, 0, row[4]] for row in rows]
        for k in range(4):
            change = changes[i][k] + changes[i + 1][k]
            off = states_[i + 1][k] - states_[i][k] - _times(half, change)
            block.append(
                [-one * (k == j) - _times(half, here[k][j]) for j in range(4)]
                + [one * (k == j) - _times(half, there[k][j]) for j in range(4)]
                + [-off]
            )

        # Work out the four numbers of this layer, and pass the rest on.
        done, left = _cleared(block, 4)
        known.append(done)
        rows = [row[4:] for row in left]

    # The last layer also has the rules for the skin.
    skin, measured_ = _wholes(_skin(states[-1], star, layers[-1]))
    marked = marked or measured_
    last, _ = _cleared(rows + skin, 4)

    # Then go back inwards, and work out each correction from those after it.
    steps, after = [], []
    for done in [last, *reversed(known)]:
        found = [0] * 4
        for i in reversed(range(4)):
            row = done[i]
            rest = row[-1]
            for j in range(i + 1, 4):
                rest -= _times(row[j], found[j])
            for j, x in enumerate(after):
                rest -= _times(row[4 + j], x)
            found[i] = _over(rest, row[i])
        steps.append(found)
        after = found

    # Back to fractions. A step rests on a measurement if anything that went into it did.
    return [
        [Quantity(Fraction(x, one), measured=marked) for x in found] for found in reversed(steps)
    ]


def _short(number):
    """A plain number as a message shows it, with three digits."""
    return f"{float(number.value if isinstance(number, Quantity) else number):.3g}"


class _Unsettled(ChemError):
    """No star was found whose layers all fit, at least not from this guess."""


@dataclass(frozen=True, eq=False)
class _Star:
    """The layers of a star, as plain numbers.

    `gas` says how much hydrogen there is. Each layer has one or more pieces, from one mass inside
    to the next, as a mixed core may end within a layer. `hydrogen` is the mean of each layer.
    Nothing in a star can be changed, as new ones are kept and handed out again.
    """

    suns: object
    boiling: object
    inside: tuple
    gas: tuple
    states: tuple
    age: object

    def __post_init__(self):
        """Make each list a tuple, so nothing changes, and find the hydrogen."""
        gas = tuple(tuple(tuple(piece) for piece in pieces) for pieces in self.gas)
        for name, rows in (
            ("inside", tuple(self.inside)),
            ("gas", gas),
            ("states", tuple(tuple(state) for state in self.states)),
            ("hydrogen", tuple(_mean(pieces) for pieces in gas)),
        ):
            object.__setattr__(self, name, rows)

    def layers(self):
        """What each layer is like, from its four numbers.

        They are worked out once, as a star cannot change, and then kept with it. A layer that is
        the same as one of the star it was made from, with `after`, is taken from that star.
        """
        found = self.__dict__.get("_layers")
        if found is None:
            before = self.__dict__.get("_before")
            known = None if before is None else before.__dict__.get("_layers")
            found = tuple(
                known[i] if known is not None and _same_layer(before, self, i) else _layer(*x)
                for i, x in enumerate(zip(self.states, self.inside, self.hydrogen, strict=True))
            )
            # Once its layers are known, the star it was made from is no longer needed.
            object.__setattr__(self, "_layers", found)
            object.__setattr__(self, "_before", None)
        return found

    def after(self, before):
        """This star, which was made from `before`, and may take layers from it."""
        object.__setattr__(self, "_before", before)
        return self

    def in_the_tables(self):
        """This star, if the opacity of all of its gas is known."""
        for layer, state, inside, hydrogen in zip(
            self.layers(), self.states, self.inside, self.hydrogen, strict=True
        ):
            gas = layer.density * _THIN, exp(state[2]) * _HOT
            if not _opacity.covers(*gas, hydrogen):
                raise ChemError(
                    f"the opacity is not known where {_short(inside)} suns are inside, so this "
                    "star is out of reach"
                )
        return self

    def settled(self):
        """The same star once all its layers fit, to a part in 100,000."""
        for _ in range(40):
            # One step towards the star that fits. Its size counts the power as
            # a share of the whole.
            steps = _better(self)
            total = max(self.states[-1][3], exact("0.1"))
            size = max(
                max(abs(x) for step in steps for x in step[:3]),
                max(abs(step[3]) for step in steps) / total,
            )

            # Large steps overshoot, so they are cut to 0.3.
            part = min(exact(1), middle(exact("0.3") / size)) if size > 0 else exact(1)

            # Move every layer by that part of the step.
            states = [
                tuple(middle(x + part * dx) for x, dx in zip(state, step, strict=True))
                for state, step in zip(self.states, steps, strict=True)
            ]
            self = _Star(self.suns, self.boiling, self.inside, self.gas, states, self.age)
            if size < exact("1e-5"):
                return self
        raise _Unsettled("no star was found whose layers all hold each other up")


def _same_layer(one, other, i):
    """Whether layer i of two stars has the very same numbers, mass inside it, and gas."""
    a, b = one.hydrogen[i], other.hydrogen[i]
    return (
        all(x is y for x, y in zip(one.states[i], other.states[i], strict=True))
        and one.inside[i] is other.inside[i]
        and getattr(a, "measured", False) == getattr(b, "measured", False)
        and a == b
    )


def _masses(count):
    """The share of the mass inside each layer: thin layers in the middle, and in the skin."""
    # A third of the layers in the middle, a third between, and the rest in the
    # skin.
    third = count // 3
    rest = count - 2 * third

    def between(low, high, parts, i):
        """Point i of `parts`, spread evenly in the log from low to high."""
        return middle(exact(low) * exp(log(exact(high) / exact(low)) * i / parts))

    return (
        [between("0.0002", "0.12", third, i) for i in range(third)]
        + [exact("0.12") + exact("0.78") * i / third for i in range(third)]
        + [1 - between("0.1", "0.003", rest - 1, i) for i in range(rest)]
    )


def _first_guess(suns, shares):
    """A star of index 3 from `star_interiors`, with the size and power that such stars have."""
    shape = _interiors.ball(3)
    mass_, radius = suns * _solar, suns * _sun.radius

    # The layers of the ball, as shares of its mass and radius, and depth.
    known = [(exact(0), exact(0), exact(1))] + [
        (middle(packed * square * sqrt(square) / shape.mass), sqrt(square) / shape.radius, depth)
        for depth, square, packed in shape.layers
        if depth > exact("0.02")
    ]

    # The pressure and heat in its middle. Such stars give about suns^3.5 of the
    # Sun's power.
    push = _interiors.central_pressure(3, mass_, radius) / _PUSH
    particle = _interiors.particle_mass(hydrogen_at_birth, 1 - hydrogen_at_birth - metals)
    heat = _interiors.central_temperature(3, mass_, radius, particle) / _HOT
    power = suns**3 * sqrt(suns)
    states = []
    for share in shares:
        # The two layers of the ball that this share of the mass lies between.
        k = next((k for k in range(1, len(known)) if known[k][0] >= share), len(known) - 1)
        (low, near, warm), (high, far, cool) = known[k - 1], known[k]
        part = min(exact(1), (share - low) / (high - low))

        # Close to the middle the mass grows as the cube of the distance.
        away = far * exp(log(share / high) / 3) if k == 1 else near + part * (far - near)
        depth = warm + part * (cool - warm)

        # In a star of index 3 the pressure goes as depth^4 and the heat as
        # depth. The power grows until 0.3 of the mass is inside.
        states.append(
            tuple(
                middle(x)
                for x in (
                    log(away * suns),
                    log(push) + 4 * log(depth),
                    log(heat * depth),
                    power * min(exact(1), share * 10 / 3),
                )
            )
        )
    return states


# New stars that were built already, by mass, hydrogen, and number of layers.
_new = {}


def _number(name, given):
    """The number that was given, which may be written as text."""
    try:
        return given if isinstance(given, Quantity) else exact(given)
    except ChemError:
        raise ChemError(f"`{name}` must be a number, not {given!r}") from None


def new_star(suns, hydrogen=None, layers=60):
    """A star of this mass, in suns, that has just begun to burn. It is the same gas all through.

    From 0.9 to 1.2 suns its skin boils like that of the Sun, and from 1.5 to 6 suns light gets
    through it. In between it is neither, and the real ones depend on how fast gas can boil. Lighter
    ones boil deeper and cooler than the Sun, so its number does not fit them.
    """
    suns = exact(_number("suns", suns))
    hydrogen = _number("hydrogen", hydrogen_at_birth if hydrogen is None else hydrogen)
    if not (exact("0.9") <= suns <= exact("1.2") or exact("1.5") <= suns <= 6):
        raise ChemError(f"a star must have 0.9 to 1.2 suns, or 1.5 to 6, not {suns}")
    if not isinstance(layers, int) or layers not in range(30, 241):
        raise ChemError(f"a star can be cut into 30 to 240 layers, not {layers}")
    if not exact("0.6") <= hydrogen <= exact("0.75"):
        raise ChemError(f"a new star is 0.6 to 0.75 hydrogen, not {hydrogen}")
    key = suns, middle(hydrogen * exact(1)), layers
    if key not in _new:
        # A star like the Sun is found from the first guess.
        if suns <= exact("1.2"):
            shares = _masses(layers)
            first = _first_guess(suns, shares)
            inside = [share * suns for share in shares]
            star = _Star(suns, boiling, inside, _same(inside, hydrogen), first, exact(0)).settled()
        else:
            # A heavier star is grown from a lighter one, as a guess far off finds nothing.
            below = max(x for x in _RUNGS if x < suns)
            star = _grown(new_star(below, hydrogen, layers), suns)
        _new[key] = star.in_the_tables()
    return _new[key]


# The masses from which each heavier star is grown.
_RUNGS = [exact(x) for x in ("1.2", "1.5", "2", "2.7", "3.6", "4.8")]


def _grown(star, suns):
    """The same star with more mass, and a skin that light gets through.

    The search starts from how such stars usually compare.
    """
    more = suns / star.suns

    # A first guess from how such stars change with mass: the distance as M^0.7,
    # the pressure as M^-0.8, the heat as M^0.3, and the power as M^3.8.
    step = middle(log(more))
    states = [
        tuple(
            middle(x)
            for x in (
                away + exact("0.7") * step,
                push - exact("0.8") * step,
                heat + exact("0.3") * step,
                power * exp(exact("3.8") * step),
            )
        )
        for away, push, heat, power in star.states
    ]
    inside = [x * more for x in star.inside]
    return _Star(suns, None, inside, _same(inside, star.hydrogen[0]), states, star.age).settled()


def _core(star, layers):
    """How much mass boils in the middle of a star with these layers.

    It ends where light needs the heat to fall exactly as steeply as it can before gas boils. That
    is between two layers, on a straight line from one to the next. It is the gas of the core that
    has to boil there, so each layer is asked as if it held that gas. The gas further out has more
    hydrogen, which holds back more light, and would put the end too far out.
    """
    if not layers[0].boils:
        return exact(0)
    last = None
    for layer, state, inside, hydrogen in zip(
        layers, star.states, star.inside, star.hydrogen, strict=True
    ):
        # Each layer is asked as if it held the gas of the core.
        if hydrogen != star.hydrogen[0]:
            layer = _layer(state, inside, star.hydrogen[0])

        # How much steeper light needs the heat to fall than gas allows. Above
        # 1, the gas boils.
        ratio = middle(layer.wanted / layer.most)
        if not layer.boils:
            # The core ends on a straight line from the last layer that boils.
            low, below = last
            return middle(below + (low - 1) / (low - ratio) * (inside - below))
        last = ratio, inside
    return star.inside[-1]


def _same(inside, hydrogen):
    """The gas of a star that is the same all through. A layer reaches halfway to the next ones."""
    edges = [exact(0), *(middle((a + b) / 2) for a, b in pairwise(inside)), inside[-1]]
    return [[(low, high, middle(hydrogen * exact(1)))] for low, high in pairwise(edges)]


def _mean(pieces):
    """The mean amount of hydrogen in some pieces of gas."""
    if len(pieces) == 1:
        return pieces[0][2]
    amount = sum((high - low) * x for low, high, x in pieces)
    return middle(amount / sum(high - low for low, high, _ in pieces))


def _stirred(gas, core):
    """The gas of each layer once the core is mixed.

    A piece is cut where the core ends. So the core may end anywhere, nothing is lost, and gas that
    the core leaves behind stays as it was.
    """
    if not core > 0:
        return gas

    # The mean hydrogen of the gas inside the core.
    mean = _mean([(a, min(b, core), x) for pieces in gas for a, b, x in pieces if a < core])
    after = []

    # Each layer: its part inside the core is mixed, and the rest stays.
    for pieces in gas:
        low, high = pieces[0][0], pieces[-1][1]
        mixed = [(low, min(high, core), mean)] if low < core else []
        after.append(mixed + [(max(a, core), b, x) for a, b, x in pieces if b > core])
    return after


def older(star, time, careful="0.06"):
    """The same star after it has burned for this long.

    No step burns more than about the share `careful` of any layer, counted in hydrogen. Each one
    uses the mean of how fast each layer burns at its start and at its end. The star has to have
    hydrogen left in its middle. Heat from its slow shrinking is left out, as fusion gives far more
    in all that time.

    With steps a quarter as long, the power and radius move by 0.1%, and the hydrogen left in the
    middle by 0.5%, as long as there is plenty. The cut into layers matters more, as the top of this
    program says.
    """
    if not isinstance(time, Quantity):
        raise ChemError(f"the time must be a quantity such as 1e9 yr, not {time!r}")
    if not time > 0 * time:
        raise ChemError(f"a star only gets older, so the time must be above zero, not {time}")
    careful = exact(_number("careful", careful))
    if not exact("0.01") <= careful <= exact("0.1"):
        raise ChemError(f"`careful` is a share from 0.01 to 0.1, not {careful}")

    # The time, in billions of years.
    ahead = middle(time / _AGE)
    while ahead > 0:
        # How fast each piece of each layer burns now, once the core is mixed.
        before = star.layers()
        burned = [
            [(low, high, layer.burned) for low, high, _ in pieces]
            for pieces, layer in zip(star.gas, before, strict=True)
        ]
        core = _core(star, before)
        burned = _stirred(burned, core)
        fastest = max(middle(x) for pieces in burned for *_, x in pieces)

        # Whole parts of what is left, so that the last one is not a sliver.
        steps = (ahead * fastest / careful).value
        parts = max(1, -((-steps.numerator) // steps.denominator))
        part = middle(ahead / parts)

        # A step that fails is halved, until it is too small to make sense.
        while (after := _burned(star, before, core, part)) is None:
            part, parts = middle(part / 2), 2 * parts
            if part * fastest < exact("0.001"):
                if min(star.hydrogen) < exact("0.03"):
                    raise ChemError(
                        "the hydrogen in the middle of the star runs out, and it becomes a giant. "
                        "Follow it for less time."
                    )
                raise ChemError(
                    f"no star was found that follows the one {_short(star.age)} billion years "
                    "old, so try another number of layers"
                )
        star = after.in_the_tables()
        ahead = middle(ahead - part) if parts > 1 else 0
    return star


def _burned(star, before, core, part):
    """One step in time, of `part` billion years. `before` are the layers as they are now.

    In the first half the star burns and mixes as it does now, and in the second as it will at the
    end. So gas that a shrinking core leaves behind has been mixed for half of the step. The end
    is not known at first, so it is worked out again until the hydrogen stays the same. If it does
    not, if its layers cannot be made to fit, or if under 0.02 of hydrogen is left somewhere, the
    step was too long and gives nothing.
    """

    def half(gas, layers, core):
        """The gas after half a step of burning, with its core mixed."""
        left = [
            [(low, high, middle(x - part / 2 * layer.burned)) for low, high, x in pieces]
            for pieces, layer in zip(gas, layers, strict=True)
        ]
        return _stirred(left, core)

    def at_the_end(layers, core, guess):
        """The star at the end of the step: gas from these layers, and the states of `guess`."""
        gas, age = half(first, layers, core), middle(star.age + part)
        return _Star(star.suns, star.boiling, star.inside, gas, guess.states, age).after(guess)

    # The first half burns as the star is now.
    first = half(star.gas, before, core)

    # Then the end is guessed, and worked out again until its hydrogen stays.
    now = at_the_end(before, core, star)
    for _ in range(12):
        if not all(x > exact("0.02") for x in now.hydrogen):
            return None
        try:
            now = now.settled()
        except _Unsettled:
            return None
        layers = now.layers()
        again = at_the_end(layers, _core(now, layers), now)

        # It stays once no layer's hydrogen moves by more than 1e-5.
        gaps = (abs(x - y) for x, y in zip(now.hydrogen, again.hydrogen, strict=True))
        if max(gaps) < exact("1e-5"):
            return now
        now = again
    return None


def look(star):
    """What a star is like: its power, its size, the heat on its face, and how it is inside.

    `stirred_from` is how far out the boiling skin starts, as a share of the radius, or 1 if there
    is none. `stirred_core` is the share of the mass that boils in the middle.
    All are middle values without a bound. The program says what the largest doubts are.
    """
    layers = star.layers()

    # The last layer: its distance, heat, and power.
    away, _, heat, power = star.states[-1]

    # Above the last layer the heat falls evenly with height, if pulled on by all of the mass.
    falls = exact("5/2") if layers[-1].boils else 1 / _CLEAR
    radius = middle(
        1 / (1 / exp(away) - falls * _LIFT * exp(heat) / layers[-1].particle / star.suns)
    )

    # The heat at the surface, as a blackbody: sigma T^4 is the power per area.
    glow = power * _sun.brightness / (4 * pi * (radius * _sun.radius) ** 2)

    # The skin boils from `edge` out, as a share of the radius.
    edge = exact(1)
    if layers[-1].boils:
        i = max(i for i, layer in enumerate(layers) if not layer.boils)

        # It boils from where light would need the heat to fall by 2/5 of the pressure.
        part = (exact("2/5") - layers[i].wanted) / (layers[i + 1].wanted - layers[i].wanted)
        low, high = star.states[i][0], star.states[i + 1][0]
        edge = middle(exp(low + part * (high - low)) / radius)
    return thing(
        "star",
        power=power,
        radius=radius,
        surface=middle(sqrt(sqrt(glow / _constants.stefan_boltzmann))),
        middle_heat=middle(exp(star.states[0][2])) * _HOT,
        middle_density=middle(layers[0].density) * _THIN,
        hydrogen_left=star.hydrogen[0],
        stirred_from=edge,
        stirred_core=middle(_core(star, layers) / star.suns * exact(1)),
        age=star.age * _AGE,
    )


# The Sun new and today, a billion years on, and new stars of 1.5 to 6 suns.
_young = new_star(1)
_today = older(_young, sun_age)
_sun_young, _sun_today = look(_young), look(_today)
_later = look(older(_today, quantity("1e9 yr")))
_heavy = [(x, look(new_star(x))) for x in (*_RUNGS[1:], exact(6))]


def _new_like(suns, of):
    """The power or radius of a new star of 1.5 to 6 suns, on straight lines between logarithms."""
    # The two masses that it lies between, and a straight line in the logs.
    k = next(k for k in range(1, len(_heavy)) if suns <= _heavy[k][0])
    (light, small), (heavy, large) = _heavy[k - 1], _heavy[k]
    part = log(suns / light) / log(heavy / light)
    low, high = getattr(small, of), getattr(large, of)
    return middle(low * exp(part * log(high / low)))


@theorem
def a_star_like_the_sun_shines_like_the_sun():
    """It gives 0.94 times the power of the Sun at its age, and has 15.1 million kelvin inside.

    Detailed models have 15.7 million (Bahcall and others, 2001), and one rule for all layers gave
    12.0 million and half the power (`star_fusion`). The power rests on how much helium there was.
    One error of that, 0.006, moves it by 6%. Twice as many layers give 0.95.
    """
    # The heat in the middle, over that of the detailed model.
    heat = _sun_today.middle_heat / _fusion.sun_middle.temperature
    return abs(_sun_today.power - 1) < exact("0.1") and exact("0.95") < heat < exact("1.05")


@theorem
def its_size_was_chosen():
    """This is no test. The gas that boils up in its skin was given the heat that makes it fit."""
    return abs(_sun_today.radius - 1) < exact("0.005")


@theorem
def the_young_sun_was_fainter_by_three_tenths():
    """It gave 0.716 of its power today. Models with far more detail give 0.70 (Schroeder and Smith,
    2008) and 0.677 (Bahcall and others, 2001).

    Yet there was liquid water on the young Earth. What kept it warm is still argued about.
    """
    return abs(_sun_young.power / _sun_today.power - exact("0.70")) < exact("0.02")


@theorem
def the_new_sun_was_smaller_than_this_says():
    """It has 0.97 of its radius today here, and 0.869 in a detailed model (Bahcall, 2001).

    Schroeder and Smith have 0.89. The gas that boils up is taken to be as hot for its pressure as
    it is in the Sun now, and that changes as a star ages. So this cannot say how a star like the
    Sun grows.
    """
    grown = _sun_young.radius / _sun_today.radius
    return exact("0.08") < grown - exact("0.869") < exact("0.12")


@theorem
def in_a_billion_years_the_sun_will_be_a_tenth_brighter():
    """The same paper gives 10%. The Earth will not stand this, long before the Sun dies."""
    return abs(_later.power / _sun_today.power - exact("1.10")) < exact("0.02")


@theorem
def a_star_brightens_because_its_middle_runs_out_of_particles():
    """The middle of the Sun burned two fifths of its hydrogen, and is denser and hotter for it."""
    return (
        exact("0.35") < _sun_today.hydrogen_left < exact("0.45")
        and _sun_today.middle_density > exact("1.5") * _sun_young.middle_density
        and _sun_today.middle_heat > exact("1.1") * _sun_young.middle_heat
    )


@theorem
def what_burned_is_what_shone():
    """The hydrogen that is gone, times what each kilogram gives, is all the light since its birth.

    The light is added up from stars at five ages, and three of them are not where the steps were.
    Protons do nearly all of it, so the rate for carbon is left out, and that costs under 1%.
    """
    # The hydrogen gone from each layer, added up over the mass by trapezoids.
    inside = _today.inside
    gone = [a - b for a, b in zip(_young.hydrogen, _today.hydrogen, strict=True)]
    lost = gone[0] * inside[0] + sum(
        (a + b) / 2 * (high - low)
        for (a, b), (low, high) in zip(pairwise(gone), pairwise(inside), strict=True)
    )

    # The power at five ages, a quarter of the Sun's age apart.
    star, powers = _young, [_young.states[-1][3]]
    for _ in range(4):
        star = older(star, sun_age / 4)
        powers.append(star.states[-1][3])

    # Simpson's rule adds up the power over the age.
    ends, odd, even = powers[0] + powers[4], powers[1] + powers[3], powers[2]
    shone = (ends + 4 * odd + 2 * even) / 12 * _today.age

    # The energy that the burned hydrogen kept in the star, over the light.
    return abs(lost * _KEPT[0] / shone - 1) < exact("0.01")


@theorem
def a_mixed_core_loses_no_hydrogen():
    """In 2 suns the middle boils, and the part that does shrinks. What is gone still burned there.

    Each layer stands for the mass up to halfway to its neighbours. The pace is added up from stars
    at three ages.
    """
    # A star of 2 suns, new and after 100 and 200 million years.
    ages = [new_star(2)]
    for _ in range(2):
        ages.append(older(ages[-1], quantity("1e8 yr")))

    # The mass of each layer.
    thick = [pieces[-1][1] - pieces[0][0] for pieces in ages[0].gas]

    def whole(amounts):
        """The total over the star of an amount per mass in each layer."""
        return sum(mass_ * x for mass_, x in zip(thick, amounts, strict=True))

    # The pace of burning at three ages, added up by Simpson's rule.
    pace = [whole([layer.burned for layer in star.layers()]) for star in ages]
    burned = (pace[0] + 4 * pace[1] + pace[2]) / 6 * ages[-1].age

    # The hydrogen that is gone, and the core at the start and at the end.
    gone = whole(ages[0].hydrogen) - whole(ages[-1].hydrogen)
    cores = [look(star).stirred_core for star in (ages[0], ages[-1])]
    return abs(gone / burned - 1) < exact("0.002") and cores[1] < cores[0]


@theorem
def the_sun_boils_in_its_outer_quarter():
    """It starts at 0.733 of the radius. Its trembling says 0.713(1) (Basu and Antia, 2008).

    So it is close, and wrong by far more than the error. Helium that sinks over time is left out.
    """
    seen = measured("0.713(1)", "Basu and Antia, Phys. Rep. 457, 217 (2008), arXiv:0711.4590")

    # A measured bound is three standard errors, and this is out by more.
    off = _sun_today.stirred_from - middle(seen)
    return seen.error < off < exact("0.03")


@theorem
def heavy_stars_boil_in_the_middle_and_the_sun_does_not():
    """Carbon burns in so small a space there that light cannot carry the heat out of it.

    So they mix fresh hydrogen into their middle, and the Sun never does.
    """
    # The share of the mass that boils in the middle, from 1.5 to 6 suns.
    cores = [star.stirred_core for _, star in _heavy]
    return _sun_young.stirred_core == 0 == _sun_today.stirred_core and (
        0 < cores[0] < cores[2] < cores[-1] < exact("0.3")
    )


@theorem
def a_star_of_six_suns_burns_over_200_times_faster():
    """That is for each kilogram, so it is gone while the Sun has hardly begun."""
    # The heaviest new star, and its power per sun of mass.
    suns, star = _heavy[-1]
    return star.power / suns > 200 * _sun_young.power


# Pairs of stars that cross in front of each other give their mass and size with no model. These are
# all the stars of table 2 from 1.5 to 6 suns whose radius is within a tenth of that of a new star
# here, so they are young. Each has its mass and radius in those of the Sun, and log10 of its power.
_TORRES = "Torres, Andersen, and Gimenez, A&A Rev. 18, 67 (2010), arXiv:0908.2624, table 2"
_YOUNG_STARS = {
    "DI Her A": ("5.17", "2.681", "2.732(83)"),
    "AG Per B": ("4.89", "2.605", "2.747(83)"),
    "DI Her B": ("4.524", "2.478", "2.457(82)"),
    "GG Lup A": ("4.106", "2.380", "2.382(54)"),
    "GG Lup B": ("2.504", "1.726", "1.593(95)"),
    "EK Cep A": ("2.025", "1.580", "1.167(39)"),
    "V392 Car B": ("1.855", "1.600", "1.105(42)"),
    "IQ Per B": ("1.730", "1.499", "0.851(33)"),
    "PV Pup B": ("1.550", "1.499", "0.668(76)"),
    "EY Cep A": ("1.520", "1.463", "0.686(37)"),
    "TZ Men B": ("1.5001", "1.433", "0.695(73)"),
}


@theorem
def eleven_young_stars_shine_as_brightly_as_they_should():
    """From 1.5 to 5.2 suns their power grows a hundredfold. All eleven agree within three errors.

    Ten do within two. The last, IQ Persei B, is fainter than it should be by 19%, or 2.8 errors.
    The mix of gas in them is not known, and here they all have that of the Sun. They were chosen
    for having about the radius of a new star here, which makes the test of their power easier.
    """
    # For each star: its radius over that of a new star here, and how far its
    # power is off, in bounds of the measurement.
    found = []
    for suns, radius, power in _YOUNG_STARS.values():
        size = exact(radius) / _new_like(exact(suns), "radius")
        seen = measured(power, _TORRES)
        off = abs(log(_new_like(exact(suns), "power")) / _TEN - middle(seen))
        found.append((size, off / seen.error))

    # A bound is three standard errors. All are within it, and ten within two
    # thirds of it.
    return all(abs(size - 1) < exact("0.1") and off < 1 for size, off in found) and (
        sum(1 for _, off in found if off < exact("2/3")) == 10
    )


@theorem
def finer_layers_change_a_new_star_by_under_two_percent():
    """With 120 layers instead of 60, its power, radius, and heat in the middle."""
    fine = look(new_star(1, layers=120))
    return all(
        abs(getattr(fine, of) / getattr(_sun_young, of) - 1) < exact("0.02")
        for of in ("power", "radius", "middle_heat")
    )


@theorem
def a_star_between_two_kinds_of_skin_is_refused():
    """At 1.3 suns neither rule for the skin is right."""
    try:
        new_star(exact("1.3"))
    except ChemError:
        return True
    return False
