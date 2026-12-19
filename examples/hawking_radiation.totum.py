"""Hawking radiation: from the entropy of a black hole to its temperature, its light, and its end.

In 1974 Hawking found that a black hole shines like a hot body, at a temperature of
hbar c^3 / (8 pi G M k) (Nature 248, 30), and in 1975 that its entropy is a quarter of the area of
its edge in Planck units, k c^3 A / (4 G hbar) (Commun. Math. Phys. 43, 199).
`black_holes_are_not_cold` shows from the laws of heat that a black hole must be warm and must
shine. This program shows what follows once the entropy is known, for every mass and every
value of the constants:

- the temperature is exactly what the first law of heat, dE = T dS, makes of that entropy;
- a smaller hole is hotter, so as it shines it heats up and shines faster;
- shining shrinks the edge, which Hawking's own area theorem of 1971 had ruled out for matter
  that obeys classical laws;
- shining as a black body as large as its edge, it is gone after 5120 pi G^2 M^3 / (hbar c^4).

What it does not show is the quarter in the entropy. Hawking found it from quantum fields near the
edge, which Totum does not have, so here it is taken from his paper. The light is also taken as
that of a black body, leaving out the kinds of particle and the edge's own pull on the light, which
change the life by a small factor. The constants, and pi, are unknowns above zero, so the proofs
hold for every value of them; the printed numbers use the measured constants of the library.
"""

_holes = use("rotating_black_holes")
_solar = use("stars").solar_mass
_year = quantity("365.25 day")

# The constants of nature and pi, which no proof below needs to know.
_G = unknown("G", "m^3 kg^-1 s^-2", above=0)
_hbar = unknown("hbar", "J s", above=0)
_c = unknown("c", "m/s", above=0)
_k = unknown("k", "J/K", above=0)
_pi = unknown("pi", above=3)


def _radius(mass_):
    """The radius of the edge, 2 G M / c^2."""
    return 2 * _G * mass_ / _c**2


def _area(mass_):
    """The area of the edge."""
    return 4 * _pi * _radius(mass_) ** 2


def _entropy(mass_):
    """Hawking's entropy: a quarter of the area, in units of the Planck area hbar G / c^3."""
    return _k * _area(mass_) * _c**3 / (4 * _hbar * _G)


def _temperature(mass_):
    """Hawking's temperature."""
    return _hbar * _c**3 / (8 * _pi * _G * mass_ * _k)


def _shining(mass_):
    """The power of a black body as large as the edge and as warm (Stefan and Boltzmann)."""
    stefan = _pi**2 * _k**4 / (60 * _hbar**3 * _c**2)
    return stefan * _area(mass_) * _temperature(mass_) ** 4


@theorem
def the_temperature_is_what_the_first_law_makes_of_the_entropy():
    """Adding energy dE = c^2 dM adds dE / T of entropy, for every mass: T dS = c^2 dM."""
    # The mass of the hole.
    mass_ = unknown("M", "kg", above=0)
    return show(change(_entropy(mass_), [(mass_, 1)]) * _temperature(mass_) == _c**2)


@theorem
def a_smaller_black_hole_is_hotter():
    """Of two holes, the lighter is the warmer, so a hole that shines grows hotter as it shrinks."""
    # The masses of the two holes.
    light, heavy = unknown("m", "kg", above=0), unknown("M", "kg", above=0)
    with given(light < heavy, example=[light == quantity("1 kg"), heavy == quantity("2 kg")]):
        return show(_temperature(light) > _temperature(heavy))


@theorem
def shining_shrinks_the_edge():
    """A hole that gives out any power L loses mass L / c^2 a second, and its edge shrinks."""
    # The mass of the hole, and the power it gives out.
    mass_, power = unknown("M", "kg", above=0), unknown("L", "W", above=0)
    return show(change(_area(mass_), [(mass_, -power / _c**2)]) < 0)


@theorem
def a_black_hole_shines_itself_away_in_a_time_that_grows_as_its_mass_cubed():
    """M^3 falls at a steady rate, so the hole is gone after 5120 pi G^2 M^3 / (hbar c^4)."""
    # The mass of the hole.
    mass_ = unknown("M", "kg", above=0)
    life = 5120 * _pi * _G**2 * mass_**3 / (_hbar * _c**4)
    falls = change(mass_**3, [(mass_, -_shining(mass_) / _c**2)])
    return show(falls * life == -(mass_**3)) and show(mass_ * _c**2 / (3 * _shining(mass_)) == life)


# Prints:
#
#     one sun: 61.7 billionths of a kelvin, gone after 2.1e+67 years
#     170 million tonnes: gone after 1.3e+10 years
@main
def watch_them_fade():
    """Print the temperature and the life of a hole of one sun, and the life of a small one."""
    warmth = _holes.temperature(_solar) / quantity("1 K")
    sun = _holes.life_left(_solar) / _year
    small = _holes.life_left(quantity("1.7e11 kg")) / _year
    print(f"one sun: {float(warmth.value * 10**9):.1f} billionths of a kelvin, ", end="")
    print(f"gone after {float(sun.value):.1e} years")
    print(f"170 million tonnes: gone after {float(small.value):.1e} years")
