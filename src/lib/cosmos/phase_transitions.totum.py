"""A change of phase in the early universe that happens by bubbles, and how fast they run.

When the universe cools past a first-order transition, the new phase appears as bubbles that grow
and collide. Two numbers decide what that leaves behind: how much energy the old phase was holding,
as a share of the energy already in the plasma, and how fast the bubble walls run. The first is the
strength, alpha; for a wall that runs as a detonation, the second follows from the first alone,
because a spherical detonation in the early universe must satisfy the Chapman-Jouguet condition,
which fixes the fluid behind the front to leave it at the speed of sound.

The third number usually quoted with these, the inverse duration beta/H, is the temperature
derivative of a bounce action and is only available by solving for the bounce in a given model, so
it is not here.
"""

from itertools import pairwise

_constants = use("constants")

_KKT = (
    "M. Kamionkowski, A. Kosowsky and M. S. Turner, Gravitational radiation from first-order phase "
    "transitions, Phys. Rev. D 49, 2837 (1994), arXiv:astro-ph/9310044, equation 13, following "
    "P. J. Steinhardt, Phys. Rev. D 25, 2074 (1982), doi:10.1103/PhysRevD.25.2074"
)
_ELISA = (
    "C. Caprini et al., Science with the space-based interferometer eLISA. II: Gravitational waves "
    "from cosmological phase transitions, J. Cosmol. Astropart. Phys. 2016(04), 001, "
    "doi:10.1088/1475-7516/2016/04/001"
)

_quantum = _constants.reduced_planck * _constants.speed_of_light

# The speed of sound in a bath of radiation, as a share of light's.
sound_share = sqrt(exact(1) / 3)


def radiation_density(temperature, species):
    """The energy in the plasma, g* pi^2 T^4/30, for a temperature written as an energy.

    `species` counts the relativistic ways of carrying energy, with a boson worth 1 and a fermion
    7/8: about 106.75 for the whole Standard Model, and 100 is the number the mission paper
    quotes its figures for.
    """
    return species * pi**2 / 30 * temperature**4 / _quantum**3


def strength(vacuum_density, temperature, species):
    """alpha: the energy the old phase was holding, over the energy in the plasma (eLISA II).

    Some of the literature uses the latent heat, Delta V - T Delta s/4, in place of the vacuum
    energy. The two meet for a strong, deeply supercooled transition, which is where this number
    matters, and differ otherwise.
    """
    return vacuum_density / radiation_density(temperature, species)


def _a_detonation(speed, strength_):
    """The strength is above zero, and the front runs between the speed of sound and light."""
    return strength_ > 0 and sound_share < speed < 1


@law(when=_a_detonation, source=_KKT)
def jouguet_front(speed, strength_):
    """A bubble wall that runs as a detonation runs at (1/sqrt(3) + sqrt(alpha^2 + 2 alpha/3))
    over (1 + alpha), and so is fixed by the strength alone.

    The condition behind it is Chapman-Jouguet: a spherical detonation in the early universe only
    has a solution if the fluid leaves the front at exactly the speed of sound, which takes one
    number out of the problem. A front slower than sound is refused, because that is a deflagration,
    which has a shock running ahead of it and is not fixed by the strength; so is a strength of
    zero, where there is no transition to drive anything.
    """
    return agrees(speed * (1 + strength_), sound_share + sqrt(strength_**2 + 2 * strength_ / 3))


def jouguet_speed(strength_):
    """That speed, for a given strength."""
    return (sound_share + sqrt(strength_**2 + 2 * strength_ / 3)) / (1 + strength_)


def fluid_speed_behind(strength_):
    """How fast the fluid moves just behind the front, in the rest frame of the bubble.

    (v - c_s)/(1 - v c_s) for the Jouguet speed v: the relativistic change of frame from the wall,
    where the fluid leaves at the speed of sound, to the universe.
    """
    front = jouguet_speed(strength_)
    return (front - sound_share) / (1 - front * sound_share)


@theorem
def a_stronger_change_drives_a_faster_front():
    """From a strength of 1/100 to one of 10 the front runs faster and faster, from just above the
    speed of sound to nearly the speed of light, and never outside those two.

    At a strength of 1 it runs at 0.934 of light, which is the middle of the curve the paper plots.
    """
    strengths = [exact(a) for a in ("1/100", "1/10", "1", "10")]
    speeds = [jouguet_speed(a) for a in strengths]
    rising = all(one < other for one, other in pairwise(speeds))
    return (
        rising
        and all(sound_share < speed < 1 for speed in speeds)
        and abs(speeds[2] - exact("0.934")) < exact("0.001")
        and all(jouguet_front(jouguet_speed(a), a) for a in strengths)
    )


@theorem
def a_weak_change_leaves_the_front_at_the_speed_of_sound():
    """As the strength falls the front slows to 1/sqrt(3) and the fluid behind it comes to rest: at
    a strength of a millionth the front sits 0.0008 above the speed of sound and the fluid behind it
    moves at 0.0012 of light.

    Both follow the square root of the strength, so a hundred times weaker a transition leaves a
    tenth of the fluid speed; that is checked between a millionth and a hundred-millionth. A strong
    transition is another matter: at a strength of 1 the fluid behind the front moves at 0.77 of
    light.
    """
    weak, weaker = exact("1e-6"), exact("1e-8")
    ratio = fluid_speed_behind(weak) / fluid_speed_behind(weaker)
    return (
        abs(jouguet_speed(weak) - sound_share) < exact("1e-3")
        and fluid_speed_behind(weak) < exact("2e-3")
        and abs(ratio - 10) < exact("1/10")
        and fluid_speed_behind(exact(1)) > exact("3/4")
    )


@theorem
def the_strength_of_the_missions_benchmark_runs_its_wall_at_nine_tenths_of_light():
    """The mission paper's benchmark transition has a strength of 1.46, which drives a Jouguet
    front at 0.951 of light.

    Its plasma is counted as 100 relativistic species, so at a temperature of 100 GeV a strength of
    1.46 means the old phase was holding 1.46 times the energy of the plasma, which is what makes
    such a transition loud.
    """
    benchmark = exact("1.46")
    held = benchmark * radiation_density(quantity("100 GeV"), 100)
    return (
        abs(jouguet_speed(benchmark) - exact("0.951")) < exact("0.001")
        and agrees(strength(held, quantity("100 GeV"), 100), benchmark)
        and jouguet_front(jouguet_speed(benchmark), benchmark)
    )


@theorem
def a_front_below_the_speed_of_sound_or_a_change_of_no_strength_is_refused():
    """A wall slower than sound is a deflagration, which drives a shock ahead of itself and is not
    fixed by the strength; a strength of zero is no transition at all.
    """
    return (
        jouguet_front.applies(jouguet_speed(exact(1)), exact(1))
        and not jouguet_front.applies(exact("1/2"), exact(1))
        and not jouguet_front.applies(jouguet_speed(exact(1)), exact(0))
    )
