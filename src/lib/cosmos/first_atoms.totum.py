"""When the first atoms formed, and why it took them so long.

Hydrogen is torn apart by 13.6 eV, and yet the gas had to cool to 0.26 eV before it held together
and let its light go. `oldest_light` finds half of the reason: there were over a billion photons for
each atom, so a few hot ones were enough. But it takes every moment to be in balance, and so gets
the light out 18% too early.

The other half is that atoms could not form fast enough (Peebles, 1968). An electron that falls
straight to the bottom sends out light that tears the next atom apart. If it stops at the second
level first, the light of its last jump lifts the next atom, and nothing is won. Only two slow ways
are left: light that loses its pitch as space grows, and a rare jump that gives off two photons at
once. Here the share of free electrons is followed as the universe cools, with those two ways out.

Only the first two levels and the free electrons are told apart. The higher levels are taken to be
in balance with the second, and the gas to be as warm as the light. Helium is left out, as it had
caught all of its electrons before.
"""

from itertools import pairwise

from totum.numbers.units import middle

_constants = use("constants")
_c, _h = _constants.speed_of_light, _constants.planck
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_oldest = use("oldest_light")
_electron = use("particles").electron
_qed = use("quantum_electrodynamics")
_statistical = use("statistical_mechanics")

# The paper that lists the rates below, and units of time and volume.
_SEAGER = "Seager, Sasselov, and Scott, ApJ 523, L1 (1999), arXiv:astro-ph/9909275"
_SECOND, _CUBE = quantity("1 s"), quantity("1 m^3")

# How often an atom in the second level falls by giving off two photons at once (Goldman, 1989), and
# a fit to how often a proton catches an electron in any level but the first, worked out from
# quantum mechanics (Hummer, 1994; Pequignot and others, 1991). Both are as that paper lists them.
two_photons = exact("8.22458") / _SECOND
_CATCH = [exact(x) for x in ("4.309", "0.6166", "0.6703", "0.5300")]

# Hydrogen-1: what frees it from the first level and from the second, the jump
# between them, and the wavelength of the light of that jump.
_atom = _isotopes.isotope(H, 1)
_loose = middle(-_hydrogen.energy(1, _atom))
_second = middle(-_hydrogen.energy(2, _atom))
_jump = _loose - _second
_wave = middle(_h * _c / _jump)

# The heat of the glow today.
_warm = middle(_oldest.temperature_today)


def catch_rate(temperature):
    """How often an electron is caught in any level but the first, per proton and per electron."""
    # A fit in the logarithm of the heat over 10,000 K, with the numbers above.
    high, power, width, other = _CATCH
    warmth = log(temperature / quantity("10000 K"))
    return (exact("1e-19") * high * exp(-power * warmth) / (1 + width * exp(other * warmth))) * (
        _CUBE / _SECOND
    )


def _balance(redshift, faster):
    """Everything about the gas at a redshift that does not depend on how much of it is free."""
    # The heat of the light then, and hydrogen atoms per volume.
    temperature = _warm * (1 + redshift)
    atoms = _oldest.hydrogen_atoms(redshift)
    catches = catch_rate(temperature) * faster

    # Light tears atoms out of the second level as often as it must for a balance.
    torn = catches * _statistical.parted(_electron.mass, _second, temperature)

    # How many atoms are in the second level, for each in the first.
    lifted = _statistical.boltzmann_ratio(_jump, temperature)
    growth = _oldest.expansion_rate(redshift)

    # How often the light of the last jump gets away, as its pitch drops while space grows.
    escapes = 8 * pi * growth / _wave**3

    # Catching and tearing apart, per e-fold of distances, and the ways out of
    # the second level, next to the way by two photons.
    return [
        middle(x)
        for x in (
            catches * atoms / growth,
            torn * lifted / growth,
            escapes / atoms / two_photons,
            torn / two_photons,
        )
    ]


def _loss(share, gas):
    """The share of free electrons that is caught for good, for each doubling by e of distances."""
    catches, torn, escapes, tears = gas
    bound = 1 - share

    # Of the atoms in the second level, some get down before the light tears them apart again.
    if bound > 0:
        down = escapes / bound + 1
        kept = down / (down + tears)
    else:
        kept = exact(1)

    # Caught less torn apart, times the share that gets down to stay.
    return kept * (catches * share**2 - torn * bound)


def _number(name, given):
    """The number that was given, which may be written as text."""
    try:
        return given if isinstance(given, Quantity) else exact(given)
    except ChemError:
        raise ChemError(f"`{name}` must be a number, not {given!r}") from None


def ways_down(redshift, share):
    """How atoms in the second level leave it: by a single photon, by two, and torn apart again.

    Each is how often that happens for each atom in that level. `share` is that of free electrons.
    """
    redshift, share = _number("redshift", redshift), _number("share", share)
    if not 0 <= share < 1:
        raise ChemError(f"the share of free electrons must be from 0 to below 1, not {share}")
    _, _, escapes, tears = _balance(redshift, 1)
    return thing(
        "ways out of the second level",
        one_photon=escapes / (1 - share) * two_photons,
        two_photons=two_photons,
        torn_apart=tears * two_photons,
    )


def follow(start=1700, end=200, steps=360, faster=1):
    """Follow the share of free electrons from one redshift down to a later one.

    It starts in balance, and that has to hold still, so `start` is from 1600 to 1800. Each step is
    right on average at its two ends, so it stays steady where electrons come and go quickly.
    `faster` speeds up the catching.

    Gives a list of redshifts, each with its share. These are middle values and have no bound. With
    360 steps the light gets out within 0.03 of the redshift that 2880 give, and with 60 within 1.1.
    """
    start, end, faster = _number("start", start), _number("end", end), _number("faster", faster)
    steps = _number("steps", steps)
    if steps not in range(60, 10001):
        raise ChemError(f"the way down takes from 60 to 10000 steps, not {steps}")
    steps = int(exact(steps))
    if not faster > 0:
        raise ChemError(f"how much faster electrons are caught must be above zero, not {faster}")
    if not 1600 <= start <= 1800:
        raise ChemError(
            f"the way down starts in balance, so start from 1600 to 1800, not from {start}"
        )
    if not start > end >= 200:
        raise ChemError(f"the redshifts must fall, and to at least 200, not from {start} to {end}")
    start, end = exact(start), exact(end)

    # Equal steps in the logarithm of 1 + redshift.
    width = log((1 + start) / (1 + end)) / steps

    # It starts with the share that a balance gives (Saha).
    share = middle(_oldest.ionised_share(_warm * (1 + start), _oldest.hydrogen_atoms(start))).value
    path = [(start, share)]
    before = _loss(share, _balance(start, faster))
    for i in range(1, steps + 1):
        # The redshift at the end of this step, and the gas there.
        redshift = middle((1 + start) * exp(-width * i) - 1).value
        gas = _balance(redshift, faster)
        guess = share

        # Newton's way to find where the step ends. The slope leaves out how `kept` changes.
        for _ in range(30):
            loss = _loss(guess, gas)
            off = guess - share + width / 2 * (before + loss)
            near = exact("1e-8")
            slope = 1 + width / 2 * (_loss(guess + near, gas) - loss) / near
            change = middle(off / slope).value
            guess -= change
            if abs(change) < exact("1e-12"):
                break
        if not (0 <= guess <= 1 and abs(change) < exact("1e-12")):
            raise ChemError(
                f"no share of free electrons was found at redshift {float(redshift):.0f}, so take "
                "more steps"
            )

        # Keep the share, and its loss for the next step.
        share, before = guess, middle(_loss(guess, gas))
        path.append((redshift, share))
    return path


def light_set_free(path):
    """The redshift from which light reaches us if it is stopped once on average after that.

    That is how Planck defines it, and it leaves out the electrons that stars tore loose again much
    later. Below the end of the path the share of free electrons is taken to stay as it is. That
    part may hold up to 1% of all the stops, which puts the redshift up to 0.3 too low. So a path
    that ends at 400 will do, and one that ends at 500 is refused.
    """
    if len(path) < 2:
        raise ChemError("the path needs at least two points, as `follow` gives them")

    def stopped(redshift, share):
        """How often light is stopped at this redshift and share."""
        # How often a photon meets a free electron, for each doubling by e of distances.
        electrons = share * _oldest.hydrogen_atoms(redshift)
        return middle(electrons * _qed.thomson_area * _c / _oldest.expansion_rate(redshift))

    # Below the end of the path the share is taken to stay as it is.
    last, left = path[-1]
    slices = 60
    width = log(1 + last) / slices
    total = sum(stopped(exp(width * (i + exact("1/2"))) - 1, left) * width for i in range(slices))
    if not total <= exact("0.01"):
        raise ChemError(
            f"light is stopped {float(total.value):.2g} times below the end of this path, at "
            f"redshift {float(last):.0f}, where the share is not known, so follow it to a lower "
            "redshift"
        )

    # Then back up the path, step by step, until light was stopped once.
    for (high, more), (low, less) in zip(reversed(path[:-1]), reversed(path[1:]), strict=True):
        reach = log((1 + high) / (1 + low))
        first, last = stopped(low, less), stopped(high, more)
        part = (first + last) / 2 * reach
        if total + part > 1:
            # Within a step, how often light is stopped goes along a straight line, as in `part`. So
            # the place where the sum is 1 solves a quadratic.
            need, bend = (1 - total) / reach, (last - first) / 2
            place = 2 * need / (first + sqrt(first * first + 4 * bend * need))
            return middle((1 + low) * exp(reach * place) - 1).value
        total += part
    raise ChemError("the light was never stopped along this path, so start it earlier")


def share_at(path, redshift):
    """The share of free electrons on a path at a redshift, on a line between two steps."""
    redshift = _number("redshift", redshift)
    for (high, more), (low, less) in pairwise(path):
        if low <= redshift <= high:
            return less + (more - less) * (redshift - low) / (high - low)
    raise ChemError(f"the path does not reach redshift {redshift}")


# The path that the theorems use, with 360 steps.
_path = follow()


@theorem
def half_the_step_moves_the_light_by_under_a_tenth():
    """That is a tenth of one in redshift, out of 1089."""
    rough = light_set_free(follow(steps=180))
    fine = light_set_free(_path)
    return abs(fine - rough) < exact("0.2") and (
        abs(light_set_free(follow(steps=720)) - fine) < exact("0.1")
    )


@theorem
def the_light_was_set_free_when_planck_says():
    """It comes out at a redshift of 1089.4, and Planck has 1089.92(25).

    That is 1.9 standard errors apart, and a bound here holds three. The higher levels that are left
    out account for it, as the next theorem shows.

    Planck's number is also worked out from such reactions, with the matter and light that fit what
    it saw. So this checks the steps here against a far more detailed program, and it is not a
    second measurement. A balance at every moment gives 1291 (`oldest_light`).
    """
    found = light_set_free(_path)
    return agrees(found, _oldest.last_scattering) and (_oldest.saha_last_scattering() - found > 200)


@theorem
def more_levels_would_hardly_change_that():
    """Following 300 levels catches electrons faster, as if by 1.14 (Seager and others, 1999).

    That moves the light by less than one in redshift. It is left out here, as the number was chosen
    to fit their result.
    """
    moved = light_set_free(follow(faster=exact("1.14"))) - light_set_free(_path)
    return exact("0.5") < moved < 1


@theorem
def it_began_in_balance():
    """Starting earlier changes nothing, and at 1600 the share is still that of Saha to 0.01%."""
    # The share at 1600, against that of a balance.
    z = exact(1600)
    saha = _oldest.ionised_share(_warm * (1 + z), _oldest.hydrogen_atoms(z))
    return abs(share_at(_path, z) / saha - 1) < exact("0.0001") and (
        abs(light_set_free(follow(start=1800)) - light_set_free(_path)) < exact("0.1")
    )


@theorem
def one_electron_in_eight_was_still_free():
    """When the light got out, 13% were, over thirty times what a balance would leave."""
    z = light_set_free(_path)
    left = share_at(_path, z)
    saha = _oldest.ionised_share(_warm * (1 + z), _oldest.hydrogen_atoms(z))
    return exact("0.12") < left < exact("0.14") and left > 30 * saha


@theorem
def some_electrons_were_never_caught():
    """By a redshift of 400 the gas is too thin, and about one in 1700 stays free for good.

    A balance would have left fewer than one in 10^21. Later, these few helped the first stars to
    form, as hydrogen out there needs a free electron to pair up into molecules.
    """
    z = exact(400)
    left = share_at(_path, z)
    saha = _oldest.ionised_share(_warm * (1 + z), _oldest.hydrogen_atoms(z))
    return exact("1/2000") < left < exact("1/1500") and saha < exact("1e-21")


@theorem
def two_photons_at_once_is_the_faster_way_down():
    """It takes an eighth of a second, where other jumps take a billionth. The rest get stuck.

    At a redshift of 1300, light tears an atom in its second level apart 300 times before it gets
    down by either way.
    """
    ways = ways_down(exact(1300), share_at(_path, exact(1300)))
    return ways.two_photons > ways.one_photon and (
        ways.torn_apart > 300 * (ways.two_photons + ways.one_photon)
    )


@theorem
def a_path_out_of_reach_is_refused():
    """A start at a redshift of 3000, far from 1600 to 1800, is refused."""
    try:
        follow(start=3000)
    except ChemError:
        return True
    return False
