"""Matter made only of protons and neutrons, as in the middle of a large nucleus, or a dead star.

Nucleons attract each other when they are close, and repel each other when they are closer still.
To work out that force for many of them from first principles takes a supercomputer. But the middle
of every large nucleus has the same density, so there the two balance. Experiments say how much
energy it takes to move away from that balance, by squeezing, or by having more neutrons than
protons. Five such numbers fix a pull that grows with the density, and a push that grows faster.

None of the five comes from stars, so `neutron_stars` can be held against what telescopes see.

Here `crowd` is the density next to that in the middle of a large nucleus. Around 1 the numbers rest
on measurements. Further up, the shape of the formula is a guess that has not been tested on Earth,
and the spread between soft and stiff matter shows how much hangs on it.
"""

use("sources")

# Other programs of the library that this one builds on.
_binding = use("binding")
_calculus = use("calculus")
_constants = use("constants")

# The speed of light, and Planck's constant over 2 pi.
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck

# The energy of particles that cannot share a state, the particles
# themselves, and `middle`.
_identical = use("identical_particles")
_particles = use("particles")
_simulation = use("simulation")

# The middle of a measured number, which leaves its error behind.
_middle = _simulation.middle
_neutron, _electron = _particles.neutron, _particles.electron

# Energies here are plain numbers of MeV. The neutron's own rest energy is about
# 940 of them.
_MEV = quantity("1 MeV")
_rest = _neutron.mass * _c**2 / _MEV

# Where the measured numbers come from.

# How many nucleons there are per volume in the middle of a large nucleus, from many models that
# were fitted to nuclei, and how much energy holds each of them.
usual_density = measured("0.155(5) fm^-3", "margueron-2018")
usual_binding = measured("15.8(3) MeV", "margueron-2018")

# How hard it is to squeeze, from nuclei that ring like a bell after a hit.
usual_stiffness = measured("240(20) MeV", "garg-colo-2018")


def _power(base, exponent):
    """The base raised to the exponent, and zero for a base of zero."""
    # With the functions of `calculus`, so that slopes can be taken.
    return _calculus.exponential(exponent * _calculus.logarithm(base)) if base else exact(0)


def matter(neutron_cost, neutron_slope, stiffness=usual_stiffness):
    """Work out the pull and the push between nucleons from what nuclei show.

    `neutron_cost` is the energy for each nucleon when all protons are turned into neutrons, and
    `neutron_slope` is three times how fast that grows with the density. `stiffness` is nine times
    the curve of the energy at its lowest point. The middles of the measured numbers are used, so no
    result that rests on this says how far the doubt about them reaches.

    Refused if the push would not outgrow the pull, as such matter falls together without end.
    """
    # The middles of the measured numbers, as plain numbers of MeV.
    density, held = _middle(usual_density), _middle(usual_binding) / _MEV
    cost, slope, hard = (_middle(x) / _MEV for x in (neutron_cost, neutron_slope, stiffness))

    # In nuclei, spins come in pairs for protons and for neutrons, so each kind has half.
    half, whole = (
        3 * _middle(_identical.fermi_energy(density * share, _neutron.mass)) / _MEV / 5
        for share in (exact("1/2"), 1)
    )

    # With E = moving u^(2/3) - pull u + push u^grows: at u = 1 it is the lowest, and -held.
    grows = (hard / 9 + 2 * half / 9) / (held + half / 3)
    if not grows > 1:
        raise ChemError(
            f"matter with a stiffness of {_middle(stiffness).show('MeV')} would pull nucleons "
            "together without end, so use a higher one"
        )

    # Even matter: the lowest point lies at u = 1, so the slope there is zero.
    push = (held + half / 3) / (grows - 1)

    # Neutrons alone: at u = 1 their energy is `cost` above that of even matter,
    # and three times its slope there is `slope`.
    lone = cost - held
    lone_push = (slope / 3 - lone + whole / 3) / (grows - 1)
    if not lone_push > 0:
        raise ChemError(
            "neutrons alone would fall together in this matter, so use a higher slope or a "
            "lower cost"
        )

    # The pull and push of even matter, and of neutrons alone, with the energy
    # of motion.
    return thing(
        "nuclear matter",
        density=density,
        grows=_middle(grows),
        moving=_middle(whole),
        pull=_middle(half + push + held),
        push=_middle(push),
        lone_pull=_middle(whole + lone_push - lone),
        lone_push=_middle(lone_push),
    )


# The two ends of what nuclei allow, which the paper gives without an error of their own, so each
# has a 1 in its last digit. The two numbers of a row go up and down together.
_low = (
    measured("30.2(1) MeV", "danielewicz-lee-2014"),
    measured("35(1) MeV", "danielewicz-lee-2014"),
)
_high = (
    measured("33.7(1) MeV", "danielewicz-lee-2014"),
    measured("70(1) MeV", "danielewicz-lee-2014"),
)

# Matter at the two ends of what nuclei allow, and the usual matter halfway
# between them.
soft, stiff = matter(*_low), matter(*_high)
_between = [(one + other) / 2 for one, other in zip(_low, _high, strict=True)]
usual = matter(*_between)


def _check(made, crowd):
    """Refuse what is not made by `matter`, and a density not above zero."""
    if getattr(made, "lone_push", None) is None:
        raise ChemError(
            f"the matter comes from `matter`, or is `soft`, `usual`, or `stiff`: {made!r}"
        )
    if not crowd > 0:
        raise ChemError(f"the density must be above zero, not {crowd}")


def energy(made, crowd, protons=0):
    """The energy of each nucleon in MeV, without that of its mass. `protons` is their share.

    Approximate: the nucleons are slow. The fastest reach half the speed of light at 6 times the
    density of nuclei, and 0.55 to 0.62 of it at 7 to 12 times. There the energy of their motion is
    up to about a tenth too high, and nothing here makes up for that. Any density is taken, also
    where the formula means nothing: `sound_is_slower_than_light` says where that begins.
    """
    _check(made, crowd)
    if not 0 <= protons <= 1:
        raise ChemError(f"the share of protons must be from 0 to 1, not {protons}")
    return _energy(made, crowd, protons)


def _energy(made, crowd, protons=0):
    """The same without the checks, as `calculus` puts more than plain numbers into it."""
    # 1 for equal numbers, and 0 for neutrons alone; the pull and the push are
    # blended by it. Each kind fills its own states, so the energy of motion is
    # a sum over the two.
    mixed = 4 * protons * (1 - protons)
    moving = made.moving * (_power(protons, exact("5/3")) + _power(1 - protons, exact("5/3")))
    pull = mixed * made.pull + (1 - mixed) * made.lone_pull
    push = mixed * made.push + (1 - mixed) * made.lone_push
    return moving * _power(crowd, exact("2/3")) - pull * crowd + push * _power(crowd, made.grows)


def neutron_push(made, crowd):
    """How hard neutrons alone push back, in MeV for each neutron: the pressure over the density.

    Like `energy`, it takes any density.
    """
    _check(made, crowd)

    # The density times the slope of the energy of neutrons alone, term by term.
    return (
        2 * made.moving * _power(crowd, exact("2/3")) / 3
        - made.lone_pull * crowd
        + made.grows * made.lone_push * _power(crowd, made.grows)
    )


def pressure(made, crowd):
    """The pressure of neutrons alone. Like `energy`, it takes any density."""
    # Times the number of neutrons per volume.
    return neutron_push(made, crowd) * crowd * made.density * _MEV


def sound_speed_squared(made, crowd):
    """How fast sound runs through neutrons, squared, next to the speed of light.

    It may come out above 1, which is how `sound_is_slower_than_light` knows where to stop.
    """
    _check(made, crowd)

    # How fast the pressure grows with the density, over how fast the energy per
    # volume grows, with the mass of the neutrons counted in it.
    stiff_ = (
        10 * made.moving * _power(crowd, exact("2/3")) / 9
        - 2 * made.lone_pull * crowd
        + made.grows * (made.grows + 1) * made.lone_push * _power(crowd, made.grows)
    )
    return stiff_ / (_rest + energy(made, crowd) + neutron_push(made, crowd))


def proton_share(made, crowd):
    """The share of protons once neutrons have decayed as far as they can, with their electrons.

    A neutron turns into a proton and an electron as long as that frees energy. The electrons fill
    up from the lowest state, until one more costs as much as it frees. Muons are left out. The
    share is found to within 0.00002, and one under 0.0002 counts as none.
    """
    _check(made, crowd)
    crowd = _middle(crowd)

    # hbar c, in MeV fm: the energy of an electron fast enough that its mass
    # hardly counts.
    edge = _middle(_hbar * _c / _MEV / quantity("1 fm"))

    def frees(share):
        """Turning a neutron into a proton here frees more than it costs.

        The cost is that of the new electron.
        """
        # The energy freed per neutron turned, from the slope of the energy with
        # the share.
        step = exact("1/10000")
        gain = (_energy(made, crowd, share - step) - _energy(made, crowd, share + step)) / (
            2 * step
        )

        # The newest electron sits on top of all the others, at
        # hbar c (3 pi^2 n)^(1/3).
        count = 3 * pi**2 * made.density * crowd * share * quantity("1 fm^3")
        electron = edge * _power(count, exact("1/3"))
        return _middle(gain - electron) > 0

    # Halve the range 14 times, keeping the side where the answer lies.
    low, high = exact("1/5000"), exact("1/2") - exact("1/5000")
    if not frees(low):
        return exact(0)
    for _ in range(14):
        share = (low + high) / 2
        low, high = (share, high) if frees(share) else (low, share)
    return (low + high) / 2


def _matter_at_a_density(made, crowd):
    """The matter is made by `matter`, or is `soft`, `usual`, or `stiff`, and the density is above
    zero.
    """
    return getattr(made, "lone_push", None) is not None and crowd > 0


@law(
    when=_matter_at_a_density,
    source=(
        "Bedaque and Steiner, Sound Velocity Bound and Neutron Stars (2015), "
        "doi:10.1103/PhysRevLett.114.031103"
    ),
)
def sound_is_slower_than_light(made, crowd):
    """Nothing that is squeezed may answer faster than light.

    A push that grows faster than the density must break this somewhere, and there the formula
    has stopped describing anything. So this says how far it can be used at most.
    """
    return sound_speed_squared(made, crowd) < 1


@theorem
def equal_numbers_rest_at_the_density_of_nuclei():
    """The formula gives back the three numbers of even matter: where it rests, how deep, how hard.

    The slope and the curve are worked out from `energy` by `calculus`, which knows no formula here.
    """

    def even(crowd):
        """The energy of matter with equal numbers of protons and neutrons."""
        return _energy(usual, crowd, exact("1/2"))

    # The slope must be zero, the depth 15.8 MeV, and nine times the curve
    # 240 MeV.
    flat = _calculus.slope(even, exact(1))
    curve = _calculus.slope(even, exact(1), times=2)
    return (
        abs(flat) < exact("0.001")
        and abs(-even(exact(1)) * _MEV / _middle(usual_binding) - 1) < exact("0.0001")
        and abs(9 * curve * _MEV / _middle(usual_stiffness) - 1) < exact("0.0001")
    )


@theorem
def neutrons_cost_what_nuclei_say():
    """This alone sets soft, usual, and stiff matter apart, so each is held to its own numbers.

    The cost is the energy with neutrons only, less that with equal numbers. Its slope is taken by
    `calculus`, which does not know how `matter` found the pull and the push.
    """

    def holds(made, cost, slope):
        """Neutrons alone cost `cost` here, and 3 times its slope is `slope`."""

        def more(crowd):
            """How much more energy neutrons alone have than equal numbers."""
            return _energy(made, crowd) - _energy(made, crowd, exact("1/2"))

        steep = 3 * _calculus.slope(more, exact(1))
        return abs(more(exact(1)) * _MEV / _middle(cost) - 1) < exact("0.0001") and abs(
            steep * _MEV / _middle(slope) - 1
        ) < exact("0.0001")

    return holds(soft, *_low) and holds(stiff, *_high) and holds(usual, *_between)


@theorem
def the_push_is_the_slope_of_the_energy():
    """For neutrons alone, at the usual density and at four times that."""

    def holds(crowd):
        """`neutron_push` agrees with u times the slope of the energy."""
        by_slope = crowd * _calculus.slope(lambda x: _energy(usual, x), crowd)
        return abs(by_slope / neutron_push(usual, crowd) - 1) < exact("0.0001")

    return holds(exact(1)) and holds(exact(4))


@theorem
def the_drop_formula_found_the_same_binding():
    """Its first number, for a nucleus without surface or charge, is 15.75 MeV per nucleon.

    It was fitted to the masses of nuclei, as this was, so the two are not fully independent.
    """
    # A lump of a million million nucleons, half of them protons.
    many, large = exact(10) ** 12, exact(10) ** 12 // 2

    # Without the charge, which would tear such a lump apart, and with next to no surface.
    charge = exact("0.711") * large * (large - 1) / _power(many, exact("1/3")) * _MEV
    return agrees((_binding.estimated_binding(large, many) + charge) / many, usual_binding)


@theorem
def neutrons_alone_never_hold_together():
    """They push back at every density tried, so there is no nucleus of neutrons only.

    What holds a neutron star together is gravity.
    """
    # From a tenth of the density of nuclei to five times it, for all three
    # kinds of matter.
    return all(
        neutron_push(made, exact(n) / 10) > 0
        for made in (soft, usual, stiff)
        for n in (1, 2, 3, 5, 7, 10, 20, 50)
    )


@theorem
def the_force_first_helps_squeezing_and_then_resists_it():
    """Next to neutrons that only avoid each other's states, they push less at half the density of
    nuclei, and over twice as hard at four times that density."""

    def free(crowd):
        """The push of neutrons with no force between them.

        They only avoid each other's states.
        """
        return 2 * usual.moving * _power(crowd, exact("2/3")) / 3

    thin, dense = exact("1/2"), exact(4)
    return neutron_push(usual, thin) < free(thin) and (neutron_push(usual, dense) > 2 * free(dense))


@theorem
def one_in_twenty_is_a_proton():
    """At the density of nuclei. A lone neutron decays, but here the electrons have no room left."""
    return all(exact("0.03") < proton_share(made, 1) < exact("0.06") for made in (soft, stiff))


@theorem
def the_speed_of_sound_needs_matter_and_a_density():
    """No matter and no density are refused, which is not the same as sound outrunning light."""
    return sound_is_slower_than_light.applies(stiff, exact(9)) and not any(
        sound_is_slower_than_light.applies(*case)
        for case in ((stiff, exact(0)), (exact(1), exact(9)))
    )


@theorem
def the_formula_breaks_down_when_sound_outruns_light():
    """For stiff matter between 9 and 12 times the density of nuclei."""
    return sound_is_slower_than_light(stiff, exact(9)) and (
        not sound_is_slower_than_light(stiff, exact(12))
    )
