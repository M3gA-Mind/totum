"""Why some nuclei last microseconds and others longer than the universe (Gamow).

Inside a heavy nucleus an alpha particle is held by the strong force. Outside, the protons
push it away. In between stands a barrier higher than its energy, so it can only tunnel. A
small change in energy changes the chance enormously.

Lifetimes are given as logarithms to base ten, because they span more than thirty powers of
ten, and because bounds on the energy would otherwise grow too wide to be useful.
"""

# Other programs of the library that this one builds on.
_calculus = use("calculus")
_constants = use("constants")
_counting = use("counting")

# Planck's constant over 2 pi, and the speed of light.
_hbar, _c = _constants.reduced_planck, _constants.speed_of_light

# The electric energy of two protons one unit of length apart; divide by the
# distance.
_repulsion = _constants.coulomb * _constants.elementary_charge**2

# Which nucleus is left after an alpha leaves, and the energy that frees,
# and walls with flat tops.
_decay = use("decay")
_isotopes = use("isotopes")
_wells = use("wells")
_semiclassical = use("semiclassical")

# An alpha particle is the nucleus of helium-4: two protons and two neutrons.
_helium = _isotopes.isotope(He, 4)

# How deep the strong force holds the alpha particle, roughly. It sets only how often the
# particle knocks on the barrier.
_DEPTH = quantity("35 MeV")


def radius(mass_number):
    """The radius of a nucleus, which grows with the cube root of its mass number."""
    # Nucleons pack like marbles, so the volume grows with their number. A
    # femtometre (fm) is 1e-15 m; 1.2 fm is the radius that each nucleon adds,
    # roughly.
    return quantity("1.2 fm") * exp(log(exact(mass_number)) / 3)


def coulomb_barrier(protons_a, protons_b, distance):
    """The energy needed to push two nuclei this close together."""
    _counting.no_truth_values(protons_a=protons_a, protons_b=protons_b)
    return protons_a * protons_b * _repulsion / distance


def _action(ratio):
    """The integral of sqrt(1/x - 1) from `ratio` to 1, which sets the thickness of the wall."""
    return _calculus.arccosine(sqrt(ratio)) - sqrt(ratio * (1 - ratio))


def gamow_exponent(energy, protons_a, protons_b, reduced_mass, start):
    """The chance to tunnel through the repulsion between two nuclei is e to minus this.

    `start` is where the nuclei touch. The particle comes out where the repulsion equals its
    energy. This is the Coulomb-barrier action in the shared WKB approximation,
    which gives the leading exponential for thick barriers.
    """
    _counting.no_truth_values(protons_a=protons_a, protons_b=protons_b)
    # The far side of the wall: where the repulsion has fallen to the particle's
    # energy.
    end = protons_a * protons_b * _repulsion / energy
    if not start < end:
        raise ChemError("this energy is above the barrier, so there is nothing to tunnel through")
    # With x = r / end, V(r) - E = E * (1 / x - 1).
    action = sqrt(2 * reduced_mass * energy) * end * _action(start / end)
    return _semiclassical.wkb_exponent(action)


def log_half_life(isotope_):
    """The predicted half-life for alpha decay, as the logarithm of its number of seconds.

    The alpha particle runs to and fro, and tries the barrier each time it crosses. This takes
    for granted that it is already formed, so it predicts lives about ten times too short.
    """
    left = _decay.alpha_decay(isotope_)
    energy = _decay.alpha_energy(isotope_)

    # The alpha and the nucleus left behind move about their common centre, as
    # one body of this reduced mass would.
    reduced = left.mass * _helium.mass / (left.mass + _helium.mass)
    start = radius(left.mass_number) + radius(4)

    # Inside, the alpha has fallen into the well, so it moves with its energy
    # plus the depth. It knocks on the wall once each time it crosses the
    # nucleus and back.
    speed = sqrt(2 * (energy + _DEPTH) / reduced)
    try_every = 2 * start / speed
    exponent = gamow_exponent(energy, left.protons, 2, reduced, start)

    # Half-life = ln 2 x (time between knocks) x e^exponent, as a logarithm to
    # base ten.
    return (log(log(2) * try_every / quantity("1 s")) + exponent) / log(10)


def _even_and_alpha(isotope_):
    """The numbers of protons and neutrons are both even, and it nearly always emits alphas."""
    even = isotope_.protons % 2 == isotope_.neutrons % 2 == 0
    return even and isotope_.decays.get("A", 0) > exact("0.9")


@law(
    when=_even_and_alpha,
    source=(
        "Gamow (1928), doi:10.1007/BF01343196, and Gurney and Condon (1929), "
        "doi:10.1103/PhysRev.33.127"
    ),
)
def geiger_nuttall(isotope_):
    """The half-life follows from the energy and the charge, by tunnelling.

    The decay energies come from the measured AME2020 masses. The table checks the
    prediction against NUBASE2020 half-lives, which were measured independently of
    this calculation. Approximate: the prediction is too short by up to about a hundred
    times, or too long by up to three. Over the whole table, lives differ by more than
    thirty powers of ten.
    """
    # The measured half-life, as a power of ten in seconds.
    observed = log(isotope_.half_life / quantity("1 s")) / log(10)
    short_by = observed - log_half_life(isotope_)
    return exact("-0.5") < short_by < exact("2.1")


# Alpha emitters with even numbers of protons and neutrons, from the quickest to
# the slowest.
_tested = [(Po, 212), (Po, 214), (Ra, 226), (Th, 228), (Th, 232), (U, 238), (Pu, 238), (Cm, 244)]


@theorem
def tunnelling_spans_more_than_twenty_powers_of_ten():
    """From polonium-212, gone in a microsecond, to thorium-232, older than the Earth."""
    lives = [log(_isotopes.isotope(*x).half_life / quantity("1 s")) / log(10) for x in _tested]
    return all(geiger_nuttall(_isotopes.isotope(*x)) for x in _tested) and (
        max(lives) - min(lives) > 24
    )


@theorem
def twice_the_energy_shortens_the_life_enormously():
    """Polonium-212 has 8.95 MeV and thorium-232 has 4.08 MeV."""
    fast, slow = _isotopes.isotope(Po, 212), _isotopes.isotope(Th, 232)
    ratio = _decay.alpha_energy(fast) / _decay.alpha_energy(slow)
    return exact("2.1") < ratio < exact("2.3") and (log_half_life(slow) - log_half_life(fast) > 24)


@theorem
def uranium_holds_its_alphas_behind_a_wall_six_times_their_energy():
    """The electric wall around uranium-238 is six to seven times as high as its
    alphas' energy.

    So no alpha could leave if it obeyed classical physics; it must tunnel.
    """
    uranium = _isotopes.isotope(U, 238)

    # The alpha touches the thorium-234 left behind, with its 90 protons.
    touching = radius(234) + radius(4)
    height = coulomb_barrier(2, 90, touching)
    return 6 < height / _decay.alpha_energy(uranium) < 7


@theorem
def the_wall_formula_matches_a_stack_of_thin_walls():
    """Cut the barrier into thin flat slices, as in `wells`, and add up their exponents."""
    # An alpha of 5 MeV leaving a nucleus of 86 protons, from 9 fm out.
    energy, start = quantity("5 MeV"), quantity("9 fm")
    mass_ = _helium.mass
    end = 2 * 86 * _repulsion / energy

    # Each slice is a flat wall of the height at its middle, and its exponent
    # adds to the rest.
    slices = 400
    step = (end - start) / slices
    total = exact(0)
    for i in range(slices - 1):
        height = 2 * 86 * _repulsion / (start + (i + exact("1/2")) * step)
        total = total + 2 * sqrt(2 * mass_ * (height - energy)) / _hbar * step
    whole = gamow_exponent(energy, 2, 86, mass_, start)

    # One slice alone, deep in the wall, agrees with the exact answer for a flat barrier.
    slow, thick = quantity("1.2 MeV"), quantity("16 fm")
    flat = _wells.tunnelling_chance(slow, 3 * slow, thick, mass_)
    decay = 2 * sqrt(4 * mass_ * slow) / _hbar * thick

    # The exact chance is e^-decay times a factor near 3.6, so the exponent is
    # what matters.
    factor = flat * exp(decay)
    return abs(total - whole) < whole / 500 and 3 < factor < 4


@theorem
def an_odd_nucleon_is_not_covered():
    """Uranium-235 has an odd number of neutrons, so the law is silent."""
    return not geiger_nuttall.applies(_isotopes.isotope(U, 235))
