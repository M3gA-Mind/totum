"""How small molecules turn and swing, and what that says about light that they take in.

A diatomic molecule turns as a rigid rotor and swings along its bond, and each has levels that
light can join. The levels set where the lines are: rotational lines, the two branches of a
swing-and-turn band with a gap in the middle, which line is strongest at a temperature, the shift
of lines when an atom is replaced by an isotope, and where a Morse curve says the bond breaks.
The levels of the Morse curve come from the action rule in `semiclassical`.
Selection rules come from `angular_momentum`, and the shift of a proton in a magnet from
`magnetic_moments`. Bond lengths from `moving_nuclei` are left out: loading it takes 20 seconds, and
the only length it could be held against, that of CO, was worked out from the same turn constant.

Wavenumbers are in waves per length, as spectroscopists write them. The constants of CO, HCl, and
DCl are measured; their bounds are an assumption (one unit in the last digit given), since the
table states none. Not covered here: Raman line strengths, band intensities, and colour. How
much light a dissolved substance takes in is in `solutions`.
"""

from totum.numbers.units import middle as _middle

use("sources")

# Other programs of the library that this one builds on.
_angular = use("angular_momentum")
_constants = use("constants")
_counting = use("counting")
_isotopes = use("isotopes")
_moments = use("magnetic_moments")
_semiclassical = use("semiclassical")
_simulation = use("simulation")
_statistical = use("statistical_mechanics")

# Planck's constant h, the speed of light c, and Boltzmann's constant k, from
# `constants`. A wavenumber times h c is an energy; k T is the thermal energy at
# a temperature T.
_h, _c, _k = _constants.planck, _constants.speed_of_light, _constants.boltzmann

# One wave per centimetre, the unit in which spectroscopists give line
# positions.
_per_cm = quantity("1 cm^-1")

# Where the measured constants below come from, one name for each molecule's
# table.

# Constants of the ground state, in waves per centimetre: swing (we, wexe), turn (Be, ae, De).
# https://webbook.nist.gov/cgi/cbook.cgi?ID=C630080&Mask=1000
co_swing = measured("2169.81358(1) cm^-1", "huber-herzberg-1979")
co_anharmonic = measured("13.28831(1) cm^-1", "huber-herzberg-1979")
co_turn = measured("1.93128087(1) cm^-1", "huber-herzberg-1979")
co_turn_loss = measured("0.01750441(1) cm^-1", "huber-herzberg-1979")
co_stretch = measured("6.12147(1)e-6 cm^-1", "huber-herzberg-1979")

# The next term of the turning, H (J (J + 1))^3, which the law leaves out.
_co_next = measured("0.17178(11) Hz", "nist-diatomic-spectra") / _c

# Hydrogen chloride: its bond length, then its swing and turn constants as for
# CO.
# https://webbook.nist.gov/cgi/cbook.cgi?ID=C7647010&Mask=1000
hcl_length = measured("1.27455(1)e-10 m", "huber-herzberg-1979")
hcl_swing = measured("2990.946(1) cm^-1", "huber-herzberg-1979")
hcl_anharmonic = measured("52.8186(1) cm^-1", "huber-herzberg-1979")
hcl_turn = measured("10.59341(1) cm^-1", "huber-herzberg-1979")
hcl_turn_loss = measured("0.30718(1) cm^-1", "huber-herzberg-1979")

# Deuterium chloride: the same bond with a heavier hydrogen, to test the isotope
# shift.
# https://webbook.nist.gov/cgi/cbook.cgi?ID=C7698057&Mask=1000
dcl_swing = measured("2145.163(1) cm^-1", "huber-herzberg-1979")
dcl_turn = measured("5.448794(1) cm^-1", "huber-herzberg-1979")

# Energy to pull the atoms apart from the lowest level, from heats of formation at 0 K of the
# molecule and its atoms: NIST-JANAF tables C-093, C-003, O-001, H-001, Cl-001, Cl-026 at
# https://janaf.nist.gov/tables/. They give no error, so 0.5 kJ/mol is assumed.
co_dissociation = measured("1071.78(17) kJ/mol", "nist-janaf")
hcl_dissociation = measured("427.78(17) kJ/mol", "nist-janaf")

# Pure rotation lines of CO, J = 1-0 to 4-3, in MHz: JPL catalogue entry 28001, measured by
# Winnewisser et al., J. Mol. Spectrosc. 184 (1997). https://spec.jpl.nasa.gov/ftp/pub/catalog/c028001.cat
co_lines = [
    measured("115271.2018(5) MHz", "jpl-catalogue-28001"),
    measured("230538.0000(5) MHz", "jpl-catalogue-28001"),
    measured("345795.9899(5) MHz", "jpl-catalogue-28001"),
    measured("461040.7682(5) MHz", "jpl-catalogue-28001"),
]

# Shifts of protons in CDCl3, in ppm from tetramethylsilane (0): Fulmer et al., Organometallics 29,
# 2176 (2010), Table 1, https://chemistry.mcmaster.ca/people/faculty/emslie/Assets/Common%20Impurities%202010.pdf
# Fulmer et al. (2010), Table 1, CDCl3 column
shifts = {
    "chloroform": measured("7.26(1)", "fulmer-2010"),
    "dichloromethane": measured("5.30(1)", "fulmer-2010"),
    "acetone": measured("2.17(1)", "fulmer-2010"),
    "cyclohexane": measured("1.43(1)", "fulmer-2010"),
}

# The two lines on either side of the gap in the fundamental band of H35Cl, v = 0 to 1, in waves per
# centimetre: R(0) 2906.2521 and P(1) 2865.0967, observed values of Table III in Rank, Eastman,
# Rao and Wiggins, J. Opt. Soc. Am. 52, 1 (1962), https://doi.org/10.1364/JOSA.52.000001 (a copy is
# at diverdi.colostate.edu/C372/experiments/ro-vib%20spectra%20of%201HCl%20and%202HCl/references/).
# The table gives no error. Calculated and observed differ by up to 0.006, so one standard
# uncertainty of 0.005 is assumed. They are not a fit to the constants above (those are from
# Huber and Herzberg).
# Rank, Eastman, Rao and Wiggins (1962), Table III, observed values
hcl_r_zero = measured("2906.2521(50) cm^-1", "rank-1962")
hcl_p_one = measured("2865.0967(50) cm^-1", "rank-1962")

# Atoms of the molecules that are compared by isotope, as (element, mass number).
_HYDROGEN, _DEUTERIUM, _CHLORINE = (H, 1), (H, 2), (Cl, 35)


def _above_zero(**values):
    """Refuse a mass, a constant, or a frequency that is zero or less, and say which."""
    for name, value in values.items():
        # Compare with a zero of the same unit, so that quantities with units
        # can be checked too.
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _whole_turn(j):
    """Refuse a turn number that is not a whole number from 0 up."""
    if not isinstance(j, int) or isinstance(j, bool) or j < 0:
        raise ChemError(f"J must be a whole number from 0 up: it is {j}")


def atom_mass(atom):
    """The mass of one atom, given as (element, mass number)."""
    return _isotopes.isotope(*atom).mass


def reduced_mass(first, second):
    """The mass of a body that turns or swings alike when the two atoms are held apart."""
    _above_zero(first_mass=first, second_mass=second)
    return first * second / (first + second)


def length_from_constant(mu, constant):
    """The bond length that a rotational constant says."""
    _above_zero(mass=mu, constant=constant)

    # B = h / (8 pi^2 c I) with the moment of inertia I = mu r^2, solved for the
    # length r.
    return sqrt(_h / (8 * pi**2 * _c * mu * constant))


def level_constant(turn, turn_loss, v=0):
    """B in the level v: a higher swing is longer, so B falls by ae at each step.

    The fall is a straight line, which holds for the first levels only: a v that would leave B
    at zero or below is refused."""
    _whole_turn(v)
    found = turn - turn_loss * (v + exact("1/2"))
    _above_zero(constant=found)
    return found


def rotor_level(constant, stretch, j):
    """The energy of turning with J, in waves per length: B J (J + 1) minus centrifugal stretch."""
    _whole_turn(j)
    return constant * j * (j + 1) - stretch * (j * (j + 1)) ** 2


def rotation_line(constant, stretch, j):
    """Where the line from J to J + 1 lies: the gap between the two levels."""
    return rotor_level(constant, stretch, j + 1) - rotor_level(constant, stretch, j)


def _resolved(line, constant, stretch, j):
    """J is a whole number from 0, and the next turning term is under a millionth of the line.

    The law keeps two terms, and the next one is H (J (J + 1))^3. H is not given, so D^2 / B stands
    in for it. In Dunham's series H is that times 3 + a1. From we, Be and ae, a1 is -2.7 for carbon
    monoxide and -2.4 for hydrogen chloride, so this is on the safe side: for carbon monoxide it is
    3.4 times the measured H. It lets carbon monoxide go up to J = 12. A light molecule stretches
    more, and stops sooner.
    """
    if not isinstance(j, int) or isinstance(j, bool) or j < 0 or not constant > 0 * constant:
        return False

    # The middles of B and D are enough for a range, which only has to say yes
    # or no.
    b, d = _simulation.middle(constant), _simulation.middle(stretch)

    # How much the next term moves the line from J to J + 1, with D^2 / B in
    # place of H.
    next_term = d**2 / b * (((j + 1) * (j + 2)) ** 3 - (j * (j + 1)) ** 3)
    return next_term * 10**6 < abs(rotation_line(b, d, j))


@law(
    when=_resolved,
    source=(
        "OpenStax University Physics Volume 3, §9.2, Molecular Spectra, Eq. 9.9 (the "
        "levels E_l = l(l+1)E_0 are 2(l+1)E_0 apart) with the selection rule Delta l = "
        "+-1 of Eq. 9.10 and the HCl lines of Figure 9.6"
    ),
)
def rotation_lines_are_two_b_apart(line, constant, stretch, j):
    """The line from J to J + 1 lies at 2 B (J + 1) less 4 D (J + 1)^3, to a millionth.

    The measured CO lines are 1.5e-7 from it, with B in the level v = 0. The centrifugal term is
    6e-6 of the first line, so a millionth sees it, and 1e-4 of the fourth line.
    """
    _whole_turn(j)
    expected = 2 * constant * (j + 1) - 4 * stretch * (j + 1) ** 3
    return abs(line - expected) < expected / 10**6


def band_lines(origin, turn_up, turn_low, j):
    """R(J) and P(J + 1) in a swing-and-turn band: the swing from v = 0 to 1 with a turn from J."""
    _whole_turn(j)

    # B' (upper level) + B'' (lower level) spreads the lines; their difference
    # bends the branches toward each other, since a swinging bond is longer and
    # turns more slowly.
    up = turn_up + turn_low
    gap = turn_up - turn_low
    return origin + up * (j + 1) + gap * (j + 1) ** 2, origin - up * (j + 1) + gap * (j + 1) ** 2


def _two_turn_constants(origin, r_zero, p_one, turn_up, turn_low):
    """Both turn constants are above zero."""
    return turn_up > 0 * turn_up and turn_low > 0 * turn_low


@law(
    when=_two_turn_constants,
    source=(
        "OpenStax University Physics Volume 3, §9.2, Molecular Spectra: the "
        "vibration-rotation lines lie at hbar omega +- 2(l+1)E_0 (right band) and hbar "
        "omega - 2l E_0 (left band), so none falls at hbar omega and the gap between "
        "the bands is 4E_0 (Figure 9.6)"
    ),
)
def band_has_no_middle_line(origin, r_zero, p_one, turn_up, turn_low):
    """R(0) and P(1) lie 2 (B' + B'') apart, with the band origin between: that line is missing."""
    return agrees(r_zero - p_one, 2 * (turn_up + turn_low)) and p_one < origin < r_zero


def infrared_allowed(dipole: int | bool, j, j_after):
    """A turn or swing takes in light only if the dipole moment changes, and J changes by one."""
    _counting.no_truth_values(j=j, j_after=j_after)
    # A turn level with J has parity (-1)^J; the photon rule of angular_momentum
    # needs it.
    sign = (-1) ** j, (-1) ** j_after
    return dipole != 0 and _angular.dipole_allowed((j, 0, sign[0]), (j_after, 0, sign[1]))


def raman_allowed(j, j_after):
    """Scattering gives a shifted line if the turn changes by two, as a rank two tensor adds."""
    _counting.no_truth_values(j=j, j_after=j_after)
    # Two photons take part, so parity stays, and J may move by up to two, but
    # not stay put.
    same_side = (-1) ** j == (-1) ** j_after
    return same_side and j_after != j and j_after in _angular.possible_totals(j, 2)


def _a_turn_that_starts_from_a_level(shift, constant, j):
    """The turn constant is above zero, and J is a whole number from 0 up."""
    return constant > 0 * constant and isinstance(j, int) and j >= 0


@law(
    when=_a_turn_that_starts_from_a_level,
    source=(
        "Wikipedia, Rotational spectroscopy (rotational Raman spectra), "
        "https://en.wikipedia.org/wiki/Rotational_spectroscopy, read on 2026-12-20"
    ),
)
def raman_stokes_shift(shift, constant, j):
    """The turn from J to J + 2 shifts scattered light by B (4 J + 6), without the stretch."""
    _whole_turn(j)
    return agrees(shift, constant * (4 * j + 6))


def _hot(constant, temperature):
    """The thermal energy is 10 to 2000 times the gap hcB, so many levels are filled."""
    gap = _h * _c * constant
    return gap > 0 * gap and 10 * gap <= _k * temperature <= 2000 * gap


def _weights(constant, temperature):
    """Give each J its Boltzmann weight with 2J + 1 states, up to J = 60."""
    # Each level: its energy as a rigid rotor (no stretch), and its 2J + 1
    # directions of turning.
    levels = {j: (_h * _c * rotor_level(constant, 0 * constant, j), 2 * j + 1) for j in range(61)}
    return _statistical.populations(levels, temperature)


def likeliest_level(constant, temperature):
    """The whole J with the most molecules, from the Boltzmann weight of each of 61 levels."""
    _above_zero(constant=constant, temperature=temperature)
    chances = _weights(constant, temperature)
    return max(chances, key=lambda j: chances[j])


def _fill_the_levels(constant, temperature):
    """Give each J its Boltzmann weight with 2J + 1 states, up to J = 60, and find the peak.

    The peak lies between whole numbers, so it is the top of a parabola through the likeliest J
    and its two neighbours (at the lowest level, J = 0, there is no peak to find).
    """
    chances = _weights(constant, temperature)
    top = max(chances, key=lambda j: chances[j])
    if top == 0:
        return exact(0)  # the lowest level is the likeliest: there is no peak above it

    # The vertex of the parabola through the chances at top - 1, top and top +
    # 1.
    below, here, above = chances[top - 1], chances[top], chances[top + 1]
    return top + (below - above) / (2 * (below - 2 * here + above))


@reduction(
    of=_fill_the_levels,
    when=_hot,
    # Cases where the formula is held against the raw weights: CO and HCl in the
    # level v = 0 (B less half of ae) when warm and hot, a large B at the hot
    # edge, and HCl at the cold edge.
    tried=[
        (co_turn - co_turn_loss / 2, quantity("300 K")),
        (co_turn - co_turn_loss / 2, quantity("1000 K")),
        (hcl_turn - hcl_turn_loss / 2, quantity("1000 K")),
        (quantity("60 cm^-1"), 1999 * _h * _c * quantity("60 cm^-1") / _k),  # the hot edge
        (
            hcl_turn - hcl_turn_loss / 2,
            exact("10.5") * _h * _c * (hcl_turn - hcl_turn_loss / 2) / _k,
        ),
    ],
    within=exact("0.05"),
)
def strongest_line(constant, temperature):
    """The likeliest J is where more states (2J + 1) balance a falling weight.

    It is sqrt(kT / 2hcB) - 1/2, for a rigid rotor, and is the most populated level. In a
    swing-and-turn band the strength of a line goes as its population, so this is the strongest
    line there; in pure rotation the frequency factor moves it up by about one.

    Approximate: to 5%, at the edge of the range (kT = 10 hcB), where the gap is 4.2%; it is
    under 1.8% from kT = 15 hcB up. The raw peak is found between whole numbers. Above kT = 2000
    hcB the peak is at J = 31 or more, and past kT = 5000 hcB the 61 levels cannot hold it (the
    raw side ran off its table at 8000), so the range stops at 2000.
    """
    return sqrt(_k * temperature / (2 * _h * _c * constant)) - exact("1/2")


def well_depth(wave, anharmonic):
    """The depth of the Morse well, from the bottom: we^2 / (4 wexe)."""
    _above_zero(wave=wave, anharmonic=anharmonic)
    return wave**2 / (4 * anharmonic)


def morse_dissociation(wave, anharmonic):
    """The energy from the lowest level to the break, in joules per mole."""
    # The zero-point energy: the lowest level sits we/2 - wexe/4 above the
    # bottom of the well.
    lowest = wave / 2 - anharmonic / 4
    return (well_depth(wave, anharmonic) - lowest) * _h * _c * _constants.avogadro


def _two_isotopes(wave_a, turn_a, mu_a, wave_b, turn_b, mu_b):
    """The swings, the turns, and the reduced masses are all above zero."""
    return all(x > 0 * x for x in (wave_a, turn_a, mu_a, wave_b, turn_b, mu_b))


@law(
    when=_two_isotopes,
    source=(
        "OpenStax University Physics Volume 3, §9.2, Molecular Spectra: the turn goes "
        "as E_0 = hbar^2/(2I) with I = mu r_0^2 (Eqs. 9.7 and 9.8), so as 1/mu; the "
        "swing is that of the spring model of the bond (Eqs. 9.11 and 9.12), whose "
        "angular frequency goes as 1/sqrt(mass) (OpenStax University Physics Volume 1, "
        "§15.1, Eq. 15.9). The text does not work out the reduced mass for the "
        "vibration; this law takes it to replace the mass there"
    ),
)
def isotopes_scale_with_mass(wave_a, turn_a, mu_a, wave_b, turn_b, mu_b):
    """With one electron cloud, the swing goes as 1 / sqrt(mu) and the turn as 1 / mu (to 0.1%).

    The split between electrons and nuclei is not exact: the electrons follow a nucleus a
    little, by about the electron mass over the proton mass, 0.054%. The measured gaps (HCl and
    DCl) are 0.002% for the swing and 0.005% for the turn; the 0.1% allows for hydrogen. The
    centrifugal constant goes as 1 / mu^2 and is not tested here.
    """
    # The ratios b / a that the masses predict, each held to a thousandth of
    # itself.
    swing, turn = sqrt(mu_a / mu_b), mu_a / mu_b
    return abs(wave_b / wave_a - swing) < swing / 1000 and abs(turn_b / turn_a - turn) < turn / 1000


def shift_in_ppm(frequency, reference):
    """How far a frequency is from the reference, as a share in millionths."""
    _above_zero(reference=reference)
    return (frequency - reference) / reference * 10**6


def _a_reference_with_some_field(shift, shielded, bare):
    """The shielding of the reference nucleus is under 1."""
    return bare < 1


@law(
    when=_a_reference_with_some_field,
    source=(
        "OpenStax Organic Chemistry, §13.3, Chemical Shifts; Wikipedia, Chemical shift, "
        "https://en.wikipedia.org/wiki/Chemical_shift, read on 2026-12-20"
    ),
)
def shift_follows_shielding(shift, shielded, bare):
    """A nucleus feels (1 - s) of the field, so the shift in millionths is (s0 - s) / (1 - s0)."""
    return agrees(shift, (bare - shielded) / (1 - bare) * 10**6)


# B of carbon monoxide in its lowest swing level, v = 0, where the measured
# lines start.
_B0 = level_constant(co_turn, co_turn_loss)


# Reduced masses of HCl and DCl, and B of HCl in the levels v = 0 and v = 1, for
# the theorems.
_mu_hcl = reduced_mass(atom_mass(_HYDROGEN), atom_mass(_CHLORINE))
_mu_dcl = reduced_mass(atom_mass(_DEUTERIUM), atom_mass(_CHLORINE))
_B0 = level_constant(co_turn, co_turn_loss)
_hcl_B0 = level_constant(hcl_turn, hcl_turn_loss)
_hcl_B1 = level_constant(hcl_turn, hcl_turn_loss, 1)


@theorem
def carbon_monoxide_turns_at_the_measured_microwave_lines():
    """The four measured lines, J = 1-0 to 4-3, are 2 B (J + 1) less the stretch, to a millionth."""
    # Each line, from MHz to waves per length, and the gap between levels, both
    # meet the law.
    return all(
        rotation_lines_are_two_b_apart(line / _c, _B0, co_stretch, j)
        and rotation_lines_are_two_b_apart(rotation_line(_B0, co_stretch, j), _B0, co_stretch, j)
        for j, line in enumerate(co_lines)
    )


@theorem
def the_next_term_of_the_turning_is_small_where_the_law_is_asked():
    """With the measured next constant of carbon monoxide it is a quarter of a millionth of the
    line at J = 12, the last that the range lets in, and 1.7 millionths at J = 20.

    The four measured lines reach only J = 3. Hydrogen chloride, with D near 5.3e-4 per centimetre
    (4 B^3 / we^2, the rule of Kratzer), is out of the range from J = 3.
    """

    def share(j):
        """The next term of the turning at J, in millionths of the line, with
        the measured H."""
        next_term = _co_next * (((j + 1) * (j + 2)) ** 3 - (j * (j + 1)) ** 3)
        return next_term / rotation_line(_B0, co_stretch, j) * 10**6

    def asked(b, d, j):
        """Whether the range of the law lets in the line from J to J + 1 for
        this B and D."""
        return rotation_lines_are_two_b_apart.applies(rotation_line(b, d, j), b, d, j)

    hcl_stretch = 4 * _hcl_B0**3 / hcl_swing**2

    # The range stops CO after J = 12 and HCl after J = 2; the stand-in D^2 / B
    # is 3 to 4 times H.
    return (
        asked(_B0, co_stretch, 12)
        and not asked(_B0, co_stretch, 13)
        and share(12) < exact("0.3")
        and exact("1.6") < share(20) < exact("1.9")
        and 3 * _co_next < co_stretch**2 / _B0 < 4 * _co_next
        and asked(_hcl_B0, hcl_stretch, 2)
        and not asked(_hcl_B0, hcl_stretch, 3)
    )


@theorem
def leaving_out_the_stretch_or_a_factor_of_two_is_caught():
    """Without 4 D (J + 1)^3 the first line is 6 parts per million off; B alone is off by half."""
    # The first measured line, J = 1-0, turned from a frequency into waves per
    # length.
    line = co_lines[0] / _c
    return not rotation_lines_are_two_b_apart(line, _B0, 0 * co_stretch, 0) and (
        not rotation_lines_are_two_b_apart(line, _B0 / 2, co_stretch, 0)
    )


@theorem
def hydrogen_and_deuterium_chloride_have_one_bond_length():
    """Two measured constants give lengths within 0.003% of each other, so the electrons decide."""
    one = length_from_constant(_mu_hcl, hcl_turn)
    if not agrees(one, hcl_length):  # the table's length was worked out from this B: formula check
        return False

    # The length from DCl's own B is the independent one: it agrees to a
    # ten-thousandth.
    other = length_from_constant(_mu_dcl, dcl_turn)
    return abs(one - other) < one / 10**4


@theorem
def heavier_hydrogen_swings_and_turns_slower_as_mass_says():
    """DCl against HCl: the swing is 0.71722 as large, and the turn 0.51436 as large."""
    # The law must hold both ways round: DCl from HCl, and HCl from DCl.
    args = hcl_swing, hcl_turn, _mu_hcl, dcl_swing, dcl_turn, _mu_dcl
    swapped = dcl_swing, dcl_turn, _mu_dcl, hcl_swing, hcl_turn, _mu_hcl
    return isotopes_scale_with_mass(*args) and isotopes_scale_with_mass(*swapped)


@theorem
def a_photon_joins_turn_levels_that_differ_by_one():
    """The rule for J = 0 to 5 comes from adding spin 1 to J, with parity, in angular_momentum."""
    # For every pair of levels up to J = 5, allowed exactly when J differs by
    # one.
    return all(
        infrared_allowed(1, j, j2) == (abs(j - j2) == 1) for j in range(6) for j2 in range(6)
    )


@theorem
def a_molecule_without_a_dipole_takes_in_no_pure_turn_or_swing():
    """Nitrogen has no dipole, so no line, but its turn still shifts scattered light by two."""
    return not infrared_allowed(0, 0, 1) and raman_allowed(0, 2) and not raman_allowed(0, 1)


@theorem
def scattered_light_shifts_by_two_steps_of_turn():
    """Raman: J to J + 2 and back, never J + 1, and never unshifted (that is Rayleigh)."""
    return all(raman_allowed(j, j2) == (abs(j - j2) == 2) for j in range(6) for j2 in range(6))


@theorem
def raman_stokes_shifts_are_b_times_four_j_plus_six():
    """From the levels: J = 0 gives 6 B, and each next line is 4 B further."""
    # The gap between the rigid levels J + 2 and J meets the law for J = 0 to 7;
    # 4 B for J = 0 does not.
    return all(
        raman_stokes_shift(rotor_level(_B0, 0 * _B0, j + 2) - rotor_level(_B0, 0 * _B0, j), _B0, j)
        for j in range(8)
    ) and not raman_stokes_shift(4 * _B0, _B0, 0)


@theorem
def hydrogen_chloride_lacks_a_line_in_the_middle_of_its_band():
    """The measured R(0) and P(1) of H35Cl lie 41.16 waves per centimetre apart: the missing line.

    The lines are observed (Rank et al., above). The law's other side is the sum 2 (B' + B'') from
    the constants of Huber and Herzberg, 41.14, and they agree within the bounds. The origin
    is the band origin from the constants, we - 2 wexe, which lies between the two lines. It is
    2885.31, and the observed one is near 2885.98: two constants of the swing are not enough for it,
    and the law does not test it closer than that.
    """
    origin = hcl_swing - 2 * hcl_anharmonic
    gap = hcl_r_zero - hcl_p_one
    computed = band_lines(origin, _hcl_B1, _hcl_B0, 0)

    # The law holds, the gap is near 41, the lines from the constants are as far
    # apart within 0.05, and a P(1) moved by 2 waves per centimetre is caught.
    return (
        band_has_no_middle_line(origin, hcl_r_zero, hcl_p_one, _hcl_B1, _hcl_B0)
        and exact("41") * _per_cm < gap < exact("41.5") * _per_cm
        and abs(computed[0] - computed[1] - gap) < quantity("0.05 cm^-1")
        and not band_has_no_middle_line(
            origin, hcl_r_zero, hcl_p_one + 2 * _per_cm, _hcl_B1, _hcl_B0
        )
    )


@theorem
def carbon_monoxide_is_strongest_at_seven_and_hydrogen_chloride_at_three():
    """Room temperature, from raw Boltzmann weights of 61 levels; the formula says 6.8 and 2.6."""
    room = quantity("300 K")
    co, hcl = strongest_line(_B0, room), strongest_line(_hcl_B0, room)

    # The whole J counted from the weights, then the formula's peak, which lies
    # between them.
    return (
        likeliest_level(_B0, room) == 7
        and likeliest_level(_hcl_B0, room) == 3
        and exact("6.5") < co < exact("7.2")
        and exact("2.4") < hcl < exact("3")
    )


@theorem
def the_strongest_line_formula_refuses_cold_gas_and_holds_at_the_edge():
    """At 50 K, kT is 4.8 hcB for HCl and the formula is 16% off, so it is not offered.

    At 160 K, just inside the range (kT = 10.7 hcB), it is 4% off, under the 5% it claims.
    The range is cautious: the formula is still within 9% down to 70 K.
    """
    cold, edge = quantity("50 K"), quantity("160 K")
    return (
        not strongest_line.applies(_hcl_B0, cold)
        and strongest_line.gap(_hcl_B0, cold) > exact("0.1")
        and strongest_line.applies(_hcl_B0, edge)
        and strongest_line.gap(_hcl_B0, edge) < exact("0.05")
    )


@theorem
def too_hot_a_gas_and_a_turn_constant_of_zero_or_less_are_outside_the_range():
    """At 8000 hcB the peak is at J = 63, past the 61 levels, and the range stops before it."""
    hot = 8000 * _h * _c * _B0 / _k
    return (
        not strongest_line.applies(_B0, hot)
        and not strongest_line.applies(0 * _B0, quantity("300 K"))
        and not strongest_line.applies(-_B0, quantity("300 K"))
        and not strongest_line.applies(_B0, quantity("-300 K"))
    )


@theorem
def a_turn_that_is_not_a_whole_number_from_zero_and_a_mass_of_zero_are_refused():
    """J = -1 gave a line, and a mass of zero a bare division; each is refused with its reason."""
    refused = 0
    for ask in (
        lambda: rotation_lines_are_two_b_apart(_B0, _B0, co_stretch, -1),
        lambda: rotation_lines_are_two_b_apart(_B0, _B0, co_stretch, 30),
        lambda: band_lines(_B0, _B0, _B0, -1),
        lambda: level_constant(co_turn, co_turn_loss, 200),
        lambda: likeliest_level(_B0, quantity("-1 K")),
        lambda: likeliest_level(_B0, quantity("0 K")),
        lambda: shift_follows_shielding(shifts["chloroform"], exact("1/100000"), exact(1)),
        lambda: raman_stokes_shift(_B0, _B0, exact("1/2")),
        lambda: reduced_mass(0 * atom_mass(_HYDROGEN), atom_mass(_CHLORINE)),
        lambda: well_depth(co_swing, 0 * co_anharmonic),
        lambda: shift_in_ppm(_B0, 0 * _B0),
    ):
        try:
            ask()
        except ChemError as error:
            refused += any(
                words in str(error)
                for words in ("J must be", "above zero", "does not cover", "under 1")
            )
    return refused == 11


@theorem
def the_morse_curve_gets_carbon_monoxide_to_two_percent_and_hydrogen_chloride_to_fourteen():
    """Dissociation from we and wexe, against heats of formation. The Morse curve is too deep for
    HCl by 14% (2.3% too shallow for CO), because bonds are not Morse curves far from their minimum.

    The well depth De = we^2 / (4 wexe) is from the bottom of the curve. The measured energy is
    from the lowest level, D0, so the zero-point energy we/2 - wexe/4 is taken off first (it
    is 13 kJ/mol for CO and 18 for HCl: comparing De would be wrong by more than the claim)."""
    co = morse_dissociation(co_swing, co_anharmonic) / co_dissociation
    hcl = morse_dissociation(hcl_swing, hcl_anharmonic) / hcl_dissociation
    return exact("0.97") < co < exact("0.98") and exact("1.13") < hcl < exact("1.15")


@theorem
def shifts_are_shares_that_stay_the_same_in_a_bigger_magnet():
    """Each proton is shielded by its own electrons. The offset in hertz doubles with the field.

    The magnets are 4.7 T and 9.4 T, where protons turn near 200 and 400 MHz (magnetic_moments).
    That check is independent (the proton's g factor, from `magnetic_moments`). The shares
    themselves are the definition of a shift run both ways, so they show the algebra and the
    sign, and not that these four molecules have these shielding values.
    """
    reference, offsets = exact("1/100000"), []
    for tesla, megahertz in (("4.7 T", "200 MHz"), ("9.4 T", "400 MHz")):
        field = quantity(tesla)
        base = _moments.resonance(_moments.proton_g, _moments.nuclear_magneton, field)
        if not abs(base - quantity(megahertz)) < quantity("1 MHz"):
            return False
        base, found = quantity(megahertz), []
        for shift in shifts.values():
            shielded = reference - shift.value * (1 - reference) / 10**6
            found.append(agrees(shift_in_ppm(base * (1 - shielded), base * (1 - reference)), shift))
            found.append(shift_follows_shielding(shift, shielded, reference))
        if not all(found):
            return False
        offsets.append(base * (reference - shifts["chloroform"].value * (1 - reference) / 10**6))
    return agrees(offsets[1] / offsets[0], 2)


@theorem
def a_wrong_sign_or_a_wrong_share_is_refused():
    """Chloroform seen as shielded rather than bare, or as 7.26 percent, fails the law."""
    reference = exact("1/100000")
    shift = shifts["chloroform"]
    shielded = reference - shift.value * (1 - reference) / 10**6
    return not shift_follows_shielding(-shift, shielded, reference) and (
        not shift_follows_shielding(shift * 10**4, shielded, reference)
    )


@theorem
def the_morse_levels_put_the_hydrogen_chloride_fundamental_low():
    """The Morse gap is 2885.309 cm^-1, below the measured H35Cl gap by 0.667 cm^-1.

    The residual has a propagated bound under 0.004 cm^-1. The nominal shortfall is 0.023%.

    The Morse inputs come from the 1979 Huber and Herzberg compilation of earlier spectra.
    Rinsland et al. (1993), J. Mol. Spectrosc. 159, 274-278, Table II, measured P(1)
    separately by fitting the absorption line shape. Add the ground-state J = 1 to J = 0
    interval measured by Nolt et al. (1987), in the same table, to remove rotation. Neither
    line position uses the Morse formula. The inputs already describe the same band through
    earlier spectra, so this tests the two-constant truncation on separate observations.
    """
    p_one = measured("2865.097721(20) cm^-1", "rinsland-1993")
    ground_rotation = measured("20.878284(2) cm^-1", "nolt-1987")
    step = _h * _c * hcl_swing
    depth = _h * _c * well_depth(hcl_swing, hcl_anharmonic)
    gap = _semiclassical.morse_transition(0, 1, depth, step) / (_h * _c)
    residual = p_one + ground_rotation - gap
    # Check the direction with the full bounds, then record the size of the residual and its error.
    return (
        residual > 0 * residual
        and quantity("0.664 cm^-1") < _middle(residual) < quantity("0.670 cm^-1")
        and residual.error < quantity("0.004 cm^-1").value
    )


@theorem
def spectral_laws_refuse_turn_constants_and_masses_of_none():
    """A turn constant of none, and a mass of none, are refused and not found wrong."""
    origin = hcl_swing - 2 * hcl_anharmonic
    args = hcl_swing, hcl_turn, _mu_hcl, dcl_swing, dcl_turn, _mu_dcl
    return (
        band_has_no_middle_line.applies(origin, hcl_r_zero, hcl_p_one, _hcl_B1, _hcl_B0)
        and not band_has_no_middle_line.applies(origin, hcl_r_zero, hcl_p_one, 0 * _hcl_B1, _hcl_B0)
        and not band_has_no_middle_line.applies(origin, hcl_r_zero, hcl_p_one, _hcl_B1, 0 * _hcl_B0)
        and isotopes_scale_with_mass.applies(*args)
        and not isotopes_scale_with_mass.applies(*args[:2], 0 * _mu_hcl, *args[3:])
    )


# Fermi resonance: two levels of one symmetry that lie close mix and push each other apart.

_FERMI = "mccluskey-stoker-2006"
# Carbon dioxide's one bend-stretch link and the gap between 1000 and 0200 before they mix, as
# Howard-Lock and Stoicheff give them; one unit in the last digit is assumed, as above.
co2_fermi_link = measured("-51.232(1) cm^-1", _FERMI)
co2_fermi_gap = measured("7.87(1) cm^-1", _FERMI)
# The share of 1000 in the lower state that the source works out from them, a = 0.734.
co2_fermi_mixing = measured("0.734(1)", _FERMI)


def fermi_dyad(first, second, link):
    """The two levels that two linked levels become: their middle, minus and plus
    sqrt(((first - second) / 2)^2 + link^2), the roots of the 2x2 secular determinant."""
    _above_zero(first=first, second=second)
    middle = (first + second) / 2
    reach = sqrt(((first - second) / 2) ** 2 + link**2)
    return middle - reach, middle + reach


def fermi_share(gap, link):
    """How much of its own unperturbed level each of the two mixed states keeps: a^2, with
    a^2 = (1 + |gap| / sqrt(gap^2 + 4 link^2)) / 2. The other state keeps the same amount of the
    other level, and each takes the rest, b^2 = 1 - a^2, from its partner."""
    if gap == 0 * gap and link == 0 * link:
        raise ChemError("with no gap and no link there is nothing to mix")
    return (1 + abs(gap) / sqrt(gap**2 + 4 * link**2)) / 2


def _two_close_levels_above_the_ground(low, high, first, second, link):
    """Both unperturbed levels are above zero, and the link is weaker than their geometric mean,
    first * second > link^2, so that the lower of the two mixed levels stays above the ground
    state."""
    return first > 0 * _per_cm and second > 0 * _per_cm and first * second > link**2


@law(when=_two_close_levels_above_the_ground, source=_FERMI)
def fermi_resonance(low, high, first, second, link):
    """Two vibrational levels of the same symmetry, at first and second before they mix, coupled
    by an anharmonic link W, are seen at the two roots of the 2x2 secular determinant: the middle
    plus and minus sqrt(((first - second) / 2)^2 + W^2). They keep their middle and are pushed
    apart, by more the closer they started.

    It treats only the two levels, so it holds while every other level of that symmetry is far
    away compared with W. A link as strong as the geometric mean of the two levels would push
    the lower one below the ground state: that is no longer two excited levels mixing, and the
    law refuses it. With the constants above it puts carbon dioxide's pair 102.77 waves per
    centimetre apart, against 102.72 seen; the two-level picture is not meant to do better.
    """
    expected_low, expected_high = fermi_dyad(first, second, link)
    return agrees(low, expected_low) and agrees(high, expected_high)


@theorem
def linked_levels_repel_and_the_nearer_state_keeps_most_of_its_level():
    """For any gap d >= 0 and link W, with r^2 = d^2/4 + W^2 and r > 0, the middle plus or
    minus r solves the secular determinant (E1 - E)(E2 - E) = W^2. The share
    (1 + d / (2 r)) / 2 lies between a half and one: the state nearer a level is mostly that
    level, wholly so when the link is zero, and half and half when the levels start together."""
    middle, half = unknown("middle", "cm^-1"), unknown("half gap", "cm^-1")
    link, reach = unknown("link", "cm^-1"), unknown("reach", "cm^-1")
    with given(reach > 0, half >= 0, reach**2 == half**2 + link**2):
        roots = all(
            show((middle + half - level) * (middle - half - level) == link**2)
            for level in (middle + reach, middle - reach)
        )
        share = (1 + half / reach) / 2
        mostly = show(share >= exact("1/2")) and show(share <= 1)
        return roots and mostly


@theorem
def carbon_dioxide_s_stretch_and_double_bend_are_three_quarters_mixed():
    """With Howard-Lock and Stoicheff's link and gap, 1000 starts 7.87 below 0200; the lower
    mixed state, at 1285, is a = 0.734 of 1000 and the upper, at 1388, the same of 0200, as the
    source works out (a^2 about 0.538, nearly half and half). Two levels 1000 cm^-1 apart with
    that link barely mix."""
    share = fermi_share(co2_fermi_gap, co2_fermi_link)
    middle = quantity("1336.77 cm^-1")
    first, second = middle + co2_fermi_gap / 2, middle - co2_fermi_gap / 2
    low, high = fermi_dyad(first, second, co2_fermi_link)
    far = fermi_share(quantity("1000 cm^-1"), co2_fermi_link)
    strong = quantity("2000 cm^-1")
    return (
        agrees(sqrt(share), co2_fermi_mixing)
        and far > exact("0.997")
        and quantity("102.7 cm^-1") < high - low < quantity("102.8 cm^-1")
        and fermi_resonance(low, high, first, second, co2_fermi_link)
        # Unmixed levels are not where the law puts them.
        and not fermi_resonance(second, first, first, second, co2_fermi_link)
        and fermi_resonance.applies(low, high, first, second, co2_fermi_link)
        # A link stronger than the levels themselves would push one below the ground state.
        and not fermi_resonance.applies(low, high, first, second, strong)
    )
