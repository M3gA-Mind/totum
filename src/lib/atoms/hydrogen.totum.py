"""One electron around a nucleus: hydrogen, and ions with a single electron.

A state has three whole quantum numbers: n for the energy, l for the angular momentum, and m
for its direction. Fine structure, which shifts levels by up to about (Z / 137)^2, is ignored.
"""

_constants = use("constants")
_CODATA_2022 = use("sources").codata_2022
_counting = use("counting")
_h, _hbar = _constants.planck, _constants.reduced_planck
_c, _alpha = _constants.speed_of_light, _constants.fine_structure
_isotopes = use("isotopes")
_matter_waves = use("matter_waves")
_particles = use("particles")
_electron = _particles.electron.mass


def _reduced_mass(isotope_):
    """The electron and the nucleus circle each other, which acts like a lighter electron."""
    # The atom's mass includes its electrons; take them off to weigh the bare
    # nucleus.
    nucleus = isotope_.mass - isotope_.protons * _electron
    return _electron * nucleus / (_electron + nucleus)


# The Rydberg energy, about 13.6 eV, is how tightly hydrogen would hold its
# electron if the nucleus did not move. It follows from the electron's mass,
# light's speed, and alpha.
rydberg_energy = _electron * (_c * _alpha) ** 2 / 2

# The Bohr radius, about 0.053 nm, is the size of the lowest orbit in Bohr's
# picture.
bohr_radius = _hbar / (_electron * _c * _alpha)


def state_exists(n, angular, m):
    """Whether these quantum numbers describe a state: n > l >= |m|."""
    _counting.no_truth_values(n=n, angular=angular, m=m)
    return 0 <= abs(m) <= angular < n


def states(n):
    """Every state of one energy level, with both directions of spin."""
    _counting.no_truth_values(n=n)
    return [(n, k, m, s) for k in range(n) for m in range(-k, k + 1) for s in ("up", "down")]


_principal, _charge = unknown("n"), unknown("Z_eff")
_scale, _level_energy = unknown("R", "J"), unknown("energy", "J")


def _coulomb_range(n, charge, scale, energy):
    """The principal number is at least one, with positive charge and Rydberg energy."""
    return n >= 1, charge > 0, scale > 0


def _coulomb_numerator(charge, scale):
    return -scale * charge**2


@law(
    when=_coulomb_range,
    over=(_principal, _charge, _scale, _level_energy),
    source=(
        "OpenStax University Physics, Vol. 3, Ch. 6 Key Equations, "
        "https://openstax.org/books/university-physics-volume-3/pages/6-key-equations"
    ),
    agreement=True,
)
def coulomb_level(n, charge, scale, energy):
    """In a nonrelativistic Coulomb field, n² times the bound energy is -R Z_eff².

    Physical principal numbers are positive integers. The equation extends
    algebraically to real n ≥ 1. A reduced-mass correction can be included in R.
    Certifying the full radial eigenvalue problem, including the boundary conditions
    that give integer n, awaits https://github.com/tinyhumansai/totum/issues/321.
    """
    return n**2 * energy, _coulomb_numerator(charge, scale)


def coulomb_energy(n, charge, scale):
    """Calculate a Coulomb bound energy for a positive integer principal number."""
    _counting.no_truth_values(n=n, charge=charge, scale=scale)
    if not isinstance(n, int) or n < 1:
        raise ChemError("give a positive integer principal number")
    if charge <= 0 or scale <= quantity("0 J"):
        raise ChemError("effective charge and Rydberg energy must be positive")
    return _coulomb_numerator(charge, scale) / n**2


def energy(n, isotope_):
    """The energy of a level. It is negative, because zero means the electron is free."""
    _counting.no_truth_values(n=n)
    # Fine structure grows as (Z / 137)^2; past aluminium it is too big to leave
    # out.
    if isotope_.protons > 13:
        raise ChemError("this nucleus is too heavy to ignore fine structure")

    # A lighter effective electron binds a little less tightly, so the levels
    # shrink with it.
    lighter = _reduced_mass(isotope_) / _electron
    return _coulomb_numerator(isotope_.protons, rydberg_energy * lighter) / n**2


def wavelength(upper, lower, isotope_):
    """The wavelength of the light given off between two levels, in a vacuum."""
    _counting.no_truth_values(upper=upper, lower=lower)
    # A photon carries away the energy lost in falling from the upper level to
    # the lower.
    return _h * _c / (energy(upper, isotope_) - energy(lower, isotope_))


def _a_hydrogen_line(wavelength_, upper, lower, isotope_):
    """The wavelength is above zero, the levels are whole numbers with lower from 1 and upper
    above it, and the nucleus has one proton.
    """
    return (
        wavelength_ > quantity("0 m")
        and isinstance(upper, int)
        and isinstance(lower, int)
        and 1 <= lower < upper
        and isotope_.protons == 1
    )


@law(
    when=_a_hydrogen_line,
    source="OpenStax University Physics Volume 3, §6.4, Bohr's Model of the Hydrogen Atom",
)
def rydberg_formula(wavelength_, upper, lower, isotope_):
    """The spectrum follows the difference of two inverse squares.

    Approximate: fine structure shifts and splits lines by about one part in 100 000.
    """
    # A margin of one part in 50 000 leaves room for fine structure, and no
    # more.
    expected = wavelength(upper, lower, isotope_)
    return abs(wavelength_ - expected) < expected / 50_000


@law(
    always=(
        "The electric-dipole selection rule requires the orbital quantum number to change by "
        "one and the magnetic quantum number by at most one."
    ),
    source=(
        "Tong, Applications of Quantum Mechanics (Cambridge Part II lecture notes, Lent "
        "2017), section 8.3.3, Selection Rules: for an electric-dipole transition the "
        "matrix element vanishes unless the orbital quantum number changes by one "
        "(Delta l = +-1) and the magnetic quantum number changes by 0 (light polarised "
        "along z) or +-1 (transverse), derived from [L_z, z] = 0 and [L_z, x +- iy] = "
        "+-hbar (x +- iy). OpenStax University Physics Volume 3, §8.5, Atomic Spectra "
        "and X-rays, Eq. 8.37 gives Delta l = +-1 alone"
    ),
)
def allowed_transition(before, after):
    """Check allowed changes in (n, l, m) for an electric-dipole transition."""
    return (
        state_exists(*before)
        and state_exists(*after)
        and abs(before[1] - after[1]) == 1
        and abs(before[2] - after[2]) <= 1
    )


# Hydrogen-1, one proton and one electron, the case every theorem below checks
# first.
_hydrogen = _isotopes.isotope(H, 1)


@theorem
def the_rydberg_constant_follows():
    """CODATA 2022 lists it as a measured constant of its own."""
    # The Rydberg constant is the Rydberg energy written as an inverse
    # wavelength.
    found = rydberg_energy / (_h * _c)
    return agrees(found, measured("10973731.568157(12) m^-1", _CODATA_2022))


@theorem
def the_bohr_radius_follows():
    """The size of the hydrogen atom follows from constants measured in other
    ways."""
    return agrees(bohr_radius, _constants.bohr_radius_codata)


@theorem
def orbits_hold_whole_waves():
    """In Bohr's picture, level n holds n waves of `matter_waves` around a circle."""

    def fits(n):
        """Whether n matter waves of the electron fit around orbit n."""
        # In Bohr's picture, orbit n has radius n^2 times the Bohr radius and
        # speed c alpha / n.
        around, speed = 2 * pi * n**2 * bohr_radius, _c * _alpha / n
        return agrees(around, n * _matter_waves.wavelength(_electron * speed))

    return all(fits(n) for n in (1, 2, 3))


@theorem
def taking_the_electron_away_costs_13_6_electronvolts():
    """Freeing the electron of hydrogen costs 13.598 eV, as measured.

    This is the energy the Rydberg formula gives for the lowest level.
    """
    return abs(-energy(1, _hydrogen) - quantity("13.598 eV")) < quantity("0.001 eV")


@theorem
def hydrogen_glows_red_at_656_nanometres():
    """The line H-alpha, at 656.46 nm in a vacuum."""
    return rydberg_formula(quantity("656.46 nm"), 3, 2, _hydrogen)


@theorem
def deuterium_glows_at_a_slightly_shorter_wavelength():
    """Deuterium's heavier nucleus moves less, so its red line is 0.179 nm
    shorter.

    The levels depend a little on the mass of the nucleus, not only on its
    charge.
    """
    gap = wavelength(3, 2, _hydrogen) - wavelength(3, 2, _isotopes.isotope(H, 2))
    return abs(gap - quantity("0.179 nm")) < quantity("0.001 nm")


@theorem
def a_level_holds_twice_n_squared_electrons():
    """Level n has n^2 orbits, each with room for two spins: 2, 8, 18, 32, and
    so on."""
    return all(len(states(n)) == 2 * n**2 for n in range(1, 8))


@theorem
def the_second_s_state_cannot_fall_by_one_photon():
    """An electron in 2s cannot reach 1s by giving off one photon, but one in 2p
    can.

    That is why the 2s state lasts so long: l must change by one in each jump.
    """
    return allowed_transition((2, 1, 0), (1, 0, 0)) and not allowed_transition((2, 0, 0), (1, 0, 0))


@theorem
def a_helium_ion_holds_its_electron_four_times_as_tightly():
    """Two protons count squared. Measured: 54.418 eV."""
    # Energy grows as the square of the protons, so level 1 lies four times
    # deeper than level 2 in helium, just as in hydrogen.
    helium = _isotopes.isotope(He, 4)
    return abs(-energy(1, helium) - quantity("54.418 eV")) < quantity("0.003 eV") and agrees(
        energy(2, helium) * 4, energy(1, helium)
    )


@theorem
def only_the_lines_of_a_hydrogen_atom_are_covered():
    """Fine structure is one part in 100 000 for one proton only. He+ and non-lines are refused."""
    helium = _isotopes.isotope(He, 4)
    line = quantity("656.46 nm")
    return rydberg_formula.applies(line, 3, 2, _hydrogen) and not any(
        rydberg_formula.applies(*case)
        for case in (
            (line, 3, 2, helium),
            (line, 2, 2, _hydrogen),
            (line, 3, 0, _hydrogen),
            (quantity("0 m"), 3, 2, _hydrogen),
        )
    )


@theorem
def a_line_that_is_slightly_off_is_not_hydrogen():
    """Nor may a photon change l by more than one, or leave it as it was."""
    steep = ((3, 2, 2), (1, 0, 0)), ((3, 2, 2), (2, 1, 0))
    return not rydberg_formula(quantity("656.3 nm"), 3, 2, _hydrogen) and not any(
        allowed_transition(*case) for case in steep
    )


def _central_field_point(radius, orbital, potential, energy, radial, curvature):
    """The radius is positive and the orbital angular momentum is nonnegative."""
    return radius > 0, orbital >= 0


@law(
    when=_central_field_point,
    over=tuple(unknown(name) for name in ("r", "l", "V", "E", "u", "u_second")),
    source="Zwiebach, MIT 8.04, Lectures 20-21, equation (4.6)",
)
def central_field_radial(radius, orbital, potential, energy, radial, curvature):
    """The radial Schrödinger equation for u = rR in a spin-independent central field.

    Use atomic units based on the electron's effective mass. Pass the local
    potential V(r) and the value and second derivative of u at r. The centrifugal
    term depends on l but not on its projection. Bound-state boundary conditions
    still have to be imposed on the radial function.
    https://ocw.mit.edu/courses/8-04-quantum-physics-i-spring-2016/d1dbe77bd49b6a2eab52401dba351f64_MIT8_04S16_LecNotes20_21.pdf
    """
    return -(radius**2) * curvature + orbital * (orbital + 1) * radial == (
        2 * radius**2 * (energy - potential) * radial
    )


@theorem
def the_hydrogen_one_s_radial_function_satisfies_the_central_field():
    """For u = r exp(-r) and V = -1/r the radial equation gives E = -1/2.

    Cancel the common exponential from u and its second derivative at each radius.
    """
    return all(
        central_field_radial(r, 0, -1 / r, -1 / 2, r, r - 2) for r in (1, 2, 3)
    ) and not central_field_radial.applies(0, 0, 0, 0, 0, 0)
