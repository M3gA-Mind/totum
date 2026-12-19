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
    return -rydberg_energy * lighter * isotope_.protons**2 / n**2


def wavelength(upper, lower, isotope_):
    """The wavelength of the light given off between two levels, in a vacuum."""
    _counting.no_truth_values(upper=upper, lower=lower)
    # A photon carries away the energy lost in falling from the upper level to
    # the lower.
    return _h * _c / (energy(upper, isotope_) - energy(lower, isotope_))


@law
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
    )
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
    return agrees(bohr_radius, measured("5.29177210544(82)e-11 m", _CODATA_2022))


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
def a_line_that_is_slightly_off_is_not_hydrogen():
    """Nor may a photon change l by more than one, or leave it as it was."""
    steep = ((3, 2, 2), (1, 0, 0)), ((3, 2, 2), (2, 1, 0))
    return not rydberg_formula(quantity("656.3 nm"), 3, 2, _hydrogen) and not any(
        allowed_transition(*case) for case in steep
    )
