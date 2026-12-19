"""The small splittings inside the levels of hydrogen, in four layers.

    gross structure      energies go as 1 / n^2                        10 eV
    fine structure       the electron's spin and speed (Dirac)         0.0001 eV
    Lamb shift           photons that come and go in empty space       0.00001 eV
    hyperfine structure  the magnetism of the nucleus                  0.00001 eV

Each layer is about a factor of alpha^2 or alpha^3 below the first. A level is named by n, l,
and j, where j is the total angular momentum of the electron with its spin.
"""

_angular = use("angular_momentum")
_constants = use("constants")
_CODATA_2022 = use("sources").codata_2022
_counting = use("counting")
_alpha, _c = _constants.fine_structure, _constants.speed_of_light
_planck, _hbar = _constants.planck, _constants.reduced_planck
_dirac = use("dirac")
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_moments = use("magnetic_moments")
_particles = use("particles")
_electron, _proton = _particles.electron.mass, _particles.proton.mass

# The electron's rest energy, m c^2, about 511 keV: the unit in which these
# corrections are sized.
_rest = _electron * _c**2
_half = exact("1/2")

# How much the electron's mass is lowered by the motion of the proton.
_reduced = 1 / (1 + _electron / _proton)

# The charge radius of the proton, under a femtometre. Its size moves s levels a
# little.
proton_radius = measured("8.4075(64)e-16 m", _CODATA_2022)

# Bethe's logarithms: an average over every level that a photon can lend the electron to, for
# (n, l). Known to many more digits (Drake and Swainson, Phys. Rev. A 41, 1243, 1990).
BETHE = {(1, 0): exact("2.984128556"), (2, 0): exact("2.811769893"), (2, 1): exact("-0.030016709")}


def fine_energy(n, j, protons=1):
    """The energy of a level from the Dirac equation, with the motion of the nucleus."""
    _counting.no_truth_values(n=n, protons=protons)
    # Dirac's equation gives the whole energy as a share of m c^2; the rest
    # energy is taken off.
    return _rest * _reduced * (_dirac.bound_energy(n, j, protons * _alpha) - 1)


def spin_orbit_gap(n, angular):
    """The gap between j = l + 1/2 and j = l - 1/2, from the spin feeling its own orbit.

    Seen from the electron, the proton circles it and makes a magnetic field. The gap includes
    the extra magnetism of the electron, which the Dirac equation lacks. One unit is taken off,
    because the electron's own frame turns as it goes around (Thomas).
    """
    _counting.no_truth_values(n=n, angular=angular)
    if angular < 1:
        raise ChemError("a level with l = 0 has no orbit for the spin to feel")
    # <1 / r^3> in units of the Bohr radius, and the change in l . s between the two.
    closeness = 1 / (n**3 * angular * (angular + _half) * (angular + 1))
    links = [_angular.dot(exact(angular), _half, angular + side) for side in (_half, -_half)]

    # The electron's g is a little over 2; Dirac's equation alone gives
    # exactly 2.
    boost = _moments.electron_g / _reduced - 1
    return _rest * _alpha**4 / 2 * closeness * (links[0] - links[1]) * boost * _reduced**3


def lamb_energy(n, angular):
    """How far a level moves because the electron gives out photons and takes them back.

    This is the leading order for j = 1/2, with the next order and the size of the proton for
    l = 0. What is left out is below 1 MHz for n = 2.
    """
    _counting.no_truth_values(n=n, angular=angular)
    # The Lamb shift is of order alpha^5 m c^2, and falls as 1 / n^3.
    scale = _alpha**5 * _rest / (pi * n**3) * _reduced**3
    cloud = -exact("4/3") * BETHE[n, angular]
    if angular:
        # An electron that keeps away from the proton only feels its extra magnetism.
        return scale * (cloud - exact("1/6"))

    # An s electron is found at the proton, so it feels the photons it gives and
    # takes back.
    shaking = exact("4/3") * log(1 / (_reduced * _alpha**2)) + exact("10/9") + cloud
    hiding = exact("-4/15")  # Pairs of electrons and positrons screen the proton (Uehling).

    # The next order in alpha, for an electron close to the proton.
    close = 4 * pi * _alpha * (exact("139/128") + exact("5/192") - log(2) / 2)

    # A proton with a size pulls a little less on an s electron inside it, which
    # lifts the level.
    spread = exact("2/3") * _alpha**4 * _rest * _reduced**3 / n**3
    size = spread * (proton_radius * _electron * _c / _hbar) ** 2
    return scale * (shaking + hiding + close) + size


def hyperfine_gap(n=1):
    """The gap between the spins of electron and proton being alike and opposite, for l = 0."""
    _counting.no_truth_values(n=n)
    magnets = _moments.electron_g / 2 * _moments.proton_g
    return exact("4/3") * _alpha**4 * _rest * magnets * _electron / _proton * _reduced**3 / n**3


def lande_factor(angular, spin, j):
    """How strongly a level with both orbit and spin splits in a weak magnetic field.

    The spin counts twice, and each part only as far as it points along the total.
    """
    whole = j * (j + 1)
    orbit = (whole + angular * (angular + 1) - spin * (spin + 1)) / (2 * whole)
    return orbit + 2 * (1 - orbit)


def sublevels(angular, spin, j, field):
    """The energies of the 2j + 1 levels that a weak magnetic field splits a level into."""
    g = lande_factor(angular, spin, j)
    return [
        _moments.level_energy(-g, _moments.bohr_magneton, m, field) for m in _angular.directions(j)
    ]


def _light(gap, n, j, protons):
    """The nucleus has at most 10 protons."""
    _counting.no_truth_values(n=n, protons=protons)
    return protons <= 10


@law(when=_light)
def fine_structure_rule(shift, n, j, protons):
    """Relativity lowers a level by E (Z alpha)^2 / n^2 (n / (j + 1/2) - 3/4).

    It depends on j but not on l, so 2s and 2p with the same j would coincide. Approximate: the
    next term is smaller again by about (Z alpha)^2.
    """
    # Z alpha measures how fast the electron moves, as a share of the speed of
    # light.
    strength = protons * _alpha
    gross = -_rest * _reduced * strength**2 / (2 * n**2)
    expected = gross * strength**2 / n**2 * (n / (j + _half) - exact("3/4"))

    # The rule is the first term of a series; the margin of 1 in 50 leaves room
    # for the next.
    return abs(shift - expected) < abs(expected) / 50


@theorem
def the_equation_of_dirac_gives_the_rule():
    """Take the gross energy off Dirac's, and what is left follows the rule."""

    def holds(n, j, protons):
        """Whether the part of Dirac's energy beyond the gross energy follows
        the rule."""
        gross = -_rest * _reduced * (protons * _alpha) ** 2 / (2 * n**2)
        return fine_structure_rule(fine_energy(n, j, protons) - gross, n, j, protons)

    # Levels as (n, j), from 1s to 3d(5/2), for hydrogen and for neon left with
    # one electron.
    cases = ((1, _half), (2, _half), (2, 3 * _half), (3, 5 * _half))
    return all(holds(n, j, z) for n, j in cases for z in (1, 10))


@theorem
def the_gross_energy_is_that_of_hydrogen():
    """The four-digit agreement with `hydrogen` leaves room for the fine structure."""
    plain = _hydrogen.energy(1, _isotopes.isotope(H, 1))
    return abs(fine_energy(1, _half) / plain - 1) < exact("0.00002")


@theorem
def the_spin_of_the_electron_splits_2p_by_10969_megahertz():
    """The Dirac equation alone gives 10 943. The extra magnetism from photons makes it right."""
    found = spin_orbit_gap(2, 1) / _planck

    # Dirac's own gap between 2p(3/2) and 2p(1/2), without the electron's extra
    # magnetism.
    bare = (fine_energy(2, 3 * _half) - fine_energy(2, _half)) / _planck

    # 10 969 MHz is the gap quoted for hydrogen's 2p levels.
    return abs(found - quantity("10969 MHz")) < quantity("3 MHz") and abs(
        bare - quantity("10943 MHz")
    ) < quantity("6 MHz")


@theorem
def empty_space_lifts_2s_above_2p():
    """Dirac's levels coincide. Lamb and Retherford found a gap of 1057.83 MHz in 1947."""
    seen = measured("1057.8298(32) MHz", "Bezginov et al., Science 365, 1007 (2019)")
    found = (lamb_energy(2, 0) - lamb_energy(2, 1)) / _planck
    return abs(found - seen) < quantity("1 MHz")


@theorem
def the_lowest_level_moves_by_about_8173_megahertz():
    """The shift grows as 1 / n^3, so it is largest here."""
    return abs(lamb_energy(1, 0) / _planck - quantity("8173 MHz")) < quantity("10 MHz")


@theorem
def hydrogen_hums_at_21_centimetres():
    """The spins flip at 1420.4058 MHz, which maps the gas between the stars.

    The formula is right to 5 parts in 100 000. The rest is the inside of the proton.
    """
    # The frequency of the hydrogen line, measured to 13 digits.
    seen = quantity("1420.4057517667 MHz")
    found = hyperfine_gap() / _planck

    # A wave at this frequency is 21.1 cm long, which gives the line its common
    # name.
    wavelength = _c / found
    return abs(found / seen - 1) < exact("6e-5") and abs(
        wavelength - quantity("21.106 cm")
    ) < quantity("0.002 cm")


@theorem
def sodium_light_splits_into_ten_lines():
    """The famous pair: from 3p(3/2) and 3p(1/2) down to 3s(1/2), in a weak field.

    The factors are 4/3, 2/3, and 2. Each line changes m by at most one.
    """
    # The factor g = 1 + (j(j+1) - l(l+1) + s(s+1)) / (2 j(j+1)) for 3p(3/2),
    # 3p(1/2), and 3s(1/2).
    one, zero = exact(1), exact(0)
    factors = [lande_factor(*x) for x in ((one, _half, 3 * _half), (one, _half, _half))]
    lower = lande_factor(zero, _half, _half)

    # Each line's shift is the upper level's g m less the lower level's g m, in
    # Bohr magnetons.
    lines = [
        factors[k] * m - lower * n
        for k, j in enumerate((3 * _half, _half))
        for m in _angular.directions(j)
        for n in _angular.directions(_half)
        if abs(m - n) <= 1
    ]
    return factors == [exact("4/3"), exact("2/3")] and lower == 2 and len(lines) == 10


@theorem
def without_spin_every_line_splits_into_three():
    """This is what Zeeman first expected, and what atoms with paired spins show."""
    # A d level (l = 2) falling to a p level (l = 1), with no spin: g = 1 for
    # both.
    one, two, zero = exact(1), exact(2), exact(0)
    high, low = lande_factor(two, zero, two), lande_factor(one, zero, one)
    shifts = {
        high * m - low * n
        for m in _angular.directions(two)
        for n in _angular.directions(one)
        if abs(m - n) <= 1
    }
    return shifts == {-1, 0, 1}


@theorem
def a_field_spreads_a_level_evenly_about_its_middle():
    """A weak field splits 2p(3/2) into four levels, evenly spaced, with their
    middle where the level was. The step is the Lande factor 4/3 times the Bohr
    magneton times the field.
    """
    energies = sublevels(exact(1), _half, 3 * _half, quantity("0.1 T"))
    gap = energies[0] - energies[1]
    return (
        len(energies) == 4
        and agrees(sum(energies), 0 * gap)
        and _moments.levels_split_evenly(
            gap, exact("4/3"), _moments.bohr_magneton, quantity("0.1 T")
        )
    )


@theorem
def heavy_atoms_need_the_full_equation():
    """For gold, with 79 protons, the next term is no longer small."""
    return not fine_structure_rule.applies(quantity("1 eV"), 1, _half, 79)
