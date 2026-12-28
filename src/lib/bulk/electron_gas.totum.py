"""A gas of electrons with the same density everywhere, held by a smooth positive background.

It is the simplest matter in which electrons push each other, and a fair picture of the outer
electrons in a simple metal. One number describes it: `spacing`, the radius of the ball that
holds one electron on average, in Bohr radii. Energies are per electron, in hartrees. A part
`up` of twice the electrons has spin up, and a part `down` has spin down: 1 and 1 if all are in
pairs, and 2 and 0 if all spins are equal.

Three things make up the energy. Electrons fill the lowest waves, so they move (Fermi). Those
with equal spins keep apart, because they cannot share a place (exchange). Both are exact here.
And all of them dodge each other from moment to moment (correlation), for which no formula is
known. It was followed on a computer for a few densities (Ceperley and Alder, 1980), and a
formula that has the right limits was laid through the results (Perdew and Wang, 1992).

However the electrons push each other, the sphere of filled waves keeps the volume it has for
free electrons, so it still counts them all (Luttinger, 1960).

A sheet of the gas, squeezed flat, has a plasmon whose frequency grows as the square root of
its wave number (Stern, 1967).

The formulas take numbers, series from `calculus`, and columns from `columns`. `density_functionals`
uses them for molecules, as if each small piece of a cloud were a piece of this gas.
"""

use("sources")

_calculus = use("calculus")
_columns = use("columns")
_constants = use("constants")
_hydrogen = use("hydrogen")
_identical = use("identical_particles")
_particles = use("particles")
_solids = use("solids")
_cube_root, _log, _root = _columns.cube_root, _columns.logarithm, _columns.root

# The hartree, the unit of energy here: twice the energy that frees the electron
# of hydrogen. A rydberg is half of one.
hartree = 2 * _hydrogen.rydberg_energy
rydberg = exact("1/2")

# The wave number of the highest filled wave, times the spacing, if all spins are in pairs.
_HIGHEST = exp(log(9 * pi / 4) / 3)

# For spins in pairs: the energy of motion times the spacing squared, which is
# 3/5 of the highest energy, and the energy of exchange times the spacing.
_MOTION = 3 * _HIGHEST**2 / 10
_EXCHANGE = -3 * _HIGHEST / (4 * pi)


def _below_zero(x):
    """Whether a number is certainly below zero, whatever its error."""
    return x.value + x.error < 0 if isinstance(x, Quantity) else x < 0


def _check(up, down):
    """Refuse what are no parts of two spins. Columns and series are taken as they are."""
    if up is None or down is None:
        raise ChemError("give the parts of both spins or of none, such as 1, 1")
    if all(isinstance(x, int | type(exact(1)) | Quantity) for x in (up, down)):
        over = up + down - 2
        if any(map(_below_zero, (up, down, over, -over))):
            raise ChemError(
                "the parts of both spins are from 0 to 2 and add up to 2, such as 1, 1 for pairs; "
                f"these are {up} and {down}"
            )


def _to_the_four_thirds(part):
    """Zero has no slope of its cube root, and needs none."""
    nothing = isinstance(part, int | type(exact(1))) and part == 0
    return part if nothing else part * _cube_root(part)


def spread(up, down):
    """How far the spins are from being in pairs, from 0 to 1, as exchange sees it."""
    _check(up, down)

    # The sum below is 2 for spins in pairs, and 2 to the 4/3 when all spins are
    # equal.
    pairs = exp(4 * log(2) / 3) - 2
    return (_to_the_four_thirds(up) + _to_the_four_thirds(down) - 2) / pairs


def motion(spacing, up=1, down=1):
    """The energy of motion. Each spin fills its own waves, up to a highest one (Fermi)."""
    _check(up, down)
    if up == down == 1:
        return _MOTION / spacing**2

    # The highest wave of each spin grows as the cube root of its part, and its
    # energy as 5/3.
    return _MOTION / spacing**2 * (_five_thirds(up) + _five_thirds(down)) / 2


def _five_thirds(part):
    """A part raised to the power 5/3, with zero left as it is."""
    return part if part == 0 else part * _cube_root(part) ** 2


def exchange(spacing, up=None, down=None):
    """What electrons of equal spin gain by keeping apart (Dirac, 1930)."""
    paired = _EXCHANGE / spacing
    if up is None and down is None:
        return paired
    _check(up, down)
    return paired * (_to_the_four_thirds(up) + _to_the_four_thirds(down)) / 2


# Perdew and Wang, Phys. Rev. B 45, 13244 (1992), fitted these to the results of Ceperley and
# Alder: for spins in pairs, for equal spins, and for how stiff the pairs are (with a minus sign).
# The first number of each row has the digits that the authors later used in their own program,
# as in `lda_c_pw_modified_params` of Libxc.
_FITTED = [
    [exact(x) for x in row.split()]
    for row in (
        "0.0310907 0.21370 7.5957 3.5876 1.6382 0.49294",
        "0.01554535 0.20548 14.1189 6.1977 3.3662 0.62517",
        "0.0168869 0.11125 10.357 3.6231 0.88026 0.49671",
    )
]

# The curvature of `spread` where the spins are in pairs, which scales how stiff
# the pairs are.
_STIFF = 4 / (9 * (exp(log(2) / 3) - 1))


def _fitted(x, spacing, row):
    """The formula of Perdew and Wang, with `x` the square root of the spacing."""
    # A row holds a scale, a slope in the spacing, and four numbers of a series
    # in its root.
    a, slow, *four = row
    below = 2 * a * x * (four[0] + x * (four[1] + x * (four[2] + x * four[3])))
    return -2 * a * (1 + slow * spacing) * _log(1 + 1 / below)


def correlation(spacing, up=None, down=None):
    """What electrons gain by dodging each other, from the fit."""
    x = _root(spacing)
    paired = _fitted(x, spacing, _FITTED[0])
    if up is None and down is None:
        return paired
    _check(up, down)
    equal, stiff = (_fitted(x, spacing, row) for row in _FITTED[1:])

    # Between pairs and equal spins, the fit blends the two, through how stiff
    # the pairs are.
    far, fourth = spread(up, down), ((up - down) / 2) ** 4
    return paired - stiff * far * (1 - fourth) / _STIFF + (equal - paired) * far * fourth


def energy(spacing, up=1, down=1):
    """All of it for one electron."""
    if up == down == 1:
        return motion(spacing) + exchange(spacing) + correlation(spacing)
    return motion(spacing, up, down) + exchange(spacing, up, down) + correlation(spacing, up, down)


def spacing_in(density):
    """The spacing in Bohr radii at a density, such as electrons per cubic metre."""
    if not isinstance(density, Quantity) or density.dimension != quantity("1 m^-3").dimension:
        raise ChemError(f"a density is a number per volume, such as '2.5e28 m^-3', not {density}")

    # Each electron has a ball of volume 1 / density, and the spacing is its
    # radius.
    return exp(log(3 / (4 * pi * density * _hydrogen.bohr_radius**3)) / 3)


def _fluid(spacing, simulated, up=1, down=1):
    """The spacing is at most 100 Bohr radii. At about that, electrons settle into a crystal."""
    return 0 < spacing <= 100


@law(
    when=_fluid,
    fitted_on=(
        "Ceperley and Alder, Phys. Rev. Lett. 45, 566 (1980), table I, "
        "doi:10.1103/PhysRevLett.45.566; the formulas are the fit of Perdew and Wang, Phys. "
        "Rev. B 45, 13244 (1992)"
    ),
)
def matches_simulation(spacing, simulated, up=1, down=1):
    """The formulas give the energy that electrons have when followed one by one.

    To within three times the error printed for each, from 0.0000075 to 0.0015 hartrees. The fit
    was made to these simulations, so this tests the fit, the motion, and the exchange, and not
    nature.
    """
    # `within` allows no deviation. It says how large such errors may be, as `agrees` refuses those
    # over a tenth of the energy, and near a spacing of 2 the energy passes through zero.
    return agrees(energy(spacing, up, down), simulated, within=exact("0.002"))


# Ceperley and Alder, Phys. Rev. Lett. 45, 566 (1980), table I (read from the report LBL-10813):
# the energy in rydbergs at each spacing, for spins in pairs and for equal spins.
_simulated = {
    1: ("1.174(1)", None),
    2: ("0.0041(4)", "0.2517(6)"),
    5: ("-0.1512(1)", "-0.1214(2)"),
    10: ("-0.10675(5)", "-0.1013(1)"),
    20: ("-0.06329(3)", "-0.06251(3)"),
    50: ("-0.02884(1)", "-0.02878(2)"),
    100: ("-0.015321(5)", "-0.015340(5)"),
}


@theorem
def simulated_electrons_have_this_energy():
    """At seven densities with paired spins, and at six with equal ones."""
    return all(
        matches_simulation(exact(spacing), measured(found, "ceperley-alder-1980") * rydberg, *parts)
        for spacing, row in _simulated.items()
        for found, parts in zip(row, ((1, 1), (2, 0)), strict=True)
        if found
    )


@theorem
def thin_gases_freeze_and_are_refused():
    """Beyond a spacing of 100, electrons sit still in a crystal (Wigner)."""
    case = measured("-0.008007(3)", "ceperley-alder-1980") * rydberg
    return not matches_simulation.applies(exact(200), case) and (
        matches_simulation.applies(exact(1), case)
    )


@theorem
def the_highest_energy_is_that_of_fermions():
    """The average over a filled ball of waves is 3/5 of the highest one."""
    spacing = exact(4)

    # One electron in each ball of this radius, so its density is one over its
    # volume.
    ball = 4 * pi * (spacing * _hydrogen.bohr_radius) ** 3 / 3
    highest = _identical.fermi_energy(1 / ball, _particles.electron.mass)
    return agrees(motion(spacing) * hartree, 3 * highest / 5)


@theorem
def exchange_follows_from_filled_waves():
    """An electron gains k/pi times F, with F from how far its wave is from all other filled ones.

    At a part x of the highest wave number k, F = 1/2 + (1 - x^2) / (4 x) log((1 + x) / (1 - x)).
    The logarithm is a series, so the average over the filled ball is 1/2 plus three times the
    sum of 1 / ((2 j + 1) (2 j + 3) (2 j + 5)). Each term is the difference of two neighbours in
    1 / (4 (2 j + 1) (2 j + 3)), so the rest of the sum is known exactly: the average is 3/4.
    """
    # Fifty terms of the series, then the rest of it, which is known exactly.
    terms = 50
    part = sum(exact(1) / ((2 * j + 1) * (2 * j + 3) * (2 * j + 5)) for j in range(terms))
    rest = exact(1) / (4 * (2 * terms + 1) * (2 * terms + 3))
    average = exact("1/2") + 3 * (part + rest)

    # Each pair of electrons counts once, which is the factor of one half.
    spacing = exact(3)
    return average == exact("3/4") and (
        agrees(exchange(spacing), -(_HIGHEST / spacing) / pi * average)
    )


@theorem
def dense_gases_follow_the_exact_limit():
    """When electrons are close, correlation is 0.031091 log(spacing) - 0.0466.

    The first number is (1 - log 2) / pi^2 (Gell-Mann and Brueckner, 1957), and the second is
    quoted with it by Perdew, Burke, and Ernzerhof (1996).
    """
    # A spacing of a hundred-thousandth of a Bohr radius: far denser than any
    # matter.
    spacing = exact("1e-5")
    limit = (1 - log(2)) / pi**2 * log(spacing) - exact("0.0466")
    return abs(correlation(spacing) - limit) < exact("0.0002")


@theorem
def equal_spins_gain_half_as_much_by_dodging():
    """They already keep apart. The fit has half the energy in the dense limit, and at 1 too."""
    ratio = correlation(exact(1), 2, 0) / correlation(exact(1))
    return exact("0.5") < ratio < exact("0.55")


@theorem
def dodging_keeps_metals_from_being_magnets():
    """With exchange alone, all spins of a gas with a spacing over 5.5 would point the same way.

    Electrons in pairs can dodge each other better, which keeps them in pairs up to about 75.
    """

    def without(spacing, *parts):
        """The energy with motion and exchange alone, and no correlation."""
        return motion(spacing, *parts) + exchange(spacing, *parts)

    # Without dodging, pairs win at a spacing of 5 and equal spins at 6. With
    # it, pairs win at both 6 and 50.
    return (
        without(exact(5), 2, 0) > without(exact(5), 1, 1)
        and without(exact(6), 2, 0) < without(exact(6), 1, 1)
        and energy(exact(6), 2, 0) > energy(exact(6))
        and energy(exact(50), 2, 0) > energy(exact(50))
    )


@theorem
def sodium_is_as_dense_as_the_gas_likes():
    """The energy is lowest at a spacing of 4.2, and sodium has 3.9, with one electron per atom.

    Nothing about sodium went in. Other metals are further off, because their inner electrons
    need room: lithium has 3.2 and cesium 5.6.
    """
    # The slope of the energy is below zero at 4.1 and above it at 4.3: the
    # lowest lies between.
    below, above = (
        _calculus.derivative(energy(_calculus.variables(exact(x), order=1)[0]), 0).value
        for x in ("4.1", "4.3")
    )

    # At 5 K: Barrett, Acta Crystallogr. 9, 671 (1956).
    edge = measured("4.225(1)e-10 m", "barrett-1956")

    # The edge of the cube that repeats in the sodium crystal. Each cube holds
    # two atoms, and so two outer electrons.
    found = spacing_in(_solids.body_centred / edge**3)
    return below < 0 < above and exact("0.9") < found / exact("4.2") < 1


@theorem
def columns_give_the_same_energies():
    """The same formulas with many densities at once, and with spins that are partly in pairs."""
    # Three spacings, and three parts of spin up, from paired to nearly all
    # equal.
    spacings, ups = [exact("0.3"), exact(2), exact(30)], [exact(1), exact("1.4"), exact("1.999")]
    many = _columns.Column(spacings), _columns.Column(ups), 2 - _columns.Column(ups)
    found = exchange(*many) + correlation(*many)
    return all(
        abs(exchange(x, up, 2 - up) + correlation(x, up, 2 - up) - y) < exact("1e-20")
        for x, up, y in zip(spacings, ups, found.numbers(), strict=True)
    )


def _degenerate(electrons, fermi_energy, temperature):
    return (
        electrons > quantity("0 mol")
        and fermi_energy > quantity("0 J")
        and quantity("0 K") < temperature
        and _constants.boltzmann * temperature <= fermi_energy / 100
    )


def sommerfeld_coefficient(electrons, fermi_energy):
    """The linear heat-capacity coefficient for a positive amount of free electrons.

    In three dimensions the Fermi surface has density of states 3N/(2 E_F).
    The leading Sommerfeld term multiplies it by pi² k² / 3.
    """
    if not electrons > quantity("0 mol") or not fermi_energy > quantity("0 J"):
        raise ChemError("give a positive amount of electrons and positive Fermi energy")
    return pi**2 * electrons * _constants.gas_constant * _constants.boltzmann / (2 * fermi_energy)


def sommerfeld_heat(electrons, fermi_energy, temperature):
    """Leading fixed-volume electronic heat capacity of the three-dimensional free Fermi gas."""
    if not _degenerate(electrons, fermi_energy, temperature):
        raise ChemError("give a positive state with kT at most one hundredth of the Fermi energy")
    return sommerfeld_coefficient(electrons, fermi_energy) * temperature


def _sommerfeld_range(capacity, electrons, fermi_energy, temperature):
    """Positive electron amount and Fermi energy, with positive kT at most one hundredth
    of the Fermi energy.
    """
    return _degenerate(electrons, fermi_energy, temperature)


@law(
    when=_sommerfeld_range,
    source="Arovas, Thermodynamics and Statistical Mechanics, §5.8, The Ideal Fermi Gas",
)
def sommerfeld_heat_capacity(capacity, electrons, fermi_energy, temperature):
    """The leading electronic heat capacity at fixed particle number and volume is gamma T.

    Expanding the grand-ensemble Fermi occupation integrals at fixed N gives
    U(T) - U(0) = pi² N (kT)² / (4 E_F) to second order. Its temperature slope is
    gamma T, with the next term cubic in T. The cutoff selects low temperatures.
    The formula supplies only the leading term and excludes interactions and lattice heat.
    Certification under #378 still needs the continuum limit of the level sums
    and a Fermi-integral remainder and derivative rule. The polynomial folds of
    #286 and the exponential-tail integrals of #285 do not supply these steps.
    See Kittel and Kroemer, Thermal Physics (1980), chapter 7.
    """
    return agrees(capacity, sommerfeld_heat(electrons, fermi_energy, temperature))


@theorem
def the_leading_heat_is_linear_and_leaves_the_range_when_hot():
    """At fixed number and volume the leading heat capacity doubles with temperature."""
    amount, fermi, temperature = quantity("1 mol"), quantity("1 eV"), quantity("1 K")
    return sommerfeld_heat_capacity(
        2 * sommerfeld_heat(amount, fermi, temperature), amount, fermi, 2 * temperature
    ) and not sommerfeld_heat_capacity.applies(quantity("0 J/K"), amount, fermi, quantity("1000 K"))


@theorem
def the_free_electron_heat_capacity_falls_short_of_sodium():
    """Free electrons give 1.09 mJ/(mol K²), about 0.29 or 21% below the measured 1.38.

    Kittel and Kroemer, Thermal Physics (1980), table 7.2, report the calorimetric
    coefficient supplied by N. E. Phillips. Lien and Phillips measured heat capacity
    from about 0.15 to 1 K and fitted linear and cubic terms. The prediction uses
    one free electron per atom and the cell edge from independent X-ray diffraction
    (Barrett, Acta Cryst. 9, 671-677, 1956).
    https://doi.org/10.1103/PhysRev.118.958
    """
    edge = measured("4.225(1)e-10 m", "barrett-1956")
    density = _solids.body_centred / edge**3
    fermi = _identical.fermi_energy(density, _particles.electron.mass)
    prediction = sommerfeld_heat(quantity("1 mol"), fermi, quantity("1 K")) / quantity("1 K")
    # The compilation lists a central value without an uncertainty.
    observation = measured("1.38(0)e-3 J/K^2", "kittel-kroemer-1980")
    return exact("0.20") < 1 - prediction / observation < exact("0.22")


# A sheet of electrons: the gas squeezed flat, as at the face of a semiconductor or in a thin
# well. Its electrons sway together in a plasmon, like those of a metal, but the field of a sheet
# spreads into the space on both sides, so the pull back is weaker for long waves and the
# frequency falls to zero with them: omega^2 = n e^2 q / (2 epsilon_0 epsilon m), with n the
# electrons per area and epsilon the mean of the permittivities on the two sides. In Gaussian
# units this is 2 pi n e^2 q / (epsilon m) (Stern 1967, quoted with the mean of the two sides by
# Principi et al. 2012, eq. 6). It is where the long-wave response of the sheet,
# 1 - V(q) n q^2 / (m omega^2), is zero, with V(q) = e^2 / (2 epsilon_0 epsilon q) the pull of a
# sheet of charge rippled with wave number q.
_STERN = (
    "Stern, Polarizability of a Two-Dimensional Electron Gas, Phys. Rev. Lett. 18, 546 (1967), "
    "doi:10.1103/PhysRevLett.18.546; in the form of Principi, Carrega, Asgari, Pellegrini and "
    "Polini, Phys. Rev. B 86, 085421 (2012), eq. 6, arXiv:1206.3896"
)
_charge = _constants.elementary_charge
_permittivity = _constants.vacuum_permittivity


def sheet_pull(wavenumber, permittivity):
    """V(q) = e^2 / (2 epsilon_0 epsilon q): the energy between two electrons of a sheet, for a
    ripple of wave number q, in a space of mean relative permittivity epsilon."""
    return _charge**2 / (2 * _permittivity * permittivity * wavenumber)


def sheet_plasmon(density, wavenumber, mass, permittivity):
    """omega = sqrt(n e^2 q / (2 epsilon_0 epsilon m)), the long-wave plasmon of a sheet."""
    if not (density > quantity("0 m^-2") and wavenumber > quantity("0 m^-1")):
        raise ChemError(
            f"a sheet needs electrons and a ripple, both above zero: {density}, {wavenumber}"
        )
    return sqrt(density * _charge**2 * wavenumber / (2 * _permittivity * permittivity * mass))


def _long_slow_ripples(frequency, density, wavenumber, mass, permittivity):
    """The density, mass and permittivity are above zero, and the wave number is above zero and
    below the highest filled wave, sqrt(2 pi n) for paired spins, yet long enough that the wave
    is slower than light on the sheet, omega / q below c / sqrt(epsilon): the pull is taken as
    instant."""
    if not (
        density > quantity("0 m^-2")
        and mass > quantity("0 kg")
        and permittivity > 0
        and wavenumber > quantity("0 m^-1")
    ):
        return False
    return wavenumber**2 < 2 * pi * density and frequency * sqrt(permittivity) < (
        wavenumber * _constants.speed_of_light
    )


@law(when=_long_slow_ripples, source=_STERN)
def two_dimensional_plasmon(frequency, density, wavenumber, mass, permittivity):
    """The electrons of a sheet sway together at omega^2 = n e^2 q / (2 epsilon_0 epsilon m): the
    frequency grows as the square root of the wave number, not from a fixed value as in a metal.

    Approximate: the long-wave limit of the response with electrons that do not dodge each
    other (the random phase approximation), so for q well below the highest filled wave. For
    waves so long that the plasmon would outrun light on the sheet, the pull is no longer
    instant and the plasmon joins light; that is refused.
    """
    return agrees(frequency, sheet_plasmon(density, wavenumber, mass, permittivity))


@theorem
def the_sheet_plasmon_is_where_the_sheets_response_vanishes():
    """At the plasmon's frequency 1 - V(q) n q^2 / (m omega^2) is zero, for a sheet with 3e15
    electrons a square metre, a free electron's mass, and vacuum on both sides, at q of 1e6 and
    1e7 per metre."""
    density, mass = quantity("3e15 m^-2"), _particles.electron.mass
    for wavenumber in (quantity("1e6 m^-1"), quantity("1e7 m^-1")):
        omega = sheet_plasmon(density, wavenumber, mass, 1)
        response = 1 - sheet_pull(wavenumber, 1) * density * wavenumber**2 / (mass * omega**2)
        if not abs(response) < exact("1e-7"):
            return False
    return True


@theorem
def four_times_the_wave_number_doubles_the_sheets_frequency():
    """As the square root: four times q, or four times n, doubles omega; four times the mass, or
    the permittivity, halves it. The sheet above sways at 2.2e12 per second at q = 1e6 per metre,
    0.35 terahertz, inside the range; at q = 1 per metre the wave would outrun light, and at
    1e9 per metre it is past the highest filled wave, 1.4e8."""
    n, q, m = quantity("3e15 m^-2"), quantity("1e6 m^-1"), _particles.electron.mass
    omega = sheet_plasmon(n, q, m, 1)
    law = two_dimensional_plasmon
    unit = quantity("1 s^-1")
    return (
        agrees(sheet_plasmon(n, 4 * q, m, 1), 2 * omega)
        and agrees(sheet_plasmon(4 * n, q, m, 1), 2 * omega)
        and agrees(sheet_plasmon(n, q, 4 * m, 1), omega / 2)
        and agrees(sheet_plasmon(n, q, m, 4), omega / 2)
        and exact("2.1e12") < omega / unit < exact("2.3e12")
        and law(omega, n, q, m, 1)
        and not law(2 * omega, n, q, m, 1)
        and law.applies(omega, n, q, m, 1)
        and not law.applies(sheet_plasmon(n, quantity("1 m^-1"), m, 1), n, quantity("1 m^-1"), m, 1)
        and not law.applies(
            sheet_plasmon(n, quantity("1e9 m^-1"), m, 1), n, quantity("1e9 m^-1"), m, 1
        )
    )


# Luttinger: however the electrons push each other, the sphere of filled waves
# holds them all. Its volume counts the electrons, as if they were free.
_LUTTINGER = (
    "Luttinger, Phys. Rev. 119, 1153 (1960), doi:10.1103/PhysRev.119.1153, abstract; counted as "
    "V_F / (2 pi)^D per spin in eq. (7) of Oshikawa, Phys. Rev. Lett. 84, 3370 (2000), "
    "doi:10.1103/PhysRevLett.84.3370, arXiv:cond-mat/0002392"
)


def fermi_wavenumber(density, spins=2):
    """The radius of the sphere of filled waves: (6 pi^2 n / spins)^(1/3).

    Each of `spins` kinds of spin fills its own sphere with n / spins electrons, one for each
    (2 pi)^3 of its volume. `spins` is 2 if all spins are in pairs and 1 if all are equal.
    """
    if spins not in (1, 2):
        raise ChemError(f"the electrons fill one or two spheres, one for each spin: not {spins}")
    if not density > quantity("0 m^-3"):
        raise ChemError(f"the density must be above zero: it is {density}")
    per_metre = quantity("1 m^-1")
    return exp(log(6 * pi**2 * density / spins / per_metre**3) / 3) * per_metre


def _a_round_fermi_surface(density, wavenumber, spins=2):
    """The density and the wave number are above zero, and the electrons fill one sphere for each
    of one or two kinds of spin; with two kinds, half the electrons have each spin, so the two
    spheres are the same size.
    """
    return density > quantity("0 m^-3") and wavenumber > quantity("0 m^-1") and spins in (1, 2)


@law(when=_a_round_fermi_surface, source=_LUTTINGER)
def luttinger_volume(density, wavenumber, spins=2):
    """The sphere of filled waves holds every electron, whether or not they push each other:
    n = spins k_F^3 / (6 pi^2).

    The surface is where the share of electrons in a wave drops at once, at zero temperature. Its
    volume does not change with the interaction, so it is that of free electrons; what changes is
    how sharp the drop is.
    """
    return agrees(density, spins * wavenumber**3 / (6 * pi**2))


def _gas_at(spacing):
    """The density of the gas whose spacing is this many Bohr radii."""
    return 3 / (4 * pi * (spacing * _hydrogen.bohr_radius) ** 3)


@theorem
def the_free_electron_sphere_counts_the_gas_at_every_spacing():
    """At spacings of 1, 4 and 10 Bohr radii the sphere of radius (9 pi / 4)^(1/3) / spacing holds
    every electron, and it is the sphere `fermi_wavenumber` gives.

    This checks only that the free-electron count agrees with itself; that the interaction leaves
    the sphere where it is rests on the cited sources, not on this check.
    """
    return all(
        luttinger_volume(_gas_at(spacing), _HIGHEST / (spacing * _hydrogen.bohr_radius))
        and agrees(fermi_wavenumber(_gas_at(spacing)) * spacing * _hydrogen.bohr_radius, _HIGHEST)
        for spacing in (1, 4, 10)
    )


@theorem
def a_swollen_sphere_would_count_electrons_that_are_not_there():
    """A sphere a tenth wider holds 1.331 times the electrons, so it is ruled out. With all spins
    equal one sphere holds them all, and it is 2^(1/3) = 1.26 times as wide.
    """
    density = _gas_at(4)
    paired, equal = fermi_wavenumber(density), fermi_wavenumber(density, 1)
    return (
        not luttinger_volume(density, paired * exact("1.1"))
        and luttinger_volume(density * exact("1.331"), paired * exact("1.1"))
        and luttinger_volume(density, equal, 1)
        and not luttinger_volume(density, paired, 1)
        and exact("1.259") < equal / paired < exact("1.26")
    )


@theorem
def no_electrons_or_no_sphere_is_outside_the_count():
    """A density or a wave number of zero, or three kinds of spin, is refused."""
    density, wavenumber = _gas_at(4), fermi_wavenumber(_gas_at(4))
    return (
        luttinger_volume.applies(density, wavenumber)
        and not luttinger_volume.applies(0 * density, wavenumber)
        and not luttinger_volume.applies(density, 0 * wavenumber)
        and not luttinger_volume.applies(density, wavenumber, 3)
    )
