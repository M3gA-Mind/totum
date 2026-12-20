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
