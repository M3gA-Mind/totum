"""Charged surfaces in salt water: the Gouy-Chapman layer, the Grahame equation, and DLVO.

A surface in water that carries a charge draws the ions of the other sign toward it and pushes
the ions of its own sign away, until heat and the pull balance. The ions form a diffuse layer,
the Gouy-Chapman layer, whose potential falls off over the Debye length
lambda_D = sqrt(eps kT / (2 n e^2)) for a 1:1 salt of n pairs per volume. Poisson and Boltzmann
together give the potential in closed form, Psi(z) = 2 ln[(1 + g e^(-z/lambda_D)) /
(1 - g e^(-z/lambda_D))] with g = tanh(Psi_s / 4) and Psi = e psi / kT, and Gauss's law at the
wall then ties the charge to the potential there: sigma = sqrt(8 eps kT n) sinh(Psi_s / 2), the
Grahame equation.

Two such surfaces push each other apart where their layers overlap, by an energy per area of
64 kT n g^2 lambda_D e^(-d/lambda_D) at a gap d of several Debye lengths, and pull together by
van der Waals' -H / (12 pi d^2). Their sum is the DLVO energy (Derjaguin and Landau; Verwey and
Overbeek): in fresh water a barrier holds charged particles apart, and in salt water the
barrier falls and they stick.
"""

_constants = use("constants")
_k, _e = _constants.boltzmann, _constants.elementary_charge
_eps0, _avogadro = _constants.vacuum_permittivity, _constants.avogadro

_MARKOVICH = (
    "Markovich, Andelman and Podgornik, Charged membranes: Poisson-Boltzmann theory, the DLVO "
    "paradigm, and beyond, in Handbook of Lipid Membranes (CRC Press, 2021), "
    "doi:10.1201/9780429194078-6, arXiv:1603.09451: the Debye length (section 9.1), the "
    "Gouy-Chapman layer with added salt (9.3.2), the Grahame equation (9.3.3), the pressure of "
    "two far layers (9.5.3.1), Hamaker's sum (9.8.1) and DLVO (9.8.3)"
)


def _need(unit, **values):
    """Refuse a value that is not a quantity in `unit` or a unit of its kind, or not above zero."""
    for name, x in values.items():
        if unit is None:
            fine = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
        else:
            fine = isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension
        if not fine:
            raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind: {x!r}")
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _fits(**values):
    """Whether each value, given with its unit, is of that unit's kind and above zero. It never
    raises, so that a range can use it."""
    try:
        for name, (x, unit) in values.items():
            _need(unit, **{name: x})
    except ChemError:
        return False
    return True


def debye_length(salt, temperature, relative):
    """lambda_D = sqrt(eps0 eps_r kT / (2 n e^2)) for a 1:1 salt of `salt` moles per volume:
    the length over which the ions screen a charge."""
    _need("mol/L", salt=salt)
    _need("K", temperature=temperature)
    _need(None, relative=relative)
    pairs = salt * _avogadro
    return sqrt(_eps0 * relative * _k * temperature / (2 * pairs * _e**2))


def _scaled(potential, temperature):
    """Psi = e psi / kT, the potential in units of the heat of one charge."""
    return _e * potential / (_k * temperature)


def gouy_chapman_potential(surface, depth, salt, temperature, relative):
    """The potential a depth z into the salt from a wall at potential psi_s:
    (2 kT / e) ln[(1 + g e^(-z/lambda_D)) / (1 - g e^(-z/lambda_D))], g = tanh(Psi_s / 4)."""
    if depth < 0 * depth:
        raise ChemError(f"the depth must not be below zero: it is {depth}")
    fall = tanh(_scaled(surface, temperature) / 4) * exp(
        -depth / debye_length(salt, temperature, relative)
    )
    return 2 * _k * temperature / _e * log((1 + fall) / (1 - fall))


def grahame_charge(surface, salt, temperature, relative):
    """sigma = sqrt(8 eps0 eps_r kT n) sinh(e psi_s / 2kT): the charge per area of a flat wall
    at potential psi_s in a 1:1 salt (Grahame)."""
    debye_length(salt, temperature, relative)  # refuses what is not a salt in water
    pairs = salt * _avogadro
    root = sqrt(8 * _eps0 * relative * _k * temperature * pairs)
    return root * sinh(_scaled(surface, temperature) / 2)


def _a_wall_in_a_salt(charge, surface, salt, temperature, relative):
    """A salt, a temperature and a relative permittivity above zero; the potential in volts."""
    volts = isinstance(surface, Quantity) and surface.dimension == quantity("1 V").dimension
    return volts and _fits(
        salt=(salt, "mol/L"), temperature=(temperature, "K"), relative=(relative, None)
    )


@law(when=_a_wall_in_a_salt, source=_MARKOVICH)
def grahame_equation(charge, surface, salt, temperature, relative):
    """The charge per area of a flat wall and its potential, in a 1:1 salt, are tied by
    sigma = sqrt(8 eps kT n) sinh(e psi_s / 2kT).

    Approximate: the ions are points that feel only the mean potential (Poisson-Boltzmann), the
    water is a uniform dielectric, and the wall is flat and alone. Near a strongly charged wall,
    and for ions of two or three charges, the ions crowd and correlate, and the mean field fails.
    """
    return agrees(charge, grahame_charge(surface, salt, temperature, relative))


def double_layer_energy(gap, surface, salt, temperature, relative):
    """64 kT n g^2 lambda_D e^(-d/lambda_D): the energy per area that pushes two equal walls
    apart when their layers overlap only a little, the integral from d out of the pressure
    64 kT n g^2 e^(-d/lambda_D)."""
    _need("m", gap=gap)
    length = debye_length(salt, temperature, relative)
    g = tanh(_scaled(surface, temperature) / 4)
    pairs = salt * _avogadro
    return 64 * _k * temperature * pairs * g**2 * length * exp(-gap / length)


def van_der_waals_energy(gap, hamaker):
    """-H / (12 pi d^2): the van der Waals energy per area of two thick flat bodies a gap d
    apart, by Hamaker's sum over their pairs of atoms."""
    _need("m", gap=gap)
    _need("J", hamaker=hamaker)
    return -hamaker / (12 * pi * gap**2)


def dlvo_energy(gap, surface, salt, temperature, relative, hamaker):
    """The DLVO energy per area of two equal charged walls: the push of their layers plus the
    pull of van der Waals."""
    return double_layer_energy(gap, surface, salt, temperature, relative) + van_der_waals_energy(
        gap, hamaker
    )


def _layers_barely_overlap(energy, gap, surface, salt, temperature, relative, hamaker):
    """A wall in a salt, a gap at least two Debye lengths wide, and a Hamaker constant above
    zero."""
    if not (
        _a_wall_in_a_salt(energy, surface, salt, temperature, relative)
        and _fits(gap=(gap, "m"), hamaker=(hamaker, "J"))
    ):
        return False
    return gap >= 2 * debye_length(salt, temperature, relative)


@law(when=_layers_barely_overlap, source=_MARKOVICH)
def dlvo_between_walls(energy, gap, surface, salt, temperature, relative, hamaker):
    """Two equal charged walls in a 1:1 salt, a gap d apart, hold an energy per area of
    64 kT n g^2 lambda_D e^(-d/lambda_D) - H / (12 pi d^2).

    Approximate: the layers overlap only a little, so each keeps its own shape; van der Waals is
    summed pair by pair and not retarded, which holds to a few tens of nanometres; and the walls
    are thick and flat. Between spheres, Derjaguin's approximation turns this into a force.
    """
    return agrees(energy, dlvo_energy(gap, surface, salt, temperature, relative, hamaker))


# Water at 300 K, with the dielectric constant of 80 that the source takes.
_ROOM, _WATER = quantity("300 K"), 80


@theorem
def a_tenth_molar_salt_screens_within_a_nanometre():
    """In 0.1 M of a 1:1 salt the Debye length is 0.97 nm, near the 0.3 nm / sqrt(c / M) that
    the source quotes, and a hundred times less salt makes it ten times longer."""
    tenth = debye_length(quantity("0.1 mol/L"), _ROOM, _WATER)
    thousandth = debye_length(quantity("0.001 mol/L"), _ROOM, _WATER)
    return (
        quantity("0.96 nm") < tenth < quantity("0.98 nm")
        and abs(tenth / (quantity("0.3 nm") / sqrt(exact("0.1"))) - 1) < exact("0.03")
        and agrees(thousandth / tenth, exact(10))
    )


@theorem
def gauss_at_the_wall_gives_the_grahame_charge():
    """The slope of the Gouy-Chapman potential at the wall, times -eps, is the charge there:
    a step of a thousandth of a Debye length gives the Grahame charge of a wall at -50 mV in
    10 mM salt to a part in a hundred. Far out the layer looks like a weak one of potential
    4 tanh(Psi_s / 4) kT / e. Water with no salt has no layer, and the law does not apply."""
    salt, surface = quantity("0.01 mol/L"), quantity("-50 mV")
    length = debye_length(salt, _ROOM, _WATER)
    step = length / 1000
    slope = (
        gouy_chapman_potential(surface, step, salt, _ROOM, _WATER)
        - gouy_chapman_potential(surface, 0 * step, salt, _ROOM, _WATER)
    ) / step
    charge = grahame_charge(surface, salt, _ROOM, _WATER)
    far = gouy_chapman_potential(surface, 6 * length, salt, _ROOM, _WATER)
    weak = 4 * tanh(_scaled(surface, _ROOM) / 4) * _k * _ROOM / _e * exp(exact(-6))
    return (
        abs(-_eps0 * _WATER * slope / charge - 1) < exact("0.01")
        and agrees(gouy_chapman_potential(surface, 0 * step, salt, _ROOM, _WATER), surface)
        and abs(far / weak - 1) < exact("0.001")
        and grahame_equation(charge, surface, salt, _ROOM, _WATER)
        and not grahame_equation.applies(charge, surface, 0 * salt, _ROOM, _WATER)
    )


@theorem
def salt_takes_away_the_barrier_that_keeps_charged_walls_apart():
    """Walls at -25 mV with a Hamaker constant taken as 1e-20 J: in 1 mM salt they still push
    apart 20 nm out, two Debye lengths; in 1 M salt they pull together at 1 nm, more than three
    Debye lengths, as the screened push has died away first."""
    surface, hamaker = quantity("-25 mV"), quantity("1e-20 J")
    fresh = dlvo_energy(quantity("20 nm"), surface, quantity("0.001 mol/L"), _ROOM, _WATER, hamaker)
    brine = dlvo_energy(quantity("1 nm"), surface, quantity("1 mol/L"), _ROOM, _WATER, hamaker)
    fresh_salt, law = quantity("0.001 mol/L"), dlvo_between_walls
    return (
        fresh > quantity("0 J/m^2")
        and brine < quantity("0 J/m^2")
        and law(fresh, quantity("20 nm"), surface, fresh_salt, _ROOM, _WATER, hamaker)
        and not law.applies(fresh, quantity("5 nm"), surface, fresh_salt, _ROOM, _WATER, hamaker)
    )
