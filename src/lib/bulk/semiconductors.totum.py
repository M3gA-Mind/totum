"""Semiconductors: carriers in silicon, germanium, and gallium arsenide, the p-n junction as a
diode and as a capacitor, the field-effect transistor, and the Schottky barrier of a metal on one.

`bands` fills the bands of silicon with heat and finds the built-in step of a junction. This
program does the same for three crystals, holds the depletion layer against the full
Poisson-Boltzmann solution, holds the saturation current of a diode against the minority-carrier
continuity equation marched across the neutral regions, and builds a MOSFET on the junction:
the threshold voltage from the doping, the square law of the current, and where it stops being
true (short channels, velocity saturation).

Approximate throughout. Bands are parabolic with one effective mass per band, the gap follows
Varshni's fit, and every carrier is sparse (`bands.mass_action` states when). The square law
holds for long channels only, and nothing here is compared with a measured transistor: no
current-voltage curve of a real device was read, so the MOSFET is held against a simulation
(`square_law`), not against nature. Weak inversion (below threshold), bipolar transistors,
three-dimensional bands, and glasses are not covered.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_k, _e, _eps0 = (
    _constants.boltzmann,
    _constants.elementary_charge,
    _constants.vacuum_permittivity,
)
_bands, _circuits = use("bands"), use("circuits")
_electron = use("particles").electron

_eV, _room = quantity("1 eV"), quantity("300 K")

_PLAIN = pi.dimension  # the dimension of a number with no unit


def _need(unit, **values):
    """Refuse a value that is not a quantity in `unit` or one of its kind, or not above zero."""
    for name, x in values.items():
        if unit is None:
            fine = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
            fine = fine or (isinstance(x, Quantity) and x.dimension == _PLAIN)
        else:
            fine = isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension
        if not fine:
            how = (
                "a plain number" if unit is None else f"a quantity in {unit} or a unit of its kind"
            )
            raise ChemError(f"the {name} must be {how}: it is {x!r}")
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _above_zero(*values):
    """Whether every value is above zero. It never raises, so that a range can use it."""
    return all(x > 0 * x for x in values)


# ---------------------------------------------------------------------------------------------
# Three crystals
# ---------------------------------------------------------------------------------------------

# Each crystal: the gap at 0 K, its two Varshni numbers (alpha in eV/K, beta in K), the mass that
# counts the states of the conduction band and of the valence band (in electron masses), and the
# static relative permittivity. All from the Ioffe archive pages "Band structure and carrier
# concentration" and "Basic parameters" of each crystal (read for this program):
#   Si  : gap 1.17 - 4.73e-4 T^2 / (T + 636); 6 valleys of 0.98 and 0.19; holes 0.81; 11.7
#   Ge  : gap 0.742 - 4.8e-4 T^2 / (T + 235); 4 valleys of 1.59 and 0.0815; holes 0.34; 16.2
#   GaAs: gap 1.519 - 5.405e-4 T^2 / (T + 204); the Gamma valley, 0.063, only; holes 0.53; 12.9
# For Ge the archive's own Nc (1.98e15 T^(3/2)) is 4 valleys of (1.59 * 0.0815^2)^(1/3) = 0.22
# each, which is `valley_mass(4, ...)` = 0.553 together: the two agree to 1%.
_CRYSTALS = {
    "Si": (
        exact("1.17"),
        exact("4.73e-4"),
        636,
        _bands.valley_mass(6, exact("0.98"), exact("0.19")),
        exact("0.81"),
        exact("11.7"),
    ),
    "Ge": (
        exact("0.742"),
        exact("4.8e-4"),
        235,
        _bands.valley_mass(4, exact("1.59"), exact("0.0815")),
        exact("0.34"),
        exact("16.2"),
    ),
    "GaAs": (
        exact("1.519"),
        exact("5.405e-4"),
        204,
        exact("0.063"),
        exact("0.53"),
        exact("12.9"),
    ),
}
crystals = tuple(_CRYSTALS)


def _crystal(name):
    """The numbers of one crystal, or a refusal that names the ones that are known."""
    if name not in _CRYSTALS:
        raise ChemError(f"no crystal called {name!r}: choose from {', '.join(_CRYSTALS)}")
    return _CRYSTALS[name]


def energy_gap(crystal, temperature):
    """The gap of a crystal at a temperature, from Varshni's fit: g0 - alpha T^2 / (T + beta)."""
    _need("K", temperature=temperature)
    g0, alpha, beta, *_ = _crystal(crystal)
    t = temperature.to("K")
    return (g0 - alpha * t * t / (t + beta)) * _eV


def relative_permittivity(crystal):
    """The static relative permittivity of a crystal (Ioffe archive, "Basic parameters")."""
    return _crystal(crystal)[5]


def permittivity(crystal):
    """The permittivity of a crystal, in farads per metre."""
    return relative_permittivity(crystal) * _eps0


def _states(mass_, temperature):
    """The states per volume that heat reaches in a band of this mass, two spins included:
    2 (2 pi m k T / h^2)^(3/2). `bands.band_states` is the same formula, held against counting
    the waves of a box 50 nm wide. Its range stops at a thermal wavelength of a sixth of the box
    (3 times too wide for the Gamma valley of gallium arsenide, 0.063 electron masses, by 2.5%),
    so it is not used here."""
    x = 2 * pi * mass_ * _k * temperature / _constants.planck**2
    return 2 * x * sqrt(x)


def band_states(crystal, temperature):
    """The states per volume that heat reaches in the conduction band and in the valence band."""
    _need("K", temperature=temperature)
    *_, electrons, holes, _ = _crystal(crystal)
    return _states(electrons * _electron.mass, temperature), _states(
        holes * _electron.mass, temperature
    )


def intrinsic_carriers(crystal, temperature):
    """The electrons, which equal the holes, in a pure crystal: sqrt(Nc Nv) e^(-gap / 2kT)."""
    nc, nv = band_states(crystal, temperature)
    return _bands.intrinsic_density(temperature, energy_gap(crystal, temperature), nc, nv)


def _published(text, source_key):
    """A table value, with an uncertainty of one in its last printed digit. That uncertainty is my
    reading of the rounding of the table, and no source gives one."""
    return measured(text, source_key)


# The intrinsic carriers at 300 K that three sources print, per crystal. The Ioffe archive prints
# its own numbers beside fits that it also prints, so for Ge and GaAs they are not independent of
# `intrinsic_carriers`: they were computed from the same gap and states. Green's value for Si,
# 1.08e10, is a measurement. The table of Rhode Island gives no source for its numbers.
_PRINTED = {
    "Si": (
        _published("1.0(1)e10 cm^-3", "ioffe-silicon"),
        _published("1.08(1)e10 cm^-3", "wikipedia-doping"),
        _published("1.5(1)e10 cm^-3", "uri-ele-533"),
    ),
    "Ge": (
        _published("2.0(1)e13 cm^-3", "ioffe-germanium"),
        _published("2.4(1)e13 cm^-3", "uri-ele-533"),
    ),
    "GaAs": (
        _published("2.1(1)e6 cm^-3", "ioffe-gaas"),
        _published("1.8(1)e6 cm^-3", "uri-ele-533"),
    ),
}


def printed_carriers(crystal):
    """The intrinsic carriers per volume at 300 K that the sources print, as `measured` values."""
    _crystal(crystal)
    return _PRINTED[crystal]


def einstein_diffusion(mobility, temperature):
    """The diffusion coefficient of carriers that drift with this mobility: mu kT / e (Einstein)."""
    _need("m^2 V^-1 s^-1", mobility=mobility)
    return mobility * _bands.thermal_voltage(temperature)


# ---------------------------------------------------------------------------------------------
# The depletion layer
# ---------------------------------------------------------------------------------------------


def peak_field_formula(temperature, voltage, acceptors, donors, intrinsic, relative):
    """The field at the junction, if each side is emptied of carriers over a layer of its own:
    sqrt(2 e (V_bi - V - 2kT/e) N_A N_D / (eps (N_A + N_D))).

    The 2kT/e is the potential that the tails of the majority carriers take at the edges of the
    layer, kT/e at each. A forward voltage lowers the step, and a reverse one (negative) raises it.
    """
    _need("K", temperature=temperature)
    _need("m^-3", acceptors=acceptors, donors=donors, intrinsic=intrinsic)
    _need(None, relative=relative)
    vt = _bands.thermal_voltage(temperature)
    step = _bands.built_in_voltage(temperature, acceptors, donors, intrinsic) - voltage - 2 * vt
    if not step > 0 * step:
        raise ChemError(
            f"a step of {step} is left across the layer: the voltage {voltage} is too far "
            "forward for a depletion layer to be there at all"
        )
    return sqrt(2 * _e * step * acceptors * donors / (relative * _eps0 * (acceptors + donors)))


def _each_side_is_emptied(temperature, voltage, acceptors, donors, intrinsic, relative):
    """Both sides hold more than 500 n_i dopants, and the step across the layer leaves each side
    at least 2 kT/e: a layer at least twice as wide as the Debye length of that side, the length
    over which the carriers of a side screen a charge. Below it, carriers spill past the edge."""
    if not _above_zero(temperature, acceptors, donors, intrinsic, relative):
        return False
    if min(middle(acceptors), middle(donors)) <= 500 * middle(intrinsic):
        return False
    vt = _bands.thermal_voltage(temperature)
    step = _bands.built_in_voltage(temperature, acceptors, donors, intrinsic) - voltage
    lighter = min(middle(acceptors), middle(donors)) / middle(acceptors + donors)
    return middle(step) * lighter >= 2 * middle(vt)


def _peak_field_by_poisson(temperature, voltage, acceptors, donors, intrinsic, relative):
    """Solve Poisson's equation with Boltzmann carriers, without emptying anything.

    Electrons follow the filling level of the n side, n = n_n e^u, and holes that of the p side,
    p = p_p e^-(u + U), where u is e times the potential over kT (zero in the neutral n side)
    and U the whole step in kT/e. Gauss's law gives once-integrated Poisson on each side: half of
    eps E^2 is kT times the carriers that the potential moves. The two sides meet where their
    fields are equal. That is found by bisection, and the field there is bounded by its value at
    the two ends of what is left.
    """
    kt = _k * temperature
    n_n = _bands.doped_electrons(donors, 0 * donors, intrinsic)
    p_p = _bands.doped_electrons(acceptors, 0 * acceptors, intrinsic)

    # The whole step in kT/e, and the carriers that the other side's level puts at each far end.
    total = log(n_n * p_p / intrinsic**2) - voltage / _bands.thermal_voltage(temperature)
    holes_n, electrons_p = p_p * exp(-total), n_n * exp(-total)

    def n_side(u):
        """Carriers that moving to potential u (below 0) shifts on the n side."""
        return n_n * (exp(u) - u - 1) + holes_n * (exp(-u) + u - 1)

    def p_side(u):
        """The same on the p side, which is `total` below it."""
        v = u + total
        return electrons_p * (exp(v) - v - 1) + p_p * (exp(-v) + v - 1)

    low, high = -total, 0 * total
    for _ in range(60):
        mid = (low + high) / 2
        low, high = (mid, high) if middle(n_side(mid)) > middle(p_side(mid)) else (low, mid)

    # n_side falls as u rises, so the field at the meeting point lies between its two ends.
    permittivity_ = relative * _eps0
    far, near = (sqrt(2 * kt * n_side(u) / permittivity_) for u in (high, low))
    return (far + near) / 2 + (near - far) / 2 * Quantity.bounded(exact(0), (0,) * 7, exact(1))


@reduction(
    of=_peak_field_by_poisson,
    when=_each_side_is_emptied,
    tried=[
        (
            _room,
            0 * quantity("1 V"),
            quantity("1e17 cm^-3"),
            quantity("1e17 cm^-3"),
            quantity("8e9 cm^-3"),
            exact("11.7"),
        ),
        (
            _room,
            quantity("-5 V"),
            quantity("1e17 cm^-3"),
            quantity("1e15 cm^-3"),
            quantity("8e9 cm^-3"),
            exact("11.7"),
        ),
        (
            _room,
            quantity("0.4 V"),
            quantity("1e17 cm^-3"),
            quantity("1e17 cm^-3"),
            quantity("8e9 cm^-3"),
            exact("11.7"),
        ),
        (
            quantity("400 K"),
            quantity("-1 V"),
            quantity("1e17 cm^-3"),
            quantity("1e16 cm^-3"),
            quantity("5e12 cm^-3"),
            exact("11.7"),
        ),
    ],
    within=exact("1/20"),
)
def junction_peak_field(temperature, voltage, acceptors, donors, intrinsic, relative):
    """The field at a p-n junction, from the doping and the voltage across it."""
    return peak_field_formula(temperature, voltage, acceptors, donors, intrinsic, relative)


def depletion_width(temperature, voltage, acceptors, donors, intrinsic, relative):
    """The width of the layer that the junction empties, from its peak field: the charge of each
    side, eps E / (e N), summed. Same range as `junction_peak_field`."""
    field = junction_peak_field(temperature, voltage, acceptors, donors, intrinsic, relative)
    return relative * _eps0 * field * (1 / acceptors + 1 / donors) / _e


def junction_capacitance_per_area(temperature, voltage, acceptors, donors, intrinsic, relative):
    """The capacitance per area of the layer, as a plate capacitor that holds its width, eps / W."""
    width = depletion_width(temperature, voltage, acceptors, donors, intrinsic, relative)
    return relative * _eps0 / width


# ---------------------------------------------------------------------------------------------
# The diode
# ---------------------------------------------------------------------------------------------


def diffusion_length(diffusion, lifetime):
    """How far a minority carrier goes before it recombines, sqrt(D tau)."""
    _need("m^2 s^-1", diffusion=diffusion)
    _need("s", lifetime=lifetime)
    return sqrt(diffusion * lifetime)


def _coth(x):
    """The hyperbolic cotangent, from exponentials."""
    return (exp(2 * x) + 1) / (exp(2 * x) - 1)


def _edge_pull(width_in_lengths, steps_per_length):
    """What a neutral region pulls in per unit of the excess it holds at its edge.

    The excess y of minority carriers follows y'' = y / L^2 (recombination balances diffusion), with
    y = 1 at the junction and 0 at the contact, `width_in_lengths` diffusion lengths away. Lengths
    are counted in L. March from the contact, where y = 0 and y' = 1 (y is linear in its slope, so
    scale afterwards), by the central difference y(x - h) = (2 + h^2) y(x) - y(x + h). Then the
    slope at the junction, by the second-order difference, over y there: the pull.
    """
    # Whole steps, each at least as short as 1 / steps_per_length, that fit the width exactly.
    n = -((-middle(width_in_lengths * steps_per_length).value) // 1)
    h = middle(width_in_lengths).value / n
    y = [exact(0), h]  # from the contact: y(0) = 0 and y(h) = h for the unit slope
    for _ in range(n - 1):
        y.append((2 + h * h) * y[-1] - y[-2])
    top = y[-1]  # at the junction
    slope = (3 * y[-1] - 4 * y[-2] + y[-3]) / (2 * h)  # of y, taken towards the junction
    return slope / top


def _saturation_by_marching(
    temperature,
    acceptors,
    donors,
    intrinsic,
    hole_diffusion,
    electron_diffusion,
    hole_length,
    electron_length,
    n_width,
    p_width,
):
    """The saturation current density of a diode, found by marching the continuity equation of
    the minority carriers across each neutral region, with 50 steps per diffusion length."""
    pn = intrinsic**2 / _bands.doped_electrons(donors, 0 * donors, intrinsic)
    np_ = intrinsic**2 / _bands.doped_electrons(acceptors, 0 * acceptors, intrinsic)
    holes = hole_diffusion * pn / hole_length * _edge_pull(n_width / hole_length, 50)
    electrons = (
        electron_diffusion * np_ / electron_length * _edge_pull(p_width / electron_length, 50)
    )
    return _e * (holes + electrons)


def _regions_are_neither_tiny_nor_endless(
    temperature,
    acceptors,
    donors,
    intrinsic,
    hole_diffusion,
    electron_diffusion,
    hole_length,
    electron_length,
    n_width,
    p_width,
):
    """Each neutral region is between a fifth of a diffusion length and eight of them wide, and
    both sides hold more than 500 n_i dopants."""
    if not _above_zero(
        temperature,
        acceptors,
        donors,
        intrinsic,
        hole_diffusion,
        electron_diffusion,
        hole_length,
        electron_length,
        n_width,
        p_width,
    ):
        return False
    return (
        min(middle(acceptors), middle(donors)) > 500 * middle(intrinsic)
        and exact("1/5") <= middle(n_width / hole_length) <= 8
        and exact("1/5") <= middle(p_width / electron_length) <= 8
    )


@reduction(
    of=_saturation_by_marching,
    when=_regions_are_neither_tiny_nor_endless,
    tried=[
        (
            _room,
            quantity("1e17 cm^-3"),
            quantity("1e16 cm^-3"),
            quantity("8e9 cm^-3"),
            quantity("12 cm^2/s"),
            quantity("36 cm^2/s"),
            quantity("35 um"),
            quantity("60 um"),
            quantity("200 um"),
            quantity("300 um"),
        ),
        (
            _room,
            quantity("1e17 cm^-3"),
            quantity("1e16 cm^-3"),
            quantity("8e9 cm^-3"),
            quantity("12 cm^2/s"),
            quantity("36 cm^2/s"),
            quantity("35 um"),
            quantity("60 um"),
            quantity("10 um"),
            quantity("20 um"),
        ),
        (
            _room,
            quantity("1e17 cm^-3"),
            quantity("1e16 cm^-3"),
            quantity("8e9 cm^-3"),
            quantity("12 cm^2/s"),
            quantity("36 cm^2/s"),
            quantity("35 um"),
            quantity("60 um"),
            quantity("10 um"),
            quantity("480 um"),
        ),
    ],
    within=exact("1e-3"),
)
def saturation_current_density(
    temperature,
    acceptors,
    donors,
    intrinsic,
    hole_diffusion,
    electron_diffusion,
    hole_length,
    electron_length,
    n_width,
    p_width,
):
    """The saturation current density of a diode with contacts that hold the minority carriers at
    their resting number: e (D_p p_n / L_p coth(W_n / L_p) + D_n n_p / L_n coth(W_p / L_n)).

    A short region (width under a diffusion length) carries a current that goes as D / W instead.
    """
    pn = intrinsic**2 / _bands.doped_electrons(donors, 0 * donors, intrinsic)
    np_ = intrinsic**2 / _bands.doped_electrons(acceptors, 0 * acceptors, intrinsic)
    return _e * (
        hole_diffusion * pn / hole_length * _coth(n_width / hole_length)
        + electron_diffusion * np_ / electron_length * _coth(p_width / electron_length)
    )


def diode_current_density(saturation, voltage, temperature):
    """The current density of a diode by Shockley's equation, Js (e^(eV/kT) - 1)."""
    _need("A m^-2", saturation=saturation)
    _need("K", temperature=temperature)
    return saturation * (exp(voltage / _bands.thermal_voltage(temperature)) - 1)


def operating_point(supply, resistance, saturation, temperature):
    """The current and the diode voltage when a diode of this saturation current is in series
    with a resistor and a source: the one pair on which Kirchhoff's voltage law holds.

    Found by bisection on the current. The diode voltage is bands.forward_voltage, the inverse of
    Shockley's equation.
    """
    _need("V", supply=supply)
    _need("ohm", resistance=resistance)
    _need("A", saturation=saturation)
    low, high = 0 * saturation, supply / resistance
    for _ in range(80):
        mid = (low + high) / 2
        diode = _bands.forward_voltage(mid, saturation, temperature)
        low, high = (mid, high) if middle(diode + mid * resistance) < middle(supply) else (low, mid)
    current = (low + high) / 2
    return current, _bands.forward_voltage(current, saturation, temperature)


# ---------------------------------------------------------------------------------------------
# The field-effect transistor
# ---------------------------------------------------------------------------------------------


def oxide_capacitance(relative, thickness):
    """The capacitance per area of the gate oxide, a plate capacitor filled with it."""
    _need(None, relative=relative)
    _need("m", thickness=thickness)
    return relative * _eps0 / thickness


def fermi_potential(temperature, acceptors, intrinsic):
    """How far the filling level of a p-type body sits below the middle of the gap, over e:
    (kT/e) ln(N_A / n_i)."""
    _need("m^-3", acceptors=acceptors, intrinsic=intrinsic)
    return _bands.thermal_voltage(temperature) * log(acceptors / intrinsic)


def threshold_voltage(flat_band, temperature, acceptors, intrinsic, relative, oxide):
    """The gate voltage at which the surface of a p-type body inverts, V_FB + 2 phi_F +
    sqrt(2 eps e N_A 2 phi_F) / C_ox: the bands bend by 2 phi_F, which leaves the surface as
    n-type as the body is p-type, and the depletion layer under it holds the charge shown.

    `flat_band` is the gate voltage that leaves the bands straight (a property of the gate metal,
    the oxide, and the charge in it). It is given, not worked out.
    """
    _need("K", temperature=temperature)
    _need("m^-3", acceptors=acceptors, intrinsic=intrinsic)
    _need("F m^-2", oxide=oxide)
    _need(None, relative=relative)
    bend = 2 * fermi_potential(temperature, acceptors, intrinsic)
    return flat_band + bend + sqrt(2 * relative * _eps0 * _e * acceptors * bend) / oxide


def transconductance_parameter(mobility, oxide, width, length):
    """The current per voltage squared that the channel gives, mu C_ox W / L."""
    _need("m^2 V^-1 s^-1", mobility=mobility)
    _need("F m^-2", oxide=oxide)
    _need("m", width=width, length=length)
    return mobility * oxide * width / length


def _lesser(one, other):
    """The smaller of two quantities, read from their middles, so that bounds that overlap do not
    stop it. (Where the two are that close, either is right to within the bounds.)"""
    return one if middle(one) < middle(other) else other


def channel_current(gate, drain, threshold, beta):
    """The drain current of the square-law model, source and body at zero: nothing below threshold;
    beta ((V_G - V_T) V_D - V_D^2 / 2) in the linear region (V_D below V_G - V_T); and beta
    (V_G - V_T)^2 / 2 in saturation, where the channel is pinched off at the drain."""
    _need("A V^-2", beta=beta)
    # Which branch applies is read from the middles, because the two branches meet at pinch-off
    # (same value, same slope), so a bound that straddles it changes nothing that matters.
    over = gate - threshold
    if middle(over) <= 0 * middle(over) or middle(drain) <= 0 * middle(drain):
        return 0 * beta * quantity("1 V^2")
    if middle(drain) < middle(over):
        return beta * (over * drain - drain * drain / 2)
    return beta * over * over / 2


def _long_and_strong(current, gate, drain, threshold, beta, length, saturation_field, temperature):
    """The gate is above threshold by at least 10 kT/e, the drain is not below the source, and the
    most that the drain takes off the channel, V_D or V_G - V_T if less, is at most a twentieth of
    the voltage that the critical field E_c makes along the channel, E_c L: velocity saturation
    then changes the current by at most 5%, as `channel_with_velocity_limit` finds it."""
    if not _above_zero(beta, length, saturation_field, temperature):
        return False
    over = gate - threshold
    if middle(over) < 10 * middle(_bands.thermal_voltage(temperature)) or middle(
        drain
    ) < 0 * middle(drain):
        return False
    return min(middle(drain), middle(over)) * 20 <= middle(saturation_field * length)


@law(
    when=_long_and_strong,
    source=(
        "Shichman and Hodges, IEEE J. Solid-State Circuits 3, 285 (1968), "
        "doi:10.1109/JSSC.1968.1049902"
    ),
)
def square_law(current, gate, drain, threshold, beta, length, saturation_field, temperature):
    """A channel with the same mobility everywhere carries (V_G - V_T) V_D - V_D^2 / 2 times
    mu C_ox W / L, and the square of V_G - V_T over two once the drain pinches it off (Wikipedia,
    MOSFET). The current rises with the square of the gate voltage.

    Approximate: it ignores the mobility falling with the field along the channel, so it is
    too big for short channels (this range, and `channel_with_velocity_limit`), ignores the
    weak inversion below threshold and the slow rise of the current with V_D after pinch-off.
    The 10 kT/e above threshold is a margin, not a fit: nothing here models the current there.
    """
    return agrees(current, channel_current(gate, drain, threshold, beta))


def _channel_with_velocity_limit(gate, drain, threshold, beta, length, saturation_field):
    """Follow a channel whose carriers level off in speed, v = mu E / (1 + E / E_c), and search for
    the current at which it is as long as the device.

    The gate voltage above threshold, less the channel's potential V at a point, makes a sheet
    charge C_ox (V_G - V_T - V). The current is W Q v, and is the same at every point, so a step
    dV of the potential takes the length dx = (beta L (V_G - V_T - V) / I - 1 / E_c) dV, with
    beta = mu C_ox W / L. These lengths are added from V = 0 to V_D in 16 midpoint steps (the sum is
    exact: it is linear in V), and the current is found by bisection. The drain is taken to be at
    or below the pinch-off, V_D <= V_G - V_T.
    """
    over = gate - threshold
    top = _lesser(drain, over)
    steps = 16

    def length_of(current):
        """The length that a channel carrying this current takes, in steps of V."""
        dv = top / steps
        total = 0 * length
        for i in range(steps):
            v = (i + exact("1/2")) * dv
            # beta L / current is a number of metres per volt squared.
            total += (beta * length * (over - v) / current - 1 / saturation_field) * dv
        return total

    # The current lies between a millionth of the linear current and the square law's saturation
    # current, and is the one at which the channel is as long as the device.
    low, high = beta * over * top / 2 * exact("1e-6"), beta * over * over
    for _ in range(80):
        mid = (low + high) / 2
        low, high = (low, mid) if middle(length_of(mid)) < middle(length) else (mid, high)
    return (low + high) / 2


def channel_with_velocity_limit(gate, drain, threshold, beta, length, saturation_field):
    """The drain current of the channel when the speed of the carriers levels off, at a drain
    voltage up to the pinch-off. With the speed and the charge of `_channel_with_velocity_limit`
    it is the square law divided by 1 + V_D / (E_c L), for V_D the smaller of V_D and V_G - V_T.
    This gives that without the search."""
    _need("A V^-2", beta=beta)
    _need("m", length=length)
    _need("V m^-1", saturation_field=saturation_field)
    over = gate - threshold
    top = _lesser(drain, over)
    return channel_current(gate, top, threshold, beta) / (1 + top / (saturation_field * length))


def saturation_field(velocity, mobility):
    """The field E_c at which carriers going v = mu E / (1 + E / E_c) reach half of their top
    speed: v_sat / mu."""
    _need("m s^-1", velocity=velocity)
    _need("m^2 V^-1 s^-1", mobility=mobility)
    return velocity / mobility


def _long_enough(gate, drain, threshold, beta, length, field):
    """The gate is above threshold and the drain is above zero and at or below pinch-off, so that
    the search for the current is bracketed."""
    if not _above_zero(beta, length, field, gate - threshold, drain):
        return False
    return middle(drain) <= middle(gate - threshold)


@reduction(
    of=_channel_with_velocity_limit,
    when=_long_enough,
    tried=[
        (
            quantity("2 V"),
            quantity("0.3 V"),
            quantity("0.7 V"),
            quantity("2 mA V^-2"),
            quantity("10 um"),
            quantity("1e6 V m^-1"),
        ),
        (
            quantity("3 V"),
            quantity("1.1 V"),
            quantity("0.7 V"),
            quantity("2 mA V^-2"),
            quantity("1 um"),
            quantity("1e6 V m^-1"),
        ),
        (
            quantity("2 V"),
            quantity("1.3 V"),
            quantity("0.7 V"),
            quantity("2 mA V^-2"),
            quantity("0.2 um"),
            quantity("1e6 V m^-1"),
        ),
    ],
    within=exact("1e-3"),
)
def velocity_limited_current(gate, drain, threshold, beta, length, saturation_field):
    """The current of a channel with a speed that levels off, at a drain below pinch-off."""
    return channel_with_velocity_limit(gate, drain, threshold, beta, length, saturation_field)


def common_source_point(supply, load, gate, threshold, beta):
    """The current and the drain voltage of a transistor with a resistor from the supply to its
    drain, source at zero: where the current of the channel meets Kirchhoff's law for the loop,
    V_DD = I R + V_DS. Found by bisection on the current."""
    _need("V", supply=supply)
    _need("ohm", load=load)
    low, high = 0 * supply / load, supply / load
    for _ in range(80):
        mid = (low + high) / 2
        drain = supply - mid * load
        low, high = (
            (mid, high)
            if middle(channel_current(gate, drain, threshold, beta)) > middle(mid)
            else (low, mid)
        )
    current = (low + high) / 2
    return current, supply - current * load


# A silicon channel to try the laws on. The mobility of its electrons and the oxide are chosen, as
# no transistor was measured for this program: 400 cm^2/(V s) is a round number below the 1400
# of bulk silicon (the electrons of a channel scatter off its surface), and the oxide is 10 nm of
# silicon dioxide, whose relative permittivity is 3.9 (Wikipedia, High-k dielectric). The flat-band
# voltage of -0.9 V is a round number for an n-type gate on a p-type body.
_OXIDE = oxide_capacitance(exact("3.9"), quantity("10 nm"))
_MOBILITY = quantity("400 cm^2 V^-1 s^-1")
_FLAT_BAND = quantity("-0.9 V")


def _saturation_speed(temperature):
    """The saturation drift speed of electrons in silicon, v_s0 / (1 + C e^(T/theta)), with
    v_s0 = 2.4e7 cm/s, C = 0.8 and theta = 600 K (Ioffe archive, Si, "Electrical properties")."""
    return quantity("2.4e7 cm/s") / (1 + exact("0.8") * exp(temperature / quantity("600 K")))


@theorem
def three_crystals_have_the_carriers_of_their_gaps_to_within_a_fifth_of_what_is_printed():
    """Silicon, germanium, and gallium arsenide at 300 K, from their gaps (Varshni's fit) and the
    states that their masses give (Ioffe archive). The sources print 1.0e10, 1.08e10 (Green, as
    quoted by Wikipedia) and 1.5e10 per cm^3 for silicon, 2.0e13 and 2.4e13 for germanium, and
    2.1e6 and 1.8e6 for gallium arsenide. The Ioffe numbers are worked out from fits that the same
    page gives, so they are not an independent test for Ge and GaAs: the 0.1% agreement with Ioffe
    for Ge says that the program reads the fits the way the page does.

    Nature disagrees by a fifth for silicon: the model is 18% below the lowest figure and 46%
    below the highest, which is 50% above the lowest. This is the hole mass (see `bands`). For
    gallium arsenide the model is 5% above the highest figure printed and 23% above the other,
    because only the Gamma valley is counted, and the archive's own states add the L and X valleys,
    which raises it further. The window of a fifth around the span of printed figures was set
    after these were seen. It notices a change in the model and is no measure of agreement.
    """
    gaps = {c: energy_gap(c, _room) for c in crystals}
    model = {c: intrinsic_carriers(c, _room) for c in crystals}

    def outside_the_span(crystal):
        """How far, as a share, the model is outside the printed figures (0 inside them)."""
        printed = printed_carriers(crystal)
        least, most = min(p.value for p in printed), max(p.value for p in printed)
        n = model[crystal].value
        return max(0, 1 - n / least, n / most - 1)

    return (
        abs(gaps["Si"] - quantity("1.12 eV")) < quantity("0.01 eV")
        and abs(gaps["Ge"] - quantity("0.661 eV")) < quantity("0.001 eV")
        # The page prints 1.424 eV for 300 K, and its own fit gives 1.4225: 1.5 meV apart.
        and abs(gaps["GaAs"] - quantity("1.424 eV")) < quantity("0.002 eV")
        and all(outside_the_span(c) < exact("1/5") for c in crystals)
        # The ordering follows the gaps: the smaller the gap, the more carriers.
        and model["Ge"] > model["Si"] > model["GaAs"]
        and gaps["Ge"] < gaps["Si"] < gaps["GaAs"]
        # Silicon is below its lowest printed figure, and by more than the two lowest differ.
        and exact("0.1") < 1 - model["Si"].value / min(p.value for p in printed_carriers("Si"))
        # The sources differ among themselves by 50% for silicon: more than the model is off.
        and max(p.value for p in printed_carriers("Si"))
        > exact("1.4") * min(p.value for p in printed_carriers("Si"))
    )


@theorem
def the_einstein_relation_gives_the_diffusion_coefficients_of_the_archive_but_for_one():
    """D = mu kT / e from the mobilities that the Ioffe archive gives (at most, as the archive says,
    1400 and 450 for Si; 3900 and 1900 for Ge; 8500 and 400 for GaAs) against its diffusion
    coefficients (36 and 12; 100 and 50; 200 and 10 cm^2/s). The tabulated numbers are taken to
    be uncertain by one in their last digit, which is my reading of their rounding.

    Nature, or the table, disagrees for the electrons of gallium arsenide: 8500 gives 220, and the
    table has 200 (10% less). Both are "at most" figures that need not come from the same
    sample. The other five agree to within the rounding.
    """
    pairs = {
        "Si e": ("1400", "36"),
        "Si h": ("450", "12"),
        "Ge e": ("3900", "100"),
        "Ge h": ("1900", "50"),
        "GaAs e": ("8500", "200"),
        "GaAs h": ("400", "10"),
    }
    agree = {}
    for name, (mobility, coefficient) in pairs.items():
        mu = quantity(f"{mobility} cm^2 V^-1 s^-1")
        found = measured(f"{coefficient}(1) cm^2/s", "ioffe-nsm")
        agree[name] = abs(einstein_diffusion(mu, _room).value - found.value) <= found.error
    return (
        all(v for name, v in agree.items() if name != "GaAs e")
        and not agree["GaAs e"]
        and exact("0.05")
        < einstein_diffusion(quantity("8500 cm^2 V^-1 s^-1"), _room) / quantity("200 cm^2/s") - 1
        < exact("0.15")
    )


@theorem
def a_junction_of_each_crystal_has_a_step_below_its_gap_that_the_filled_bands_confirm():
    """The step across an abrupt junction, found by filling the bands on both sides
    (`bands.junction_step`) against kT ln(N_A N_D / n_i^2) (`bands.junction_voltage`), for one
    doping of each crystal chosen to keep the carriers sparse and the dopants above 500 n_i.
    The step lies below the gap in each, as it must: otherwise the levels would cross the bands.
    """
    doping = {"Si": "1e16 cm^-3", "Ge": "2e17 cm^-3", "GaAs": "5e15 cm^-3"}
    checks = []
    for c in crystals:
        n = quantity(doping[c])
        nc, nv = band_states(c, _room)
        gap, ni = energy_gap(c, _room), intrinsic_carriers(c, _room)
        step = _bands.junction_step.raw(_room, n, n, nc, nv, gap)
        checks.append(
            _bands.junction_voltage(step, _room, n, n, ni, nc, nv)
            and 0 * step < step < gap / _e
            and _bands.junction_step.applies(_room, n, n, nc, nv, gap)
        )
    # Too lightly doped for Ge (under 500 n_i, which is 1e16): out of the range.
    nc, nv = band_states("Ge", _room)
    light = quantity("1e15 cm^-3")
    return all(checks) and not _bands.junction_step.applies(
        _room, light, light, nc, nv, energy_gap("Ge", _room)
    )


@theorem
def the_depletion_layer_narrows_going_forward_and_its_capacitance_shows_the_doping():
    """A silicon junction with 1e17 acceptors and 1e16 donors per cm^3. Its peak field is held
    against Poisson's equation with Boltzmann carriers (`junction_peak_field`, which stands in for
    that solution within 5%, and was seen to be at most 1% off in the cases it was tried on).

    The capacitance, taken as a plate capacitor of the width of the layer, falls as the
    reverse voltage grows, and 1 / C^2 is a line in the voltage whose slope gives the doping of the
    lighter side: 2 / (e eps slope) = N_A N_D / (N_A + N_D). That is how the doping of a diode is
    measured. The slope from the Poisson solution (two reverse voltages) is within 2% of the
    one of the formula, which is the claim; no measured capacitance is compared here.
    """
    ni = intrinsic_carriers("Si", _room)
    eps_r = relative_permittivity("Si")
    na, nd = quantity("1e17 cm^-3"), quantity("1e16 cm^-3")
    area = quantity("1 mm^2")

    def width(v):
        """The width at voltage v."""
        return depletion_width(_room, v, na, nd, ni, eps_r)

    def capacitance(v):
        """The capacitance of the area, by `circuits`, with the permittivity of silicon."""
        return eps_r * _circuits.plate_capacitance(area, width(v))

    low, high = quantity("-1 V"), quantity("-5 V")

    def slope(field):
        """d(1 / C^2) / dV between -1 V and -5 V, for a plate capacitor as wide as the layer that
        the peak field `field` (a function of the voltage) sets: (W / eps)^2."""

        def inverse_square(v):
            """1 / C^2 per area squared."""
            w = eps_r * _eps0 * field(v) * (1 / na + 1 / nd) / _e
            return (w / (eps_r * _eps0)) ** 2

        return (inverse_square(high) - inverse_square(low)) / (high - low)

    by_formula = slope(lambda v: junction_peak_field(_room, v, na, nd, ni, eps_r))
    by_poisson = slope(lambda v: junction_peak_field.raw(_room, v, na, nd, ni, eps_r))
    doping = -2 / (_e * eps_r * _eps0 * by_formula)
    return (
        width(0 * low) > width(quantity("0.1 V"))
        and width(low) < width(high)
        and capacitance(low) > capacitance(high)
        and abs(by_poisson / by_formula - 1) < exact("0.02")
        and abs(doping / (na * nd / (na + nd)) - 1) < exact("0.03")
        and agrees(capacitance(low) * width(low), eps_r * _eps0 * area)
        # Too far forward, the layer is gone and the formula refuses.
        and junction_peak_field.applies(_room, 0 * low, na, nd, ni, eps_r)
        and not junction_peak_field.applies(_room, quantity("0.6 V"), na, nd, ni, eps_r)
        and not junction_peak_field.applies(_room, 0 * low, na, quantity("1e14 cm^-3"), ni, eps_r)
    )


@theorem
def a_germanium_diode_needs_about_0_4_volt_less_than_a_silicon_one_for_the_same_current():
    """Two diodes alike in dopants (1e17 and 2e16 per cm^3), neutral regions (4 diffusion lengths,
    lifetime (1 microsecond, a round number and not measured) and mobilities (those of the Ioffe
    archive, at most 1400, 450 and 3900, 1900 cm^2/(V s)): only the crystal differs. The saturation
    current goes as n_i^2, and the voltage for a given current as kT ln(I / I_s), so the difference
    is the same for every current much above I_s.

    Wikipedia (Diode) gives a threshold voltage of 0.6 V to 0.7 V for silicon p-n diodes and
    0.25 V to 0.3 V for germanium, from which the difference is between 0.30 V and 0.45 V.
    That window comes from the table, and it is wide, because the table does not say at which
    current it applies. The model gives 0.42 V (0.63 V for silicon and 0.21 V for germanium at
    1 mA), inside it. Germanium also leaks 12 million times more (0.29 uA against 25 fA for 1 mm^2).
    """
    na, nd = quantity("1e17 cm^-3"), quantity("2e16 cm^-3")
    lifetime, area = quantity("1 us"), quantity("1 mm^2")
    mobility = {
        "Si": (quantity("1400 cm^2 V^-1 s^-1"), quantity("450 cm^2 V^-1 s^-1")),
        "Ge": (quantity("3900 cm^2 V^-1 s^-1"), quantity("1900 cm^2 V^-1 s^-1")),
    }

    def saturation(crystal):
        """The saturation current of a diode of this crystal, its area, with the contacts a
        diffusion length or more away."""
        ni = intrinsic_carriers(crystal, _room)
        d_e, d_h = (einstein_diffusion(m, _room) for m in mobility[crystal])
        l_e, l_h = diffusion_length(d_e, lifetime), diffusion_length(d_h, lifetime)
        return area * saturation_current_density(
            _room, na, nd, ni, d_h, d_e, l_h, l_e, 4 * l_h, 4 * l_e
        )

    current = quantity("1 mA")
    volts = {c: _bands.forward_voltage(current, saturation(c), _room) for c in ("Si", "Ge")}
    gap_si = energy_gap("Si", _room) / _e
    difference = volts["Si"] - volts["Ge"]
    return (
        quantity("0.30 V") < difference < quantity("0.45 V")
        and quantity("0.1 V") < volts["Ge"] < volts["Si"] < gap_si
        # The difference hardly depends on the current: at 100 uA it is within half a millivolt
        # (the "+ 1" of Shockley's equation matters a little for germanium, whose I_s is 0.3 uA).
        and abs(
            _bands.forward_voltage(quantity("100 uA"), saturation("Si"), _room)
            - _bands.forward_voltage(quantity("100 uA"), saturation("Ge"), _room)
            - difference
        )
        < quantity("0.5 mV")
    )


@theorem
def a_diode_in_series_with_a_resistor_settles_where_kirchhoffs_law_holds():
    """A silicon diode of 1 mm^2 (the saturation current of the neutral regions, 4 diffusion
    lengths wide) with 1 kilohm and a 5 V source. The current and the diode voltage are found by
    bisection. The voltages around the loop sum to zero by `circuits.voltages_balance`, the
    resistor obeys `circuits.ohm`, and Shockley's equation holds at that voltage, in its range.
    Doubling the resistance, the current falls by under a half, because the diode takes
    more voltage: it is no resistor.
    """
    ni = intrinsic_carriers("Si", _room)
    d_e = einstein_diffusion(quantity("1400 cm^2 V^-1 s^-1"), _room)
    d_h = einstein_diffusion(quantity("450 cm^2 V^-1 s^-1"), _room)
    life = quantity("1 us")
    l_e, l_h = diffusion_length(d_e, life), diffusion_length(d_h, life)
    na, nd = quantity("1e17 cm^-3"), quantity("2e16 cm^-3")
    saturation = quantity("1 mm^2") * saturation_current_density(
        _room, na, nd, ni, d_h, d_e, l_h, l_e, 4 * l_h, 4 * l_e
    )
    supply, resistor = quantity("5 V"), quantity("1 kohm")
    current, diode = operating_point(supply, resistor, saturation, _room)
    twice, _ = operating_point(supply, 2 * resistor, saturation, _room)
    built_in = _bands.built_in_voltage(_room, na, nd, ni)
    return (
        quantity("0.5 V") < diode < built_in
        and _circuits.voltages_balance(
            quantity("1 cm"), quantity("1 kHz"), [supply, -diode, -current * resistor]
        )
        and _circuits.ohm(supply - diode, current, resistor, quantity("0 ohm/A"))
        and _bands.shockley(current, saturation, diode, _room, built_in)
        and twice > current / 2
        and twice < current
        # The range of the saturation current: regions from a fifth of a diffusion length to
        # eight of them. 1 um is under a fifth of 35 um.
        and saturation_current_density.applies(
            _room, na, nd, ni, d_h, d_e, l_h, l_e, 4 * l_h, 4 * l_e
        )
        and not saturation_current_density.applies(
            _room, na, nd, ni, d_h, d_e, l_h, l_e, quantity("1 um"), 4 * l_e
        )
    )


@theorem
def the_square_law_has_a_linear_and_a_saturated_branch_that_meet_at_pinch_off():
    """A silicon channel (mobility 400 cm^2/(V s), 10 nm of oxide, 20 by 1 micrometres, threshold
    voltage from 1e17 acceptors per cm^3) at 2 V on the gate.

    Nothing flows below threshold or with the drain below the source. The linear branch ends
    at V_D = V_G - V_T, where the two branches agree in value and in slope. In saturation the drain
    voltage changes nothing, and doubling V_G - V_T gives four times the current. The
    transconductance is 2 I / (V_G - V_T). For a drain of 10 mV the channel is a resistor of
    1 / (beta (V_G - V_T)), to within the share V_D / (2 (V_G - V_T)) that the square leaves out.
    """
    ni = intrinsic_carriers("Si", _room)
    eps_r = relative_permittivity("Si")
    acceptors = quantity("1e17 cm^-3")
    derived = threshold_voltage(_FLAT_BAND, _room, acceptors, ni, eps_r, _OXIDE)
    # The branches are compared at the exact threshold of 0.42 V, so that the bound that the
    # worked-out one carries does not blur which branch a drain voltage a microvolt off is on.
    vt = quantity("0.42 V")
    # The same goes for beta, whose constants carry bounds: 2.76 mA/V^2 is `mu C_ox W / L` here.
    worked_out = transconductance_parameter(_MOBILITY, _OXIDE, quantity("20 um"), quantity("1 um"))
    beta = quantity("2.76 mA V^-2")
    gate = quantity("2 V")
    over = gate - vt
    pinch = over
    step = quantity("1 uV")
    small = quantity("10 mV")
    return (
        abs(_OXIDE - quantity("3.45e-3 F m^-2")) < quantity("0.01e-3 F m^-2")
        and abs(derived - vt) < quantity("0.01 V")
        and abs(worked_out / beta - 1) < exact("0.002")
        and quantity("0.4 V")
        < fermi_potential(_room, acceptors, ni)
        < energy_gap("Si", _room) / (2 * _e)
        and channel_current(vt - quantity("0.1 V"), quantity("1 V"), vt, beta)
        == 0 * beta * quantity("1 V^2")
        and channel_current(gate, -quantity("1 V"), vt, beta) == 0 * beta * quantity("1 V^2")
        # The branches meet, in value and in slope, at pinch-off.
        and abs(
            channel_current(gate, pinch - step, vt, beta)
            - channel_current(gate, pinch + step, vt, beta)
        )
        < beta * step * step * 2
        and agrees(channel_current(gate, pinch, vt, beta), beta * over**2 / 2)
        and channel_current(gate, over + quantity("1 V"), vt, beta)
        == channel_current(gate, over, vt, beta)
        and agrees(
            channel_current(vt + 2 * over, 3 * over, vt, beta),
            4 * channel_current(vt + over, 3 * over, vt, beta),
        )
        # gm = 2 I / (V_G - V_T), since the square is exact for a difference across a middle.
        and agrees(
            (
                channel_current(gate + quantity("1 mV"), pinch + quantity("1 V"), vt, beta)
                - channel_current(gate - quantity("1 mV"), pinch + quantity("1 V"), vt, beta)
            )
            / quantity("2 mV"),
            2 * channel_current(gate, pinch + quantity("1 V"), vt, beta) / over,
        )
        and abs(channel_current(gate, small, vt, beta) / beta / (over * small) - 1)
        < small / (2 * over) * exact("1.01")
    )


@theorem
def a_gate_over_a_more_heavily_doped_body_needs_more_voltage_to_switch_on():
    """The threshold voltage rises with doping: 1e16, 1e17, and 1e18 acceptors per cm^3 give
    thresholds in that order, each between flat band and flat band plus 2 phi_F plus the voltage
    that holds the depletion charge. A thicker oxide raises it too. All of these follow from
    the formula. No threshold voltage was measured for this program.
    """
    ni = intrinsic_carriers("Si", _room)
    eps_r = relative_permittivity("Si")
    thresholds = [
        threshold_voltage(_FLAT_BAND, _room, quantity(n), ni, eps_r, _OXIDE)
        for n in ("1e16 cm^-3", "1e17 cm^-3", "1e18 cm^-3")
    ]
    thick = oxide_capacitance(exact("3.9"), quantity("20 nm"))
    return (
        thresholds[0] < thresholds[1] < thresholds[2]
        and all(t > _FLAT_BAND for t in thresholds)
        and threshold_voltage(_FLAT_BAND, _room, quantity("1e17 cm^-3"), ni, eps_r, thick)
        > thresholds[1]
        # The bands bend by 2 phi_F = 0.84 V at the surface, less than the gap of 1.12 eV.
        and 2 * fermi_potential(_room, quantity("1e17 cm^-3"), ni) < energy_gap("Si", _room) / _e
    )


@theorem
def a_short_channel_carries_less_than_the_square_law_says_and_is_nearer_linear():
    """With carriers that reach a top speed (v_s = 1.0e7 cm/s at 300 K from the Ioffe archive) the
    critical field is E_c = v_s / mu = 2.6e4 V/cm for the mobility of 400 cm^2/(V s), and a channel
    of 10 micrometres has E_c L = 26 V.

    Long: with 1 V above threshold the velocity limit takes 3.8% (inside the range of
    `square_law`, 5%), and doubling V_G - V_T gives 3.9 times the current. Short: at 1 micrometre,
    E_c L = 2.6 V, the square law is 38% too high and out of its range, and at 0.1 micrometre it is
    4.8 times too high, and doubling the overdrive gives under 2.5 times the current, nearer
    linear than quadratic, as Wikipedia (MOSFET) says of short channels. The speed form
    v = mu E / (1 + E / E_c) is a simple model, not measured.
    """
    ni = intrinsic_carriers("Si", _room)
    vt = threshold_voltage(
        _FLAT_BAND, _room, quantity("1e17 cm^-3"), ni, relative_permittivity("Si"), _OXIDE
    )
    field = saturation_field(_saturation_speed(_room), _MOBILITY)

    def current(length, over):
        """The current at pinch-off, as the model that levels off finds it, and the square
        law's, for a channel of this length and the width that makes beta."""
        beta = transconductance_parameter(_MOBILITY, _OXIDE, 20 * length, length)
        raw = velocity_limited_current.raw(vt + over, over, vt, beta, length, field)
        return raw, channel_current(vt + over, over, vt, beta), beta

    one, two = quantity("1 V"), quantity("2 V")
    ratios = {}
    for name, length in (
        ("long", quantity("10 um")),
        ("1 um", quantity("1 um")),
        ("0.1 um", quantity("0.1 um")),
    ):
        raw1, law1, _ = current(length, one)
        raw2, _, _ = current(length, two)
        ratios[name] = (law1 / raw1, raw2 / raw1)
    beta_long = transconductance_parameter(_MOBILITY, _OXIDE, quantity("200 um"), quantity("10 um"))
    beta_short = transconductance_parameter(_MOBILITY, _OXIDE, quantity("2 um"), quantity("0.1 um"))
    return (
        abs(field - quantity("2.6e6 V m^-1")) < quantity("0.1e6 V m^-1")
        and abs(ratios["long"][0] - exact("1.038")) < exact("0.003")
        and exact("3.7") < ratios["long"][1] < exact("3.95")
        and abs(ratios["1 um"][0] - exact("1.38")) < exact("0.03")
        and abs(ratios["0.1 um"][0] - exact("4.8")) < exact("0.3")
        and ratios["0.1 um"][1] < exact("2.5")
        # The reduction holds up to pinch-off, and stops past it.
        and velocity_limited_current.applies(vt + one, one, vt, beta_long, quantity("10 um"), field)
        and not velocity_limited_current.applies(
            vt + one, 2 * one, vt, beta_long, quantity("10 um"), field
        )
        # The law holds a case on each side of its range.
        and square_law.applies(
            channel_current(vt + one, one, vt, beta_long),
            vt + one,
            one,
            vt,
            beta_long,
            quantity("10 um"),
            field,
            _room,
        )
        and not square_law.applies(
            channel_current(vt + one, one, vt, beta_short),
            vt + one,
            one,
            vt,
            beta_short,
            quantity("0.1 um"),
            field,
            _room,
        )
        # Too close to threshold (under 10 kT/e) is out of range too, and so is a drain below zero.
        and not square_law.applies(
            quantity("0 A"),
            vt + quantity("0.1 V"),
            one,
            vt,
            beta_long,
            quantity("10 um"),
            field,
            _room,
        )
        and not square_law.applies(
            quantity("0 A"), vt + one, -one, vt, beta_long, quantity("10 um"), field, _room
        )
    )


@theorem
def a_load_resistor_puts_a_transistor_in_saturation_if_light_and_in_the_linear_region_if_heavy():
    """A 5 V supply and the channel above, with a resistor from the supply to the drain. The
    drain voltage that Kirchhoff's law gives is, for a load of 2 kilohm, below the overdrive, so the
    channel is linear; for 100 ohms it is above the overdrive, so it is saturated. In each, the
    voltages around the loop sum to zero by `circuits.voltages_balance`.
    """
    ni = intrinsic_carriers("Si", _room)
    vt = threshold_voltage(
        _FLAT_BAND, _room, quantity("1e17 cm^-3"), ni, relative_permittivity("Si"), _OXIDE
    )
    beta = transconductance_parameter(_MOBILITY, _OXIDE, quantity("20 um"), quantity("1 um"))
    gate, supply = quantity("2 V"), quantity("5 V")
    over = gate - vt
    results = []
    for load in (quantity("2 kohm"), quantity("100 ohm")):
        current, drain = common_source_point(supply, load, gate, vt, beta)
        results.append((current, drain))
    heavy, light = results
    return (
        heavy[1] < over < light[1]
        and all(
            _circuits.voltages_balance(quantity("1 cm"), quantity("1 kHz"), [supply, -c * r, -d])
            for (c, d), r in zip(results, (quantity("2 kohm"), quantity("100 ohm")), strict=True)
        )
        # A light load lets the saturated current through, and a heavy one holds it below that.
        and abs(light[0] / (beta * over**2 / 2) - 1) < exact("1e-6")
        and heavy[0] < light[0]
    )


# ---------------------------------------------------------------------------------------------
# A metal on a semiconductor: the Schottky barrier
# ---------------------------------------------------------------------------------------------

# A metal pressed onto an n-type semiconductor meets its conduction band at a step, the barrier
# Phi_B. In the ideal picture (Schottky and Mott) it is the work function of the metal less the
# affinity of the semiconductor; real contacts pin it nearer the middle of the gap. Electrons
# cross it by heat alone, as from a hot cathode (Richardson and Dushman): j0 = A* T^2
# exp(-Phi_B / kT) with A* = e m* k^2 / (2 pi^2 hbar^3), about 120 (m*/m) A cm^-2 K^-2, and a
# bias V lowers the step from the semiconductor's side, so that j = j0 (e^(eV/kT) - 1).
_SCHOTTKY = (
    "Trushin, Theory of thermionic emission from a two-dimensional conductor and its "
    "application to a graphene-semiconductor Schottky junction, Appl. Phys. Lett. 112, 171109 "
    "(2018), doi:10.1063/1.5027271, arXiv:1802.09543, eq. 1, the Richardson-Dushman law and the "
    "barrier as work function less affinity; after Crowell, Solid-State Electron. 8, 395 (1965)"
)


def richardson_constant(mass_ratio=1):
    """A* = e m* k^2 / (2 pi^2 hbar^3), for electrons of m* = `mass_ratio` free masses."""
    _need(None, mass_ratio=mass_ratio)
    hbar = _constants.reduced_planck
    return _e * mass_ratio * _electron.mass * _k**2 / (2 * pi**2 * hbar**3)


def schottky_barrier(work_function, affinity):
    """Phi_B = Phi_m - chi, the ideal step from a metal into an n-type conduction band. A metal
    whose work function is not above the affinity makes no step: the contact is ohmic."""
    _need("eV", work_function=work_function, affinity=affinity)
    if not work_function > affinity:
        raise ChemError("a work function not above the affinity makes no barrier: it is ohmic")
    return work_function - affinity


def schottky_saturation(barrier, temperature, mass_ratio=1):
    """j0 = A* T^2 exp(-Phi_B / kT): the current density that heat alone carries over the
    barrier, the same each way with no bias."""
    _need("eV", barrier=barrier)
    _need("K", temperature=temperature)
    return richardson_constant(mass_ratio) * temperature**2 * exp(-barrier / (_k * temperature))


def _a_step_well_above_the_heat(current, voltage, barrier, temperature, mass_ratio):
    """A barrier at least 3 kT high, a temperature and a mass above zero, and a forward bias
    that leaves at least 3 kT of the barrier standing; the voltage is in volts."""
    kinds = ((barrier, _eV), (voltage, quantity("1 V")), (temperature, _room))
    if not all(isinstance(x, Quantity) and x.dimension == unit.dimension for x, unit in kinds):
        return False
    try:
        _need(None, mass_ratio=mass_ratio)
    except ChemError:
        return False
    heat = 3 * _k * temperature
    return (
        _above_zero(temperature, mass_ratio) and barrier >= heat and barrier - _e * voltage >= heat
    )


@law(when=_a_step_well_above_the_heat, source=_SCHOTTKY)
def thermionic_emission_over_a_barrier(current, voltage, barrier, temperature, mass_ratio):
    """The current density through a metal on an n-type semiconductor at a bias V is
    A* T^2 exp(-Phi_B / kT) (e^(eV/kT) - 1).

    Approximate: an ideal contact, with no tunnelling through the barrier, no lowering of it by
    the image charge, no resistance in series, and a barrier that does not move with the bias;
    measured diodes need an ideality factor a little above 1 in the exponent.
    """
    heat = _k * temperature
    weight = richardson_constant(mass_ratio) * temperature**2
    # The barrier is taken out as one factor, so that its uncertainty is not counted twice. When
    # that factor is too small to tell from zero, or the factored form is too uncertain to
    # compare, the two exponents are taken together instead, so that a shared uncertainty
    # cancels and a current the bias makes large enough to read is still compared, and not zero.
    factor = exp(-barrier / heat)
    try:
        resolved = factor > 0
    except ChemError:  # its bounds reach zero
        resolved = False
    if resolved:
        try:
            return agrees(current, weight * factor * (exp(_e * voltage / heat) - 1))
        except ChemError:
            pass
    try:  # with no bias the current is exactly zero, whatever the two exponents round to
        unbiased = voltage == 0 * voltage
    except ChemError:
        unbiased = False
    if unbiased:
        return agrees(current, 0 * weight)
    over = exp((_e * voltage - barrier) / heat) - factor
    try:
        bool(over > 0)
    except ChemError as error:
        raise ChemError("the current is too small to tell from zero at this bias") from error
    return agrees(current, weight * over)


@theorem
def a_free_electron_crosses_with_a_richardson_constant_of_120_amperes():
    """A* for the free electron mass is 120.17 A cm^-2 K^-2; for m* = 0.26, as for the electrons
    of silicon along one axis, about 31."""
    unit = quantity("1 A cm^-2 K^-2")
    free = richardson_constant() / unit
    return exact("120.1") < free < exact("120.2") and agrees(
        richardson_constant(exact("0.26")) / unit, exact("0.26") * free
    )


@theorem
def a_tenth_of_a_volt_more_barrier_lets_fifty_times_less_through_at_room_temperature():
    """j0 falls as exp(-Phi_B / kT): at 300 K, kT is 25.85 meV, so 0.1 eV more barrier divides
    j0 by about 48. A gold contact, work function 5.1 eV, on silicon, affinity 4.05 eV, has an
    ideal barrier of 1.05 eV and lets through about 2.5e-11 A/cm^2 with no bias."""
    low = schottky_saturation(quantity("0.7 eV"), _room)
    high = schottky_saturation(quantity("0.8 eV"), _room)
    gold = schottky_barrier(quantity("5.1 eV"), quantity("4.05 eV"))
    leak = schottky_saturation(gold, _room) / quantity("1 A/cm^2")
    return (
        exact(47) < low / high < exact(49)
        and agrees(gold, quantity("1.05 eV"))
        and exact("2e-11") < leak < exact("3e-11")
    )


def _refused(law, *values):
    """Whether the law raises ChemError rather than judge these values."""
    try:
        law(*values)
    except ChemError:
        return True
    return False


@theorem
def a_schottky_diode_passes_forward_and_holds_back_its_saturation_in_reverse():
    """Over a barrier of 0.7 eV at 300 K, a forward bias of 0.3 V lets e^(0.3/0.02585) - 1, about
    110,000, times j0 through; a reverse bias of 0.3 V lets through j0 the other way, to a part in
    100,000. The law refuses a barrier lower than 3 kT and a forward bias that flattens it. It holds
    at 1 mV for a barrier known to 0.0125%, 0.1 V short of a barrier known to 0.3%, and at 0.1 K for
    a bias 0.1 mV short of the barrier, where j0 alone is too small to tell from zero; there a
    current of zero is refused, and at 1 mV, where the current itself is too small to tell from
    zero, the law refuses to judge; with no bias at all it still takes the current of zero."""
    barrier, law = quantity("0.7 eV"), thermionic_emission_over_a_barrier
    j0 = schottky_saturation(barrier, _room)
    forward = diode_current_density(j0, quantity("0.3 V"), _room)
    reverse = diode_current_density(j0, quantity("-0.3 V"), _room)
    known = quantity("0.8 eV") * Quantity.bounded(exact(1), _PLAIN, exact("0.000125"))
    small = quantity("0.001 V")
    trickle = diode_current_density(schottky_saturation(known, _room), small, _room)
    cold, near = quantity("0.1 K"), quantity("0.7999 V")
    over = quantity("0.8 eV") - _e * near
    frozen = richardson_constant() * cold**2 * exp(-over / (_k * cold))
    shared = quantity("0.8 eV") * Quantity.bounded(exact(1), _PLAIN, exact("0.003"))
    short = shared / _e - quantity("0.1 V")
    heat = _k * _room
    pulled = (exp((_e * short - shared) / heat) - exp(-shared / heat)) * _room**2
    return (
        law(trickle, small, known, _room, 1)
        and law(frozen, near, quantity("0.8 eV"), cold, 1)
        and not law(0 * frozen, quantity("0.77555 V"), quantity("0.77565 eV"), cold * 3 / 2, 1)
        and _refused(law, 0 * frozen, small, quantity("0.8 eV"), cold, 1)
        and law(0 * frozen, quantity("0 V"), quantity("0.8 eV"), cold, 1)
        and law(richardson_constant() * pulled, short, shared, _room, 1)
        and exact(100000) < forward / j0 < exact(120000)
        and abs(reverse / j0 + 1) < exact("1e-5")
        and law(forward, quantity("0.3 V"), barrier, _room, 1)
        and not law(2 * forward, quantity("0.3 V"), barrier, _room, 1)
        and not law.applies(j0, quantity("0 V"), quantity("0.05 eV"), _room, 1)
        and not law.applies(j0, quantity("0.65 V"), barrier, _room, 1)
    )
