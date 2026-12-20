"""What temperature and pressure do to a balance, and to the heat of a reaction.

`equilibrium` finds a constant at one temperature, and `thermodynamics` gets it from a heat and an
entropy at 298 K. Here the temperature moves. Three things carry it:

- Kirchhoff: a reaction's heat changes with temperature by the change in heat capacity, so
  H(T2) = H(T1) + the integral of dCp from T1 to T2. Heat capacities, enthalpies, and entropies of
  N2, H2, and NH3 come from the Shomate fits in the NIST Chemistry WebBook (NIST-JANAF tables,
  Chase 1998).
- Gibbs and Helmholtz: d(G/T)/dT = -H/T^2, and so d ln K/dT = H/(R T^2), which is van 't Hoff's
  equation. If the heat were fixed, ln K would be a straight line in 1/T.
- Le Chatelier: for ideal gases K does not change with pressure, but the fractions do. Writing K
  in mole fractions gives Kx = K (p0/P)^dn, where dn is the change in moles of gas.

The Haber reaction N2 + 3 H2 -> 2 NH3 is held against measurements. Its constant was predicted from
298 K data for temperatures of 1023 to 1273 K, and for pressures up to 300 atm.

Approximate. Where it stands, in log10 of the constant of NH3 from the elements, at 1 atm:

    Haber and Le Rossignol, 5 points, 1023 to 1273 K: 4 of 5 agree with the prediction, once the
    bound of the heat of formation of NH3, the rounding of the temperature to a whole kelvin, and
    the rounding of the printed constant are counted in. Those are the whole budget, and each comes
    from the source of the number it belongs to. The one that does not, at 1074 K, misses by
    0.0006.
    Jost, 7 points, 958 to 1313 K: none agree, 0.13 to 0.18 away, all on one side. Jost and Haber
    and Le Rossignol differ by 0.18 with each other at 1273 K, which no rounding explains, so the
    scatter of the measurements of that day is of that size.
    A heat held at its 298 K value, in van 't Hoff's line: 0.5 to 0.75 too high at every point,
    a factor of 3 to 5. The heat grows from -91.9 to -111.8 kJ/mol over that range, because
    the reaction loses 44 J/(mol K) of heat capacity.

Le Chatelier's pressure rule is shown for every pressure. For the fraction of NH3 from the same K,
the central value is 2 to 4% off the measurements at 50 atm, 0 to 1% at 100 atm, and 10 to 12% too
low at 300 atm. Those are only what was seen. What the theorems ask is whether the prediction
agrees once its own error budget is counted in: the bound of the heat of formation of NH3, and 0
to 3% of inert gas in the mixture (the source says the mixtures held 3%), against the rounding of
the printed fraction. With that, all 8 points at 50 and 100 atm agree, and the 3 at 300 atm do not,
the prediction staying below the measurement even at the top of its budget. Real nitrogen,
hydrogen, and ammonia are not ideal at 300 atm, where K itself changes with pressure (Gillespie
1925), which is the likely reason, but the program has no fugacities to show it. The ratio of
hydrogen to nitrogen of the mixtures was a little off 3, by an amount that the source does not
give, so it is not in the budget. The entropies and heat capacities have no bound either.

The standard entropies and heat capacities are used as the fits give them, with no bound: the
source states none for the fits. The heat of formation of NH3 has the bound the source gives. A
bound on a prediction therefore covers that one and not the rest.
"""

use("sources")

_thermodynamics = use("thermodynamics")
_equilibrium = use("equilibrium")
_R = use("constants").gas_constant

_BAR = quantity("1 bar")
_ATMOSPHERE = quantity("1 atm")
_KELVIN = quantity("1 K")
_REFERENCE = quantity("298.15 K")
_MOLE_KELVIN = quantity("1 J mol^-1 K^-1")


def _fit(low, high, *numbers):
    """One range of a Shomate fit: from `low` to `high` in kelvin, and the numbers A to G, then H.

    `H` is the heat of formation at 298.15 K that the fit was made around. The enthalpy has it
    taken away again, so that it counts from there.
    """
    return (quantity(f"{low} K"), quantity(f"{high} K"), tuple(exact(n) for n in numbers))


# The Shomate fits of NIST-JANAF (Chase 1998, J. Phys. Chem. Ref. Data, Monograph 9), as given in
# the NIST Chemistry WebBook, https://webbook.nist.gov, release 69. Cp = A + B t + C t^2 + D t^3 +
# E / t^2 in J/(mol K), with t the temperature over 1000 K. Each range lists A, B, C, D, E, F, G,
# and H. The ranges are those of the book: nitrogen from 100 K, as no measurement here is below
# 298 K.
_SHOMATE = {
    nitrogen: [
        _fit(
            100,
            500,
            "28.98641",
            "1.853978",
            "-9.647459",
            "16.63537",
            "0.000117",
            "-8.671914",
            "226.4168",
            "0",
        ),
        _fit(
            500,
            2000,
            "19.50583",
            "19.88705",
            "-8.598535",
            "1.369784",
            "0.527601",
            "-4.935202",
            "212.3900",
            "0",
        ),
    ],
    hydrogen: [
        _fit(
            298,
            1000,
            "33.066178",
            "-11.363417",
            "11.432816",
            "-2.772874",
            "-0.158558",
            "-9.980797",
            "172.707974",
            "0",
        ),
        _fit(
            1000,
            2500,
            "18.563083",
            "12.257357",
            "-2.859786",
            "0.268238",
            "1.977990",
            "-1.147438",
            "156.288133",
            "0",
        ),
    ],
    ammonia: [
        _fit(
            298,
            1400,
            "19.99563",
            "49.77119",
            "-15.37599",
            "1.921168",
            "0.189174",
            "-53.30667",
            "203.8591",
            "-45.89806",
        ),
    ],
}

# Heats of formation at 298.15 K, in the gas, of the species above, and the book that says so. The
# elements have none, by definition. NH3 is -45.94 +- 0.35 kJ/mol from the CODATA review (Cox,
# Wagman, and others, 1984), as given in the NIST Chemistry WebBook.
HEATS_OF_FORMATION = {
    nitrogen: quantity("0 kJ/mol"),
    hydrogen: quantity("0 kJ/mol"),
    # Cox and Wagman (1984), as listed on the WebBook ammonia page.
    ammonia: measured("-45.94(35) kJ/mol", "nist-webbook"),
}


# The same, for ammonia, as the Shomate fit itself was made around: Chase 1998, -45.898 kJ/mol,
# which the book gives with no bound. It is for holding formulas against each other and against the
# spread of the measurements, where one bound would swamp what is being asked. A claim about
# nature uses `HEATS_OF_FORMATION` above, with its bound.
CENTRAL_HEATS_OF_FORMATION = {
    nitrogen: quantity("0 kJ/mol"),
    hydrogen: quantity("0 kJ/mol"),
    ammonia: quantity("-45.898 kJ/mol"),
}


def _range_of(species, temperature):
    """The numbers A to H of the fit that covers this temperature."""
    if species not in _SHOMATE:
        raise ChemError(
            f"no heat capacity of {species} is listed: only nitrogen, hydrogen, and ammonia are"
        )
    for low, high, numbers in _SHOMATE[species]:
        if low <= temperature <= high:
            return numbers
    low, high = _SHOMATE[species][0][0], _SHOMATE[species][-1][1]
    raise ChemError(f"the fit of {species} covers {low} to {high}, and not {temperature}")


def _cp_form(numbers, temperature):
    """Cp from the numbers A to E of a Shomate fit: A + B t + C t^2 + D t^3 + E / t^2."""
    a, b, c, d, e = numbers[:5]
    t = temperature / quantity("1000 K")
    return (a + b * t + c * t**2 + d * t**3 + e / t**2) * _MOLE_KELVIN


def _enthalpy_form(numbers, temperature):
    """H - H(298.15 K) from a fit, in kJ/mol.

    It is A t + B t^2 / 2 + C t^3 / 3 + D t^4 / 4 - E / t + F - H.
    """
    a, b, c, d, e, f, _, h = numbers
    t = temperature / quantity("1000 K")
    return (a * t + b * t**2 / 2 + c * t**3 / 3 + d * t**4 / 4 - e / t + f - h) * quantity(
        "1 kJ/mol"
    )


def _entropy_form(numbers, temperature):
    """S from a fit: A ln t + B t + C t^2 / 2 + D t^3 / 3 - E / (2 t^2) + G."""
    a, b, c, d, e, _, g, _ = numbers
    t = temperature / quantity("1000 K")
    return (a * log(t) + b * t + c * t**2 / 2 + d * t**3 / 3 - e / (2 * t**2) + g) * _MOLE_KELVIN


def heat_capacity(species, temperature):
    """The heat capacity of a gas at constant pressure, per mole, from NIST-JANAF."""
    return _cp_form(_range_of(species, temperature), temperature)


def enthalpy_gained(species, temperature):
    """The heat a mole of gas takes in warming from 298.15 K to this temperature.

    That is the integral of its heat capacity from 298.15 K, as the fit was made to give.
    """
    return _enthalpy_form(_range_of(species, temperature), temperature)


def entropy(species, temperature):
    """The entropy of a mole of gas at 1 bar and this temperature, third-law, from NIST-JANAF."""
    return _entropy_form(_range_of(species, temperature), temperature)


def reaction_heat_at(r, temperature, formation=HEATS_OF_FORMATION):
    """The heat of a reaction of gases at this temperature, by Kirchhoff's law.

    H(T) = H(298.15 K) + the integral of the change in Cp. By Hess's law, the integral for the
    reaction is the sum of the integrals of its species. The temperature is where all the
    fits hold: 298 K up to 1000 K, or 1400 K without hydrogen's second range.
    """
    return _thermodynamics.reaction_enthalpy(r, formation) + heat_gained(r, temperature)


def heat_gained(r, temperature):
    """What the heat of a reaction gains in warming from 298.15 K.

    That is the integral of its change in Cp.
    """
    grown = {
        s: enthalpy_gained(s, temperature) for s in (*r.reactants.amounts, *r.products.amounts)
    }
    return _thermodynamics.reaction_enthalpy(r, grown)


def reaction_entropy_at(r, temperature):
    """The entropy change of a reaction of gases at 1 bar and this temperature.

    `reaction_enthalpy` is a sum of products minus reactants, which Hess's law says of any
    quantity per mole, entropy included.
    """
    every = {s: entropy(s, temperature) for s in (*r.reactants.amounts, *r.products.amounts)}
    return _thermodynamics.reaction_enthalpy(r, every)


def ln_equilibrium_constant_at(r, temperature, formation=HEATS_OF_FORMATION):
    """The natural log of the constant of a reaction of gases, which is -G / R T.

    It comes from Kirchhoff's law and the entropies.

    The log carries the bound of the heat of formation as it is, which a constant made from it
    stretches until two constants cannot be told apart.
    """
    standard = _thermodynamics.gibbs_change(
        reaction_heat_at(r, temperature, formation),
        temperature,
        reaction_entropy_at(r, temperature),
    )
    return -standard / (_R * temperature)


def equilibrium_constant_at(r, temperature, formation=HEATS_OF_FORMATION):
    """The equilibrium constant of a reaction of gases, from Kirchhoff's law and the entropies."""
    return exp(ln_equilibrium_constant_at(r, temperature, formation))


def van_t_hoff_ln_constant(ln_k1, t1, t2, enthalpy):
    """The log of the constant at `t2`, if the heat stayed `enthalpy` from `t1` on."""
    return ln_k1 + enthalpy / _R * (1 / t1 - 1 / t2)


def _enthalpy_barely_moves(ln_k1, t1, ln_k2, t2, enthalpy, heat_capacity_change):
    """The change in heat capacity times the temperature span is under a tenth of the heat."""
    return abs(heat_capacity_change * (t2 - t1)) * 10 < abs(enthalpy)


@law(
    when=_enthalpy_barely_moves,
    source=(
        "Wikipedia, Van 't Hoff equation, "
        "https://en.wikipedia.org/wiki/Van_%27t_Hoff_equation, read on 2026-12-20"
    ),
    source=(
        "Wikipedia, Van 't Hoff equation, "
        "https://en.wikipedia.org/wiki/Van_%27t_Hoff_equation, read on 2026-12-20"
    ),
)
def van_t_hoff(ln_k1, t1, ln_k2, t2, enthalpy, heat_capacity_change):
    """ln K changes by the heat over R times the change in 1/T, if the heat is held fixed.

    Approximate: the heat grows by the change in heat capacity, a share of 1/10 of it at the end of
    the range. The constants then lie within a tenth of the change of ln K. `ln_k1` and `ln_k2` are
    the logs of the constants at `t1` and `t2`, and the heat is that of the reaction as written,
    per mole.
    """
    seen = ln_k2 - ln_k1
    predicted = enthalpy / _R * (1 / t1 - 1 / t2)
    return abs(seen - predicted) * 10 < abs(predicted)


def gas_moles_change(r):
    """The moles of gas the products have, less those of the reactants.

    Count only gases: leave pure solids, liquids, and solvents out of the reaction.
    """
    return sum(r.products.amounts.values()) - sum(r.reactants.amounts.values())


def fractions_constant(r, k, pressure):
    """The balance in mole fractions of ideal gases: K times (standard / total pressure)^dn."""
    return k * (pressure / _BAR) ** (-gas_moles_change(r))


def _under_100_bar(r, k, pressure, fractions):
    """The total pressure is at most 100 bar."""
    return pressure <= 100 * _BAR


@law(
    when=_under_100_bar,
    source=(
        "OpenStax Chemistry 2e, §9.3, Stoichiometry of Gaseous Substances, Mixtures, and "
        "Reactions (Dalton's law); OpenStax Chemistry 2e, §13.2, Equilibrium Constants"
    ),
    source=(
        "OpenStax Chemistry 2e, §9.3, Stoichiometry of Gaseous Substances, Mixtures, and "
        "Reactions (Dalton's law); OpenStax Chemistry 2e, §13.2, Equilibrium Constants"
    ),
)
def ideal_mixture_balance(r, k, pressure, fractions):
    """A mixture of gases is at its balance if its partial pressures give mass action.

    The partial pressure of each is its fraction of the total, and they add up to it (Dalton).
    Approximate: it takes the gases as ideal. For nitrogen, hydrogen, and ammonia the mole fraction
    agrees with the measured one to 100 atm, within the bound of the heat of formation, and at 300
    atm it is 10 to 12% too low and disagrees.
    """
    pressures = {s: x * pressure for s, x in fractions.items()}
    # Dalton's law, with an `agrees` as fractions that were worked out carry a bound.
    return agrees(pressure, sum(pressures.values())) and _equilibrium.mass_action(
        r, pressures, k, _BAR
    )


def helmholtz_change(energy_change, temperature, entropy_change):
    """The change in Helmholtz free energy at a fixed temperature: the energy less T times entropy.

    At fixed temperature and volume a change can go by itself if it lowers this, as it
    does for Gibbs energy at fixed pressure. The most work that a change gives is how much it
    falls.
    """
    return energy_change - temperature * entropy_change


# --- The Haber reaction, and measurements ------------------------------------------------------

_STANDARD_HABER = reaction(nitrogen + 3 * hydrogen >> 2 * ammonia)

# Measured balances of N2/2 + 3 H2/2 -> NH3 at about 1 atm: minus the log10 of K, in atm^-1, at
# each temperature in kelvin. Both sets are as quoted in Lewis and Adams, J. Am. Chem. Soc.
# 37, 2308 (1915), https://doi.org/10.1021/ja02175a008, Tables I and II. Points that Haber and Le
# Rossignol made at 30 atm are left out, because the gases are not ideal there. The temperature has
# no error stated: it is given as a whole number of kelvin, so 0.5 K is assumed.
_JOST = {
    "958": "3.262",
    "1082": "3.577",
    "1109": "3.653",
    "1149": "3.771",
    "1193": "3.878",
    "1273": "4.009",
    "1313": "4.085",
}
_HABER_AND_LE_ROSSIGNOL = {
    "1023": "3.330",
    "1074": "3.478",
    "1123": "3.554",
    "1203": "3.699",
    "1273": "3.830",
}

# The mole fractions of NH3 that Larson and Dodge (J. Am. Chem. Soc. 45, 2918, 1923) and Larson
# (J. Am. Chem. Soc. 46, 367, 1924) measured, as tabulated in El-Gharbawy and others, Egyptian
# Journal of Petroleum 2021, https://doi.org/10.1016/j.ejpe.2020.12.003, Table 6: at 50, 100, and
# 300 atm, for each temperature in Celsius. The mixture was near 3 of H2 to 1 of N2 with 3% inerts.
_LARSON = {
    50: {"350": "0.2511", "400": "0.1511", "450": "0.0917", "500": "0.0558"},
    100: {"375": "0.3095", "400": "0.2491", "450": "0.1635", "500": "0.1040"},
    300: {"450": "0.3550", "475": "0.3100", "500": "0.2620"},
}


def _log10_per_atmosphere(ln_k_haber):
    """log10 of the constant of NH3 from the elements, in atm^-1, from ln K of N2 + 3 H2 -> 2 NH3.

    One NH3 is half the log. A constant in bar^-1, over 1 bar per atm, is one in atm^-1.
    """
    return (ln_k_haber / 2 - log(_BAR / _ATMOSPHERE)) / log(10)


def _kelvin(text):
    """A temperature written as whole kelvin, with half a kelvin of rounding either way."""
    return Quantity(exact(text), _KELVIN.dimension, exact("0.5"), measured=True)


def _celsius(text):
    """A temperature written in degrees Celsius, in kelvin."""
    return (exact(text) + exact("273.15")) * _KELVIN


def _printed(text):
    """A number as it was printed: its last digit is rounded, so half a unit of it either way."""
    decimals = len(text.partition(".")[2])
    return Quantity(exact(text), error=exact("0.5") / 10**decimals, measured=True)


def _ends_of_the_heat():
    """The heats of formation at the two ends of the bound of that of NH3: -45.94 +- 3 x 0.35.

    The elements have none. The constant is a straight line in the heat of formation, so its
    two ends are at these two.
    """
    heat = HEATS_OF_FORMATION[ammonia]
    return [
        {
            nitrogen: HEATS_OF_FORMATION[nitrogen],
            hydrogen: HEATS_OF_FORMATION[hydrogen],
            ammonia: Quantity(heat.value + side * heat.error, heat.dimension),
        }
        for side in (-1, 1)
    ]


def _enclosure(values):
    """The one quantity whose bound holds every value and the bound of each.

    Each value was made at a corner of a budget. What is worked out goes steadily up or steadily
    down with each part of the budget, so the corners hold all that lies between them.
    """
    low = min(v.value - v.error for v in values)
    high = max(v.value + v.error for v in values)
    return Quantity((low + high) / 2, values[0].dimension, (high - low) / 2, measured=True)


def _agree(prediction, measurement):
    """Whether a prediction and a measurement could be equal, given both of their budgets.

    The two errors are the stated budgets, and nothing is added. `agrees` asks for the limit that
    they add up to when it is over a tenth of the value, and the budget is that limit.
    """
    return agrees(prediction, measurement, within=Quantity(prediction.error + measurement.error))


def _central(t):
    """ln K of the Haber reaction here, with the heat of formation taken without a bound."""
    return ln_equilibrium_constant_at(_STANDARD_HABER, t, CENTRAL_HEATS_OF_FORMATION)


def _log10_budget(temperature_text):
    """log10 of K of NH3 at a measured temperature, with the bound of the heat and the kelvin.

    The corners are the two ends of the heat of formation and the two ends of the half kelvin.
    """
    centre = exact(temperature_text)
    return _enclosure(
        [
            _log10_per_atmosphere(
                ln_equilibrium_constant_at(_STANDARD_HABER, (centre + side) * _KELVIN, heats)
            )
            for heats in _ends_of_the_heat()
            for side in (exact("-0.5"), exact("0.5"))
        ]
    )


def _seen_log10(table):
    """What the measurements say for log10 of K, as the negative of what is printed."""
    return {t: -_printed(v) for t, v in table.items()}


def _agreeing_points(table):
    """For each measured temperature, whether the prediction with its budget agrees."""
    return [_agree(_log10_budget(t), m) for t, m in _seen_log10(table).items()]


@theorem
def the_fits_reproduce_the_table_of_nist():
    """Heat capacity, enthalpy, and entropy of ammonia at 700 and 800 K, as the book tabulates them.

    The book prints 35.64, 48.35, and 51.25 J/(mol K) for Cp at 298, 700, and 800 K, 16.87 and
    21.85 kJ/mol for the enthalpy gained, and 227.8 and 234.5 J/(mol K) for the entropy. Each is
    rounded to its last digit, so half a digit is allowed.
    """
    seven, eight = quantity("700 K"), quantity("800 K")
    return (
        agrees(
            heat_capacity(ammonia, quantity("298 K")),
            measured("35.640(5) J mol^-1 K^-1", "nist-webbook"),
        )
        and agrees(
            heat_capacity(ammonia, seven), measured("48.350(5) J mol^-1 K^-1", "nist-webbook")
        )
        and agrees(
            heat_capacity(ammonia, eight), measured("51.250(5) J mol^-1 K^-1", "nist-webbook")
        )
        and agrees(enthalpy_gained(ammonia, seven), measured("16.870(5) kJ/mol", "nist-webbook"))
        and agrees(enthalpy_gained(ammonia, eight), measured("21.850(5) kJ/mol", "nist-webbook"))
        and agrees(entropy(ammonia, seven), measured("227.80(5) J mol^-1 K^-1", "nist-webbook"))
        and agrees(entropy(ammonia, eight), measured("234.50(5) J mol^-1 K^-1", "nist-webbook"))
    )


@theorem
def a_fit_refuses_a_temperature_it_does_not_cover():
    """Ammonia is fitted from 298 K, so 200 K is refused with the range and not guessed."""
    try:
        heat_capacity(ammonia, quantity("200 K"))
    except ChemError as problem:
        return "298" in str(problem) and "200" in str(problem)
    return False


@theorem
def a_shomate_fit_gives_heat_and_entropy_by_integrating_cp():
    """For any numbers A to E and any temperature, d(H)/dT = Cp, and d(S)/dT = Cp / T.

    That is Kirchhoff's law, and the second law's meaning of heat capacity: warming by dT takes
    Cp dT of heat, and gains that over T of entropy. It is shown for every fit, whatever its
    numbers.
    """
    t = unknown("t", "K", above=0)
    numbers = tuple(unknown(name) for name in "ABCDEFGH")
    cp = _cp_form(numbers, t)
    return show(change(_enthalpy_form(numbers, t) * 1000, [(t, 1)]) == cp * 1000) and show(
        change(_entropy_form(numbers, t), [(t, 1)]) * t == cp
    )


@theorem
def the_heat_follows_the_change_in_heat_capacity():
    """If heat capacities are a + b T, the heat of the reaction follows them.

    It is H1 + a (T - T1) + b (T^2 - T1^2) / 2.

    The first of its slopes in T is the change in heat capacity, a + b T, for any numbers.
    """
    t, t1 = unknown("t", "K", above=0), unknown("t1", "K", above=0)
    h1, a = unknown("h1", "J/mol"), unknown("a", "J mol^-1 K^-1")
    b = unknown("b", "J mol^-1 K^-2")
    heat = h1 + a * (t - t1) + b * (t**2 - t1**2) / 2
    return show(change(heat, [(t, 1)]) == a + b * t)


@theorem
def the_haber_heat_grows_with_temperature():
    """Its heat is -91.9 kJ/mol at 298 K, and -105.3 at 700 K, as the products have less Cp.

    It is the heat of 2 NH3 from N2 and 3 H2. At 298 K it is twice the heat of formation. At 700 K
    the book's tables of H(T) - H(298 K) give 2 x 16.87 - 11.94 - 3 x 11.75 kJ/mol more, which is
    -13.45, so 15% more.
    """
    heat298 = reaction_heat_at(_STANDARD_HABER, quantity("298.15 K"))
    heat700 = reaction_heat_at(_STANDARD_HABER, quantity("700 K"))
    return (
        agrees(heat298, measured("-91.88(70) kJ/mol", "nist-webbook"))
        and agrees(
            heat_gained(_STANDARD_HABER, quantity("700 K")),
            measured("-13.45(5) kJ/mol", "nist-webbook"),
        )
        and heat700 < heat298
    )


@theorem
def the_gibbs_helmholtz_equation_for_any_reaction_with_a_heat_capacity():
    """d(G/T)/dT = -H/T^2, for a reaction with any heat, entropy, and constant heat capacity.

    From it comes van 't Hoff: d ln K / dT = H / (R T^2), since ln K = -G / (R T).
    """
    t, t1 = unknown("t", "K", above=0), unknown("t1", "K", above=0)
    h1, s1 = unknown("h1", "J/mol"), unknown("s1", "J mol^-1 K^-1")
    cp = unknown("cp", "J mol^-1 K^-1")

    # Enthalpy and entropy of a reaction with this change in heat capacity: Kirchhoff, then
    # dS = Cp dT / T.
    heat = h1 + cp * (t - t1)
    entropy_change = s1 + cp * log(t / t1)
    gibbs = _thermodynamics.gibbs_change(heat, t, entropy_change)
    return show(change(gibbs / t, [(t, 1)]) == -heat / t**2) and show(
        change(-gibbs / (_R * t), [(t, 1)]) == heat / (_R * t**2)
    )


@theorem
def heat_that_goes_out_makes_the_balance_fall_as_it_warms():
    """Le Chatelier for heat: if a reaction gives off heat, K at a higher temperature is lower.

    ln K2 - ln K1 = -H / R (1 / T2 - 1 / T1), which is below zero when H < 0 and T2 > T1.
    """
    t1, t2 = unknown("t1", "K", above=0), unknown("t2", "K", above=0)
    heat = unknown("h", "J/mol")
    with given(heat < 0, t2 > t1):
        return show(-heat / _R * (1 / t2 - 1 / t1) < 0)


@theorem
def haber_yield_falls_as_it_warms():
    """K falls from over 10^5 at 298 K to under 10^-3 at 700 K, from its heat and entropy.

    At 700 K it is about 10^-4."""
    ln_k = [
        ln_equilibrium_constant_at(_STANDARD_HABER, quantity(t))
        for t in ("298.15 K", "500 K", "700 K")
    ]
    return ln_k[0] > ln_k[1] > ln_k[2] and ln_k[0] > 5 * log(10) and ln_k[2] < -3 * log(10)


@theorem
def a_heat_held_fixed_matches_the_same_reaction_near_room_temperature():
    """From 298.15 K to 320 K the fixed heat and the fitted heat of the Haber reaction agree.

    The two are different formulas on the same data, so this checks that the formula is right
    where it should be, and is not a measurement. The change in heat capacity is -44 J/(mol K),
    and times 22 K it is 1% of the heat, so the range holds.
    """
    low, high = quantity("298.15 K"), quantity("320 K")
    central = CENTRAL_HEATS_OF_FORMATION
    ln_k1 = ln_equilibrium_constant_at(_STANDARD_HABER, low, central)
    ln_k2 = ln_equilibrium_constant_at(_STANDARD_HABER, high, central)
    heat = reaction_heat_at(_STANDARD_HABER, low, central)
    change_in_cp = (
        2 * heat_capacity(ammonia, low)
        - heat_capacity(nitrogen, low)
        - 3 * heat_capacity(hydrogen, low)
    )
    return van_t_hoff(ln_k1, low, ln_k2, high, heat, change_in_cp)


@theorem
def a_wrong_constant_is_refused_by_van_t_hoff():
    """The constant of the Haber reaction at 320 K is not that at 298 K."""
    low, high = quantity("298.15 K"), quantity("320 K")
    central = CENTRAL_HEATS_OF_FORMATION
    ln_k1 = ln_equilibrium_constant_at(_STANDARD_HABER, low, central)
    heat = reaction_heat_at(_STANDARD_HABER, low, central)
    return not van_t_hoff(ln_k1, low, ln_k1, high, heat, quantity("-44 J mol^-1 K^-1"))


@theorem
def a_fixed_heat_is_refused_far_from_the_start():
    """From 298 K to 1000 K, 44 J/(mol K) times 700 K is a third of the heat, so the law refuses."""
    low, high = quantity("298.15 K"), quantity("1000 K")
    return not van_t_hoff.applies(
        exact(0), low, exact(0), high, quantity("-91.9 kJ/mol"), quantity("-44 J mol^-1 K^-1")
    )


@theorem
def the_haber_balance_from_298_k_data_agrees_with_4_of_5_of_haber_and_le_rossignol():
    """The constant that Kirchhoff's law carries from 298 K agrees with 4 of their 5 points.

    The budget is the bound of the heat of formation of NH3 (3 standard errors of -45.94 +- 0.35
    kJ/mol, which is 0.044 to 0.054 in log10 here), half a kelvin for a temperature that was
    printed in whole kelvin, and half a unit of the third decimal of the printed constant. Nothing
    was added to make a point pass, so the one at 1074 K does not: it is 0.0534 away, and its
    budget is 0.0528. That is a miss of 0.0006 in log10, 0.14% of K. The entropies
    and the heat capacities have no bound in this program, so they are not in the budget, and may
    be what is left over. The agreement of the other four does not clear them.
    """
    return _agreeing_points(_HABER_AND_LE_ROSSIGNOL) == [True, False, True, True, True]


@theorem
def the_haber_balance_does_not_agree_with_jost():
    """None of Jost's seven points agrees with the prediction, which is 0.13 to 0.18 above them.

    The same budget as for Haber and Le Rossignol is no help: it is 0.05 to 0.07. And the two
    experiments disagree with each other at 1273 K, where both measured, by 0.179: far more than
    the rounding of two printed constants, 0.001. So the experiments of that day differ by more
    than their printed digits say, and the prediction cannot be right about both. Which of them
    is closer is not claimed.
    """
    prediction = [_log10_budget(t) for t in _JOST]
    seen = list(_seen_log10(_JOST).values())
    above = all(
        p.value - p.error > m.value + m.error for p, m in zip(prediction, seen, strict=True)
    )
    both = abs(exact(_JOST["1273"]) - exact(_HABER_AND_LE_ROSSIGNOL["1273"]))
    rounding = 2 * _printed("3.830").error
    return not any(_agreeing_points(_JOST)) and above and both > rounding


@theorem
def a_heat_that_stays_at_its_value_in_298_k_data_disagrees_with_every_measurement():
    """Van 't Hoff's line, with the heat and entropy of 298 K, is too high at all 12 points.

    It is 0.5 to 0.75 above them in log10, a factor of 3 to 5 in K, in the same direction every
    time: the line is too high because the real heat is larger when the gases are hot, so K falls
    faster. The line is held to the same budget as the fit, with the heat of formation at both
    ends of its bound.
    """

    def line(t, heats):
        """log10 of K from the fixed heat, as the line of 298 K gives it, at one end."""
        ln_k1 = ln_equilibrium_constant_at(_STANDARD_HABER, _REFERENCE, heats)
        heat = reaction_heat_at(_STANDARD_HABER, _REFERENCE, heats)
        return _log10_per_atmosphere(van_t_hoff_ln_constant(ln_k1, _REFERENCE, t, heat))

    def budget(text):
        """The line at a measured temperature, over both ends of the heat and the half kelvin."""
        centre = exact(text)
        return _enclosure(
            [
                line((centre + side) * _KELVIN, heats)
                for heats in _ends_of_the_heat()
                for side in (exact("-0.5"), exact("0.5"))
            ]
        )

    return all(
        not _agree(budget(t), m) and budget(t).value - budget(t).error > m.value + m.error
        for table in (_HABER_AND_LE_ROSSIGNOL, _JOST)
        for t, m in _seen_log10(table).items()
    )


@theorem
def pressure_pushes_towards_fewer_moles_of_gas():
    """Le Chatelier for pressure: with K fixed, Kx rises with pressure if gas moles fall.

    It falls if they rise.

    N2 + 3 H2 -> 2 NH3 loses 2 moles of gas, and N2O4 -> 2 NO2 gains 1. Pressures p1 < p2 and K
    are any numbers above zero.
    """
    p1, p2, k = unknown("p1", "bar", above=0), unknown("p2", "bar", above=0), unknown("k", above=0)
    split = reaction(molecule(N * 2 + O * 4) >> 2 * molecule(N + O * 2))
    with given(p2 > p1):
        return (
            gas_moles_change(_STANDARD_HABER) == -2
            and gas_moles_change(split) == 1
            and show(
                fractions_constant(_STANDARD_HABER, k, p2)
                > fractions_constant(_STANDARD_HABER, k, p1)
            )
            and show(fractions_constant(split, k, p2) < fractions_constant(split, k, p1))
        )


@theorem
def a_reaction_with_as_many_moles_of_gas_does_not_shift_with_pressure():
    """CO + H2O -> CO2 + H2 has 2 moles on each side, so Kx is K at any pressure."""
    p, k = unknown("p", "bar", above=0), unknown("k", above=0)
    shift = reaction(carbon_monoxide + water >> carbon_dioxide + hydrogen)
    return gas_moles_change(shift) == 0 and show(fractions_constant(shift, k, p) == k)


def _ammonia_fraction(temperature, pressure):
    """The fraction of NH3 that the constant gives, for N2 and H2 in the ratio 1 to 3 in the feed.

    The fractions are x, (1 - x) / 4, and 3 (1 - x) / 4, so that x / (1 - x)^2 = r, where r is
    root 27 / 16 times the pressure over 1 bar times the root of K. That is a quadratic in x, with
    the root below 1.
    """
    k = exp(_central(temperature))
    r = sqrt(27) / 16 * pressure / _BAR * sqrt(k)
    return ((2 * r + 1) - sqrt(4 * r + 1)) / (2 * r)


@theorem
def the_fractions_from_the_constant_balance_by_mass_action():
    """At 700 K and 100 bar, the fractions found from K have mass action in partial pressures."""
    temperature, pressure = quantity("700 K"), 100 * _BAR
    x = _ammonia_fraction(temperature, pressure)
    fractions = {nitrogen: (1 - x) / 4, hydrogen: 3 * (1 - x) / 4, ammonia: x}
    return ideal_mixture_balance(_STANDARD_HABER, exp(_central(temperature)), pressure, fractions)


@theorem
def more_pressure_gives_more_ammonia_as_it_was_measured():
    """At 450 C (723.15 K), the NH3 fraction rises with pressure, in the constant and the data.

    Larson and Dodge: 0.0917 at 50 atm, 0.1635 at 100, and 0.3550 at 300.
    """
    temperature = quantity("723.15 K")
    pressures = [50, 100, 300]
    predicted = [_ammonia_fraction(temperature, p * _ATMOSPHERE) for p in pressures]
    seen = [exact(_LARSON[p]["450"]) for p in pressures]
    return predicted[0] < predicted[1] < predicted[2] and seen[0] < seen[1] < seen[2]


_INERTS = exact("0.03")
"""The most inert gas that the mixtures of Larson and Dodge held, as a share of the mixture."""


def _fraction_budget(temperature, pressure):
    """The fraction of NH3 that K gives, over its budget, as one quantity.

    The corners are the two ends of the bound of the heat of formation, and 0 or 3% of inert gas.
    With a share `i` of inerts that count in the fractions, the rest are as before, with the
    pressure of the reactive gases a share 1 - i of the total: x is (1 - i) times what the
    fraction y of the reactive gases is, where y / (1 - y)^2 is r times (1 - i). If the table
    left the inerts out, that is the end with none.
    """

    def at(heats, inerts):
        """The fraction of NH3 for one end of the heat and one of the inerts."""
        k = exp(ln_equilibrium_constant_at(_STANDARD_HABER, temperature, heats))
        r = sqrt(27) / 16 * pressure / _BAR * sqrt(k) * (1 - inerts)
        return (1 - inerts) * ((2 * r + 1) - sqrt(4 * r + 1)) / (2 * r)

    return _enclosure([at(h, i) for h in _ends_of_the_heat() for i in (exact(0), _INERTS)])


def _larson_points(pressures):
    """Each measured fraction at these pressures, with its prediction and the printed rounding."""
    return [
        (_fraction_budget(_celsius(c), p * _ATMOSPHERE), _printed(y))
        for p in pressures
        for c, y in _LARSON[p].items()
    ]


@theorem
def ideal_gas_fractions_agree_with_the_measured_ones_to_100_atm():
    """From 50 to 100 atm the fraction of NH3 agrees with the measured one, at all 8 points.

    The budget is the bound of the heat of formation of NH3, 0 to 3% of inert gas, and half a unit
    of the last printed digit of the fraction. The central values are 0 to 4% off, and the budget
    is 20 to 30% wide, so the bound of the heat does most of the work: the entropies, the heat
    capacities, and the ratio of hydrogen to nitrogen, which are not in it, may be anywhere in
    what is left.
    """
    return all(_agree(predicted, seen) for predicted, seen in _larson_points((50, 100)))


@theorem
def at_300_atm_ideal_gases_give_too_little_ammonia():
    """At 300 atm the prediction disagrees with all 3 points, and is below them at its top end.

    With the same budget as at 100 atm, even the largest fraction that it allows is under the
    measured one at 450, 475, and 500 C. The central value is 10 to 12% too low. That is the
    real gases: their K is not constant with pressure (Gillespie 1925). The program has no
    fugacities, so it states that the ideal law misses and which way, and does not say by how much
    a better law would put it right. `ideal_mixture_balance` refuses the pressure.
    """
    pressure = 300 * _ATMOSPHERE
    points = _larson_points((300,))
    return (
        len(points) == 3
        and all(not _agree(p, seen) for p, seen in points)
        and all(p.value + p.error < seen.value - seen.error for p, seen in points)
        and not ideal_mixture_balance.applies(_STANDARD_HABER, quantity("1"), pressure, {})
    )


@theorem
def a_balance_that_is_not_there_is_refused():
    """A mixture whose fractions do not give mass action for K is not at balance, under 100 bar."""
    pressure = 10 * _BAR
    fractions = {nitrogen: exact("0.25"), hydrogen: exact("0.25"), ammonia: exact("0.5")}
    return not ideal_mixture_balance(_STANDARD_HABER, exact("0.01"), pressure, fractions)


# --- Helmholtz energy, and Maxwell's relations --------------------------------------------------


def _helmholtz_of_a_gas(n, temperature, volume, attraction, size, heat_capacity_per_mole):
    """A(T, V) of n moles of a van der Waals gas, up to a part that depends on nothing here.

    -n R T ln((V - n b) / V0) - a n^2 / V, and for the heat, -n c T (ln(T / 1 K) - 1) with a heat
    capacity c at constant volume that stays put. With a = 0 and b = 0 it is the ideal gas.
    """
    return (
        -n * _R * temperature * log((volume - n * size) / quantity("1 m^3"))
        - attraction * n**2 / volume
        - n * heat_capacity_per_mole * temperature * (log(temperature / _KELVIN) - 1)
    )


@theorem
def helmholtz_energy_gives_pressure_and_entropy_of_an_ideal_gas():
    """P = -dA/dV is the ideal gas law, and S = -dA/dT is n R ln V + n c ln T.

    It is shown for any n, T, V, and c above zero.
    """
    n, t = unknown("n", "mol", above=0), unknown("t", "K", above=0)
    v, c = unknown("v", "m^3", above=0), unknown("c", "J mol^-1 K^-1", above=0)
    a = _helmholtz_of_a_gas(n, t, v, quantity("0 Pa m^6 mol^-2"), quantity("0 m^3/mol"), c)
    return show(-change(a, [(v, 1)]) == n * _R * t / v) and show(
        -change(a, [(t, 1)]) == n * c * log(t / _KELVIN) + n * _R * log(v / quantity("1 m^3"))
    )


@theorem
def maxwells_relation_holds_for_an_ideal_gas():
    """(dS/dV) at fixed T equals (dP/dT) at fixed V, which is n R / V.

    S and P both come from A, so this is that the order of two derivatives of A does not matter, for
    any ideal gas.
    """
    n, t = unknown("n", "mol", above=0), unknown("t", "K", above=0)
    v, c = unknown("v", "m^3", above=0), unknown("c", "J mol^-1 K^-1", above=0)
    a = _helmholtz_of_a_gas(n, t, v, quantity("0 Pa m^6 mol^-2"), quantity("0 m^3/mol"), c)
    s, p = -change(a, [(t, 1)]), -change(a, [(v, 1)])
    return show(change(s, [(v, 1)]) == change(p, [(t, 1)])) and show(
        change(s, [(v, 1)]) == n * _R / v
    )


@theorem
def maxwells_relation_holds_for_a_van_der_waals_gas():
    """Likewise for a gas whose molecules have a size b and attract each other by a.

    The pressure that comes from A is that of `gases.van_der_waals`, as n R T / (V - n b) - a n^2 /
    V^2. It holds for any a, b, n, and T above zero, and where the molecules fit: V above n b.
    """
    n, t = unknown("n", "mol", above=0), unknown("t", "K", above=0)
    v, c = unknown("v", "m^3", above=0), unknown("c", "J mol^-1 K^-1", above=0)
    a = unknown("a", "Pa m^6 mol^-2", above=0)
    b = unknown("b", "m^3/mol", above=0)
    with given(v - n * b > 0):
        helmholtz = _helmholtz_of_a_gas(n, t, v, a, b, c)
        s, p = -change(helmholtz, [(t, 1)]), -change(helmholtz, [(v, 1)])
        return (
            show(p == n * _R * t / (v - n * b) - a * n**2 / v**2)
            and show(change(s, [(v, 1)]) == change(p, [(t, 1)]))
            and show(change(s, [(v, 1)]) == n * _R / (v - n * b))
        )


@theorem
def the_energy_of_an_ideal_gas_depends_on_its_temperature_alone():
    """Joule's law for a gas: U = A + T S is n c T, whatever the volume.

    So a gas let into an empty space, where it does no work, stays as warm as it was. It holds for
    any n, T, V, and c above zero.
    """
    n, t = unknown("n", "mol", above=0), unknown("t", "K", above=0)
    v, c = unknown("v", "m^3", above=0), unknown("c", "J mol^-1 K^-1", above=0)
    a = _helmholtz_of_a_gas(n, t, v, quantity("0 Pa m^6 mol^-2"), quantity("0 m^3/mol"), c)
    energy = a - t * change(a, [(t, 1)])
    return show(energy == n * c * t) and show(change(energy, [(v, 1)]) == quantity("0 Pa"))


@theorem
def molecules_that_attract_make_a_gas_colder_as_it_spreads():
    """Joule's law fails for a van der Waals gas: its energy is n c T - a n^2 / V.

    The energy grows with the volume by a n^2 / V^2. If none comes in, the temperature must fall, by
    a n / (c V^2) for each unit of volume. The size of the molecules does not matter for this.
    """
    n, t = unknown("n", "mol", above=0), unknown("t", "K", above=0)
    v, c = unknown("v", "m^3", above=0), unknown("c", "J mol^-1 K^-1", above=0)
    a = unknown("a", "Pa m^6 mol^-2", above=0)
    b = unknown("b", "m^3/mol", above=0)
    with given(v - n * b > 0):
        helmholtz = _helmholtz_of_a_gas(n, t, v, a, b, c)
        energy = helmholtz - t * change(helmholtz, [(t, 1)])
        cooling = -a * n / (c * v**2)
        return (
            show(energy == n * c * t - a * n**2 / v)
            and show(change(energy, [(v, 1)]) > quantity("0 Pa"))
            and show(change(energy, [(v, 1), (t, cooling)]) == quantity("0 Pa"))
        )


@theorem
def the_heat_of_an_ideal_gas_does_not_depend_on_pressure():
    """(dH/dP) at fixed T is V - T (dV/dT) at fixed P, by a Maxwell relation: 0 for an ideal gas.

    So the heat of a reaction of ideal gases is the same at any pressure, and only temperature
    moves it.
    """
    n, t, p = unknown("n", "mol", above=0), unknown("t", "K", above=0), unknown("p", "Pa", above=0)
    v = n * _R * t / p
    return show(v - t * change(v, [(t, 1)]) == quantity("0 m^3"))


@theorem
def an_isothermal_expansion_lowers_helmholtz_by_the_most_work_it_can_give():
    """A mole at 300 K that expands from 1 L to 2 L at that temperature: A falls by R T ln 2.

    G falls by that too. At fixed T, PV is the same before and after, so A and G change by the
    same, -1729 J. The most work that the gas can give on the way is that, and the entropy it
    gains is R ln 2.
    """
    n, t = quantity("1 mol"), quantity("300 K")
    energy_change, entropy_change = quantity("0 J"), n * _R * log(2)
    helmholtz = helmholtz_change(energy_change, t, entropy_change)
    return agrees(helmholtz, -n * _R * t * log(2)) and abs(
        helmholtz + quantity("1729 J")
    ) < quantity("1 J")


# --- The third law ------------------------------------------------------------------------------


@theorem
def a_debye_solid_loses_all_its_entropy_at_zero_kelvin():
    """If Cp = a T^3 at low T, then S = a T^3 / 3, which goes to 0, and is Cp / 3.

    S is the integral of Cp / T from zero, which is finite only because the heat capacity
    goes to 0 faster than T. A heat capacity that stayed at a constant at 0 K would give an entropy
    that falls without end, so the third law asks that it go to zero, as Debye's does.
    """
    t, a = unknown("t", "K", above=0), unknown("a", "J mol^-1 K^-4", above=0)
    s = a * t**3 / 3
    return (
        show(change(s, [(t, 1)]) * t == a * t**3)
        and show(s == a * t**3 / 3)
        and a * quantity("0 K") ** 3 / 3 == quantity("0 J mol^-1 K^-1")
    )
