"""Glasses: liquids that were cooled until they stopped flowing, and how far the laws about them go.

A liquid that is cooled below its freezing point without crystallising becomes thicker and thicker.
Near a temperature T_g, where its viscosity is about 10^12 Pa s (a thousand billion times honey),
it no longer flows in an hour, and a solid-looking glass is left. This program is careful to keep
three kinds of statement apart, because glass is partly an open problem.

- Laws that are only fits. How the viscosity grows on cooling is written down by two formulas that
  nobody has derived: the Arrhenius form, for liquids such as silica, and the Vogel-Fulcher-Tammann
  form, for most others. Each belongs to a liquid and to a range of viscosity that was fitted, and
  refuses to be used outside it. Angell's fragility m says how far a liquid is from Arrhenius.
- Things that follow from known laws once an assumption is made. The glass transition depends on
  how fast the liquid is cooled, because it is where the liquid falls behind the cooling. The
  entropy of a supercooled liquid, counted from the crystal's, falls with temperature, and the
  Kauzmann temperature T_K is where the liquid would have the crystal's entropy. And a glass is a
  Maxwell body: elastic at once, and flowing after a time eta / G, which is how long glass takes to
  flow, a myth about cathedral windows being the usual place to meet it.
- What nobody knows, which `docs/specs/world.md` lists: whether the viscosity really becomes
  infinite at the T_0 of the VFT fit, whether T_K is a true phase transition that nothing can reach,
  and the viscosity of glass at room temperature, which no one has measured to within many orders
  of magnitude. Each theorem below says which of these it rests on.

Every viscosity is kept as its decimal logarithm in pascal seconds, so the fits stay exact
fractions.
Measured numbers say where they come from.
"""

_constants = use("constants")
_gravity = _constants.standard_gravity
_R = _constants.gas_constant
_thermodynamics = use("thermodynamics")
_viscous = use("viscous_flow")

# One pascal second, and the viscosity (10^12 Pa s) that this program takes as the glass transition.
# A
# poise is a tenth of a pascal second, so 10^13 poise is the 10^12 Pa s that Angell, Dyre, and
# Ediger, Angell and Nagel use. Laughlin and Uhlmann write their fits in poise.
_PA_S = quantity("1 Pa s")
GLASS_TRANSITION_DECADES = 12

# Where the numbers below come from.
_LAUGHLIN = (
    "W. T. Laughlin, Sc.D. thesis, MIT (1969), table 5.1: log10 of the viscosity in poise = "
    "A + B / (T - T0), fitted to falling-sphere and beam-bending data (published in part as "
    "Laughlin and Uhlmann, J. Phys. Chem. 76, 2317, 1972)"
)
_SEGUR = (
    "J. B. Segur and H. E. Oberstar, Ind. Eng. Chem. 43, 2117 (1951), table V, glycerol of 99.97% "
    "by weight, one viscometer; they believe it accurate to at least 1% below 60 C, which is taken "
    "here as one standard uncertainty, three times wider than the paper says"
)
_DOREMUS = (
    "N. P. Bansal and R. H. Doremus, Handbook of Glass Properties (Academic Press, 1986), chapter "
    "2, equations 11 and 12 and table 2.8, vitreous silica with under 10 ppm water, after "
    "Hetherington, Jack and Kennedy, Phys. Chem. Glasses 5, 130 (1964)"
)
_MAURO = (
    "J. C. Mauro, C. R. Kurkjian, P. K. Gupta and W. Kob, J. Am. Ceram. Soc. 104 (2021), the "
    "viscosity data of four undoped silicas by fibre drawing and by torsion, +-5 K in T_g and "
    "+-5 kJ/mol in the activation energy as they state"
)
_STILLINGER = (
    "F. H. Stillinger, J. Phys. Chem. B 102, 2807 (1998), eqs. 3.2, 3.3, 4.1 and 4.2: a fit to "
    "the calorimetry of S. S. Chang and A. B. Bestul, J. Chem. Phys. 56, 503 (1972), whose "
    "residuals he says match the measurement error, 0.01 J/(mol K)"
)
_NIST = (
    "NIST Chemistry WebBook, o-terphenyl, condensed phase thermochemistry (Chang and Bestul, 1972)"
)
_ANGELL = (
    "C. A. Angell, J. Res. Natl. Inst. Stand. Technol. 102, 171 (1997), table 1, a compilation of "
    "calorimetry and viscosity from many laboratories"
)
_EDIGER = "M. D. Ediger, C. A. Angell and S. R. Nagel, J. Phys. Chem. 100, 13200 (1996)"
_ZANOTTO = (
    "E. D. Zanotto, Am. J. Phys. 66, 392 (1998), table I and the text; erratum: the stretched "
    "exponential on its page 392 is exp[-(t/tau)^beta]"
)
_GUPTA = "E. D. Zanotto and P. K. Gupta, Am. J. Phys. 67, 260 (1999)"
_GULBITEN = (
    "O. Gulbiten, J. C. Mauro, X. Guo and O. N. Boratav, J. Am. Ceram. Soc. 101, 5 (2018), "
    "abstract: a medieval glass of the Westminster Abbey composition"
)
_VANNONI = (
    "M. Vannoni, A. Sordini and G. Molesini, Opt. Express 18, 5114 (2010), flat L, period "
    "1998-2000 and 2003-2004 (eq. 5, which they say is of the order of magnitude only)"
)


# ----------------------------------------------------------------------------------------------
# How the viscosity of a supercooled liquid grows on cooling: two fits, each with its range


def fit(a, b, t0, least, most, deviation, source):
    """A fit of a viscosity, log10 (eta / Pa s) = a + b / (T - T0), with the range it was made in.

    `a` is a number, `b` and `t0` are temperatures, and `t0` is 0 K for the Arrhenius form and
    above 0 K for the Vogel-Fulcher-Tammann form. `least` and `most` are the least and the most
    log10 (eta / Pa s) that the data reached, and `deviation` is how far, in the same unit, the
    fit may stray from them.
    """
    return thing(
        "viscosity fit",
        a=exact(a),
        b=quantity(b),
        t0=quantity(t0),
        least=exact(least),
        most=exact(most),
        deviation=exact(deviation),
        source=source,
    )


def log_viscosity(temperature, liquid):
    """log10 of the viscosity in pascal seconds, which the fit gives at this temperature."""
    gap = temperature - liquid.t0
    if not gap > 0 * gap:
        raise ChemError(
            f"the fit has an infinite viscosity at T0 = {liquid.t0} and no meaning below it, "
            f"so {temperature} cannot be used"
        )
    return liquid.a + liquid.b / gap


def viscosity(temperature, liquid):
    """The viscosity that the fit gives at this temperature."""
    return _PA_S * exp(log(10) * log_viscosity(temperature, liquid))


def temperature_at(decades, liquid):
    """The temperature at which the fit gives a viscosity of 10^decades Pa s."""
    if not decades > liquid.a:
        raise ChemError(
            f"the fit never gets as low as 10^{decades} Pa s, it stops at 10^{liquid.a}"
        )
    return liquid.t0 + liquid.b / (decades - liquid.a)


def glass_transition(liquid):
    """The temperature at which the fit gives 10^12 Pa s, where the liquid stops flowing."""
    return temperature_at(GLASS_TRANSITION_DECADES, liquid)


def fragility(liquid):
    """Angell's m: how many decades the viscosity falls as T_g / T goes from 1 to 0, at T_g.

    It is d log10 (eta) / d (T_g / T) at T_g, which for the fit is b T_g / (T_g - T0)^2. An
    Arrhenius liquid has m = b / T_g, and no liquid has less than `minimum_fragility`.
    """
    tg = glass_transition(liquid)
    return liquid.b * tg / (tg - liquid.t0) ** 2


# The least fragility: an Arrhenius liquid that has a viscosity of 10^-5 Pa s at infinite
# temperature, as for all liquids (Novikov and Sokolov, Entropy 24, 1101, 2022: about 10^-4 poise),
# has
# m = 12 - (-5) = 17. For relaxation times, which Dyre (Rev. Mod. Phys. 78, 953, 2006) uses, the
# same argument gives 16.
minimum_fragility = 17


def apparent_activation_energy(temperature, liquid):
    """k_B times d ln (eta) / d (1 / T), per mole: the energy that the flow seems to need.

    For an Arrhenius liquid this does not change with temperature. For a fragile one it grows
    as the liquid is cooled.
    """
    gap = temperature - liquid.t0
    if not gap > 0 * gap:
        raise ChemError(f"{temperature} is not above T0 = {liquid.t0}, where the fit stops")
    return _R * log(10) * liquid.b * temperature**2 / gap**2


def _inside_the_fit(viscosity_, temperature, liquid):
    """The temperature gives a viscosity between the least and the most that the fit was made on."""
    if not temperature > liquid.t0:
        return False
    return liquid.least <= log_viscosity(temperature, liquid) <= liquid.most


def _stays_within(viscosity_, temperature, liquid):
    """Whether a viscosity is as far from the fit as the fit's own scatter allows."""
    return abs(log(viscosity_ / viscosity(temperature, liquid))) < liquid.deviation * log(10)


@law(when=_inside_the_fit, fitted_on=_LAUGHLIN + "; " + _ZANOTTO)
def vogel_fulcher_tammann(viscosity_, temperature, liquid):
    """The viscosity of a supercooled liquid grows as 10^(a + b / (T - T0)), with T0 above 0 K.

    Empirical: nobody has derived it, and it is only fitted over the range of viscosity that the
    fit's source measured. It does not follow that the viscosity is infinite at T0. Where
    the range is left, it can be off by many orders of magnitude.
    """
    if not liquid.t0 > quantity("0 K"):
        raise ChemError("a Vogel-Fulcher-Tammann fit has a T0 above 0 K, so use arrhenius_flow")
    return _stays_within(viscosity_, temperature, liquid)


@law(when=_inside_the_fit, fitted_on=_DOREMUS + "; " + _ZANOTTO)
def arrhenius_flow(viscosity_, temperature, liquid):
    """The viscosity grows as 10^(a + b / T), which is thermally activated flow over one barrier.

    Empirical, with the barrier b k_B ln 10 per molecule taken as fixed: it holds for
    liquids such as silica over a range, and fails for most others, whose barrier grows on
    cooling. Silica's own barrier changes at about 1400 C, so the fit is made for one side.
    """
    if liquid.t0 != quantity("0 K"):
        raise ChemError("an Arrhenius fit has T0 = 0 K, so use vogel_fulcher_tammann")
    return _stays_within(viscosity_, temperature, liquid)


def _decades(a, b, t0, temperature):
    """log10 (eta / Pa s) of a fit at a temperature, with the fit given as plain numbers."""
    return exact(a) + quantity(b) / (quantity(temperature) - quantity(t0))


# Glycerol and o-terphenyl, as Laughlin fitted them to viscosities from 100 to 10^14 poise
# (glycerol)
# and 1 to 10^14 poise (o-terphenyl). A poise is 0.1 Pa s, so each A is 1 lower in Pa s: their
# -4.48 is -5.48 here. The table lists a largest deviation for each of 0.20 and 0.35 decades, and
# the copy that
# could be read does not say which row each belongs to, so both fits keep the larger.
glycerol_fit = fit("-5.48", "974 K", "125.2 K", 1, 13, "0.35", _LAUGHLIN)
terphenyl_fit = fit("-11.88", "1465 K", "178.3 K", -1, 13, "0.35", _LAUGHLIN)

# Pure silica, with the equation for 1000 to 1400 C (eq. 12, in poise: -12.5 + 3.73e4 / T) and for
# 1600 to
# 2500 C (eq. 11, -6.24 + 2.69e4 / T). The four digits of eq. 12 are not enough to say
# the fit to better than 0.1 in log10, which is 6 K at the annealing point.
silica_fit = fit("-13.5", "37300 K", "0 K", "8.8", "15.8", "0.1", _DOREMUS)
silica_hot_fit = fit("-7.24", "26900 K", "0 K", "2.4", "7.2", "0.1", _DOREMUS)

# ----------------------------------------------------------------------------------------------
# What is known and measured

_ZERO_C = quantity("273.15 K")

# Viscosity of glycerol, measured with one viscometer from 0 to 100 C. Only 0 to 30 C is used.
glycerol_measured = {
    "0": measured("12.07(12) Pa s", _SEGUR),
    "10": measured("3.900(39) Pa s", _SEGUR),
    "20": measured("1.412(14) Pa s", _SEGUR),
    "30": measured("0.612(6) Pa s", _SEGUR),
}

# Glass transitions of the four undoped silicas, with the activation energy that each gave
# (fibre drawing, then torsion).
silica_samples = {
    "LA": (measured("1473(5) K", _MAURO), measured("587.4(50) kJ/mol", _MAURO)),
    "LS": (measured("1479(5) K", _MAURO), measured("588.3(50) kJ/mol", _MAURO)),
    "Herasil": (measured("1465(5) K", _MAURO), measured("559.0(50) kJ/mol", _MAURO)),
    "TSL": (measured("1438(5) K", _MAURO), measured("559.8(50) kJ/mol", _MAURO)),
}
silica_torsion = {
    "LA": (measured("1473(5) K", _MAURO), measured("584.5(50) kJ/mol", _MAURO)),
    "Herasil": (measured("1500(5) K", _MAURO), measured("614.2(50) kJ/mol", _MAURO)),
}

# The annealing point of silica (10^13 poise) from table 2.8, for the driest silica.
silica_annealing = measured(
    "1463.15(300) K", _DOREMUS + "; 1190 C, rounded to 10 K, hence +-5 K as 1.7 sigma"
)


@theorem
def silica_flows_as_an_arrhenius_liquid_over_the_range_of_its_fit():
    """Silica's viscosity follows eq. 12 of Doremus from 1000 to 1400 C: 10^16 Pa s to 10^9."""
    annealing = quantity("1463.15 K")
    return (
        arrhenius_flow(quantity("1e12 Pa s"), annealing, silica_fit)
        and abs(log_viscosity(quantity("1273.15 K"), silica_fit) - exact("15.8")) < exact("0.01")
        and abs(log_viscosity(quantity("1673.15 K"), silica_fit) - exact("8.8")) < exact("0.01")
        and agrees(glass_transition(silica_fit), silica_annealing, within=quantity("10 K"))
    )


@theorem
def silica_has_two_activation_energies_and_the_fit_stops_where_one_ends():
    """At 1600 C eq. 12 is 0.7 decades too low, so the range of the fit does not reach it."""
    hot = quantity("1873.15 K")
    asked = quantity("1.32e7 Pa s")  # 10^8.12 poise, the handbook's value at 1600 C
    cold_formula = log_viscosity(hot, silica_fit)
    return (
        not arrhenius_flow.applies(asked, hot, silica_fit)
        and arrhenius_flow.applies(asked, hot, silica_hot_fit)
        and arrhenius_flow(asked, hot, silica_hot_fit)
        and abs(cold_formula - exact("7.12")) > exact("0.5")
    )


@theorem
def the_four_silicas_put_the_glass_transition_where_the_equation_does():
    """The fit's T_g is 1463 K, and the measured 1438 to 1500 K of four silicas surround it."""
    tg = glass_transition(silica_fit)
    low = min(t.value for t, _ in (*silica_samples.values(), *silica_torsion.values()))
    high = max(t.value for t, _ in (*silica_samples.values(), *silica_torsion.values()))
    return quantity("1430 K") < tg < quantity("1500 K") and low > 1430 and high < 1510


@theorem
def silica_is_the_strongest_liquid_and_terphenyl_the_most_fragile_here():
    """m is 25 for the equation, 20 to 21 for the four silicas, 57 for glycerol, 93 for o-terphenyl.

    No liquid has m below 17, and the silicas are the nearest to it, as Novikov and Sokolov say
    (18 to 22). The two measurements of silica disagree on the barrier, 712 kJ/mol (Doremus) and
    480 to 614 (Mauro and others), for reasons that depend on the water in the glass, and so
    on m from 20 to 25.
    """
    silica = fragility(silica_fit)
    measured_m = [
        energy / (_R * tg * log(10))
        for tg, energy in (*silica_samples.values(), *silica_torsion.values())
    ]
    return (
        minimum_fragility < silica < 26
        and all(18 < m.value < 22 for m in measured_m)
        and silica < fragility(glycerol_fit) < fragility(terphenyl_fit)
        and fragility(glycerol_fit) > 50
        and fragility(terphenyl_fit) > 80
    )


@theorem
def silica_has_the_biggest_barrier_and_is_still_the_strongest():
    """Fragility is the barrier in units of R T_g: silica's is 714 kJ/mol, o-terphenyl's is 428."""
    tg_silica, tg_terphenyl = glass_transition(silica_fit), glass_transition(terphenyl_fit)
    silica = apparent_activation_energy(tg_silica, silica_fit)
    terphenyl = apparent_activation_energy(tg_terphenyl, terphenyl_fit)
    return (
        silica > terphenyl
        and fragility(silica_fit) < fragility(terphenyl_fit)
        and abs(silica - quantity("714 kJ/mol")) < quantity("1 kJ/mol")
        # Cooling o-terphenyl from 1.2 T_g to T_g raises the barrier it feels a lot, silica's stays.
        and apparent_activation_energy(tg_terphenyl, terphenyl_fit)
        > 2 * apparent_activation_energy(exact("6/5") * tg_terphenyl, terphenyl_fit)
    )


@theorem
def glycerol_fit_holds_where_it_was_made_and_runs_high_above_it():
    """At 0 C the fit is 5% from Segur and Oberstar. At 10 and 20 C, off its range, it is 25% and
    49% high."""
    at_zero = _ZERO_C
    ten, twenty = _ZERO_C + quantity("10 K"), _ZERO_C + quantity("20 K")
    return (
        vogel_fulcher_tammann.applies(glycerol_measured["0"], at_zero, glycerol_fit)
        and vogel_fulcher_tammann(glycerol_measured["0"], at_zero, glycerol_fit)
        and abs(viscosity(at_zero, glycerol_fit) / glycerol_measured["0"] - 1) < exact("1/10")
        and not vogel_fulcher_tammann.applies(glycerol_measured["10"], ten, glycerol_fit)
        and not vogel_fulcher_tammann.applies(glycerol_measured["20"], twenty, glycerol_fit)
        and viscosity(ten, glycerol_fit) / glycerol_measured["10"] > exact("1.2")
        and viscosity(twenty, glycerol_fit) / glycerol_measured["20"] > exact("1.4")
    )


@theorem
def glycerol_fit_puts_the_glass_transition_9_kelvin_low():
    """Nature disagrees: the fit gives 181 K, and glycerol is 190 K in viscosity and 193 K in
    calorimetry.

    Laughlin's glycerol was not checked for water, which lowers T_g, so the cause is not known.
    """
    tg = glass_transition(glycerol_fit)
    return quantity("180 K") < tg < quantity("182 K") and quantity("8 K") < quantity("190 K") - tg


@theorem
def an_arrhenius_line_through_the_glass_transition_misses_glycerol_by_ten_decades():
    """A fragile liquid cannot be Arrhenius: continue the slope at T_g up to 20 C and it is far
    low."""
    tg, m = glass_transition(glycerol_fit), fragility(glycerol_fit)
    arrhenius = GLASS_TRANSITION_DECADES + m * (tg / (_ZERO_C + quantity("20 K")) - 1)
    real = log(glycerol_measured["20"] / _PA_S) / log(10)
    return real - arrhenius > 9


@theorem
def a_viscosity_from_below_t0_is_refused():
    """The fit has no meaning at or under T0, and the error says so."""
    try:
        log_viscosity(quantity("125 K"), glycerol_fit)
    except ChemError as error:
        return "no meaning below" in str(error)
    return False


@theorem
def the_two_fits_are_not_to_be_swapped():
    """An Arrhenius fit is refused by the VFT law, and the other way."""
    cases = (
        (vogel_fulcher_tammann, silica_fit, "1500 K"),
        (arrhenius_flow, glycerol_fit, "273.15 K"),
    )
    for law_, liquid, temperature in cases:
        try:
            law_(quantity("1 Pa s"), quantity(temperature), liquid)
        except ChemError as error:
            if "use " not in str(error):
                return False
            continue
        return False
    return True


@theorem
def terphenyl_t_g_is_where_calorimetry_puts_it():
    """The viscosity fit gives 239.6 K, and the glass of the calorimeters is 240 to 244 K."""
    return agrees(
        glass_transition(terphenyl_fit),
        measured("242(2) K", _ANGELL + "; Chang and Bestul 240, Greet and Turnbull 243"),
    )


# ----------------------------------------------------------------------------------------------
# The glass transition depends on how fast the liquid is cooled


def shift_per_decade_of_cooling_rate(liquid):
    """How much higher the glass transition is when the liquid is cooled ten times as fast.

    The liquid falls out of equilibrium when its relaxation time equals the time to cool through
    the interval over which that time changes by a factor of e (Moynihan's rule: rate x tau x
    |d ln tau / dT| = 1). For the fit that gives 1 / (m / T_g + 2 / ((T_g - T0) ln 10)), which is
    close to T_g / m. It is a model of how the freeze-in happens, not a law.
    """
    tg = glass_transition(liquid)
    return 1 / (fragility(liquid) / tg + 2 / ((tg - liquid.t0) * log(10)))


@theorem
def cooling_ten_times_faster_raises_the_glass_transition_by_2_to_3_kelvin():
    """The rule gives 3.0 K for glycerol and 2.4 K for o-terphenyl. A review says '3 to 5 K'.

    That is a general statement of Ediger, Angell and Nagel and not a measurement of these two
    liquids; o-terphenyl is a little under its low end, and no rate-by-rate measurement was read
    here to say which is right. The second term of the rule lowers T_g / m by 5%. Silica gets
    about 60 K per decade, which no source read here checks, so it stands as a prediction only.
    """
    glycerol = shift_per_decade_of_cooling_rate(glycerol_fit)
    terphenyl = shift_per_decade_of_cooling_rate(terphenyl_fit)
    plain = glass_transition(glycerol_fit) / fragility(glycerol_fit)
    return (
        quantity("3 K") < glycerol < quantity("3.1 K")
        and quantity("2 K") < terphenyl < quantity("3 K")
        and exact("0.04") < (1 - glycerol / plain).value < exact("0.06")
        and shift_per_decade_of_cooling_rate(silica_fit) > quantity("50 K")
    )


# ----------------------------------------------------------------------------------------------
# The Kauzmann paradox: the liquid's entropy, counted from the crystal's


def excess_heat_capacity_fit(a2, a3, a4, melts, fusion_enthalpy, source):
    """A supercooled liquid's heat capacity above the crystal's, as a2/T^2 + a3/T^3 + a4/T^4."""
    return thing(
        "excess heat capacity",
        a2=quantity(a2),
        a3=quantity(a3),
        a4=quantity(a4),
        melts=quantity(melts),
        fusion_enthalpy=quantity(fusion_enthalpy),
        source=source,
    )


def excess_heat_capacity(temperature, liquid):
    """The heat capacity per mole of the supercooled liquid, less the crystal's, at a
    temperature."""
    return liquid.a2 / temperature**2 + liquid.a3 / temperature**3 + liquid.a4 / temperature**4


def excess_entropy(temperature, liquid):
    """The entropy per mole of the supercooled liquid, less the crystal's, below its melting point.

    It is the entropy of fusion, minus the integral of the excess heat capacity over T from the
    temperature up to the melting point. The integral is exact for this fit.
    """
    if not 0 * temperature < temperature <= liquid.melts:
        raise ChemError(
            f"{temperature} is not above 0 K and at most the melting point {liquid.melts}"
        )

    def integral(t):
        """The integral of excess_heat_capacity / T, up to a constant."""
        return -(liquid.a2 / (2 * t**2) + liquid.a3 / (3 * t**3) + liquid.a4 / (4 * t**4))

    return liquid.fusion_enthalpy / liquid.melts - (integral(liquid.melts) - integral(temperature))


def kauzmann_bracket(liquid, lowest):
    """Two temperatures 0.03 K apart or less, with a negative excess entropy at one and a positive
    one at the other.

    The excess entropy rises with temperature when the excess heat capacity is positive, as it
    is at every temperature for a fit whose quadratic a2 x^2 + a3 x + a4 has no real root, so
    the temperature between them is the only one at which it is zero. The search only halves
    the gap, and the signs are checked at the ends.
    """
    low, high = quantity(lowest), liquid.melts
    if not excess_entropy(low, liquid) < 0 * excess_entropy(low, liquid):
        raise ChemError(f"the excess entropy is not negative at {low}, so look lower")
    for _ in range(13):
        middle_ = (low + high) / 2
        if excess_entropy(middle_, liquid) < 0 * excess_entropy(middle_, liquid):
            low = middle_
        else:
            high = middle_
    return low, high


terphenyl_heat = excess_heat_capacity_fit(
    "2.023151951e7 J K mol^-1",
    "-4.617224704e9 J K^2 mol^-1",
    "3.234583582e11 J K^3 mol^-1",
    "329.35 K",
    "17191 J/mol",
    _STILLINGER + "; T_m and the heat of fusion are Chang and Bestul's",
)


@theorem
def the_terphenyl_fit_gives_the_measured_heat_capacities_of_the_liquid_and_the_crystal():
    """At 298.15 K it gives 94.31 J/(mol K); NIST has 88.205 and 65.667 cal/(mol K), which differ by
    94.30."""
    nist = measured("88.205(1) cal/mol/K", _NIST) - measured("65.667(1) cal/mol/K", _NIST)
    return agrees(excess_heat_capacity(quantity("298.15 K"), terphenyl_heat), nist)


@theorem
def the_entropy_of_fusion_is_the_heat_over_the_melting_point_and_no_gibbs_energy_is_left():
    """17191 J/mol over 329.35 K is 52.197 J/(mol K); Chang and Bestul give 52.20, and G does not
    change."""
    fusion = terphenyl_heat.fusion_enthalpy / terphenyl_heat.melts
    given = measured(
        "52.20(1) J/mol/K", "S. S. Chang and A. B. Bestul, J. Chem. Phys. 56, 503 (1972), abstract"
    )
    return agrees(fusion, given) and agrees(
        _thermodynamics.gibbs_change(terphenyl_heat.fusion_enthalpy, terphenyl_heat.melts, fusion),
        quantity("0 J/mol"),
        within=quantity("1 J/mol"),
    )


@theorem
def below_melting_the_liquid_has_more_entropy_than_the_crystal_and_less_each_time_it_cools():
    """The excess heat capacity has no real root (negative discriminant), so the entropy always
    falls on cooling."""
    a2, a3, a4 = terphenyl_heat.a2, terphenyl_heat.a3, terphenyl_heat.a4
    discriminant = a3**2 - 4 * a2 * a4
    warmer, cooler = quantity("300 K"), quantity("250 K")
    return discriminant < 0 * discriminant and excess_entropy(
        warmer, terphenyl_heat
    ) > excess_entropy(cooler, terphenyl_heat) > 0 * quantity("1 J/mol/K")


@theorem
def terphenyl_runs_out_of_entropy_at_203_kelvin_below_its_glass_transition():
    """The Kauzmann paradox: T_K is between 202.7 and 202.9 K, 20% under T_g (240 to 244 K).

    Stillinger finds 202.79 K from the same fit, and Angell's table has 200 K. Below T_K the
    liquid would have less entropy than the crystal. The paradox is real only if the liquid could
    be kept in equilibrium that far, which it cannot: it falls out of equilibrium at T_g, which
    is why a glass exists. Even if the fit's excess heat capacity were 1% off in either direction (a
    hundred times its stated residual), T_K would stay below T_g.
    """
    low, high = kauzmann_bracket(terphenyl_heat, "150 K")
    tg = measured("242(2) K", _ANGELL + "; Chang and Bestul 240, Greet and Turnbull 243")
    scaled = thing(
        "excess heat capacity",
        a2=exact("101/100") * terphenyl_heat.a2,
        a3=exact("101/100") * terphenyl_heat.a3,
        a4=exact("101/100") * terphenyl_heat.a4,
        melts=terphenyl_heat.melts,
        fusion_enthalpy=terphenyl_heat.fusion_enthalpy,
    )
    return (
        quantity("202.7 K") < low <= high < quantity("202.9 K")
        and high < tg
        and excess_entropy(tg.value * quantity("1 K"), terphenyl_heat) > quantity("20 J/mol/K")
        and excess_entropy(quantity("240 K"), scaled) > 0 * quantity("1 J/mol/K")
    )


@theorem
def the_glass_keeps_less_than_the_entropy_the_liquid_had_at_the_glass_transition():
    """The glass has 15 J/(mol K) over the crystal at 0 K (Chang and Bestul), and the liquid had
    20.6 at 240 K."""
    residual = measured(
        "15(1) J/mol/K",
        "S. S. Chang and A. B. Bestul, J. Chem. Phys. 56, 503 (1972), abstract: 'about 15'",
    )
    return residual < excess_entropy(quantity("240 K"), terphenyl_heat)


# Kauzmann and glass temperatures of the other glass former, glycerol, and of o-terphenyl, as a
# table compiled by Angell.
glycerol_glass, glycerol_kauzmann = measured("190(3) K", _ANGELL), measured("135(5) K", _ANGELL)
glycerol_vogel = measured("125(5) K", _ANGELL + "; its table lists 121 to 137 K by method")


@theorem
def glycerol_too_would_run_out_of_entropy_below_its_glass_transition():
    """The compiled T_K of glycerol, 135 K, is 55 K under its T_g of 190 K, and near the VFT T0."""
    return glycerol_kauzmann < glycerol_glass and agrees(
        glycerol_kauzmann, glycerol_vogel, within=quantity("30 K")
    )


@theorem
def the_vft_t0_is_near_the_kauzmann_temperature_but_the_two_are_not_the_same():
    """T_K / T0 is 1.14 for o-terphenyl and 1.08 for glycerol, inside 0.88 to 1.26 as in Angell's
    table.

    The nearness is why many suppose they are one temperature. The fits move T0 by 10 K or more
    from one study to the next, so a match of 10% is not shown to be exact.
    """
    _, high = kauzmann_bracket(terphenyl_heat, "150 K")
    terphenyl = high / terphenyl_fit.t0
    glycerol = quantity("135 K") / glycerol_fit.t0
    return all(
        exact("0.88") < r < exact("1.26") for r in (terphenyl, glycerol)
    ) and terphenyl > exact("1.1")


@theorem
def the_excess_entropy_is_refused_above_the_melting_point_and_at_zero():
    """The fit stops at the melting point, where the crystal and the liquid meet."""
    for t in ("330 K", "0 K"):
        try:
            excess_entropy(quantity(t), terphenyl_heat)
        except ChemError:
            continue
        return False
    return True


# ----------------------------------------------------------------------------------------------
# A glass as a Maxwell body, and the cathedral windows


def maxwell_time(viscosity_, modulus):
    """The time after which flow matters as much as springing back: viscosity over shear modulus."""
    if not (viscosity_ > 0 * viscosity_ and modulus > 0 * modulus):
        raise ChemError("the viscosity and the modulus must both be above zero")
    return viscosity_ / modulus


def maxwell_strain(stress, modulus, viscosity_, time):
    """The strain of a spring and a dashpot in series under a steady stress: stress / G + stress t /
    eta."""
    return stress / modulus + stress * time / viscosity_


def column_squash(density, height, viscosity_, time):
    """How far the base of a column of liquid has been squashed by its own weight, at most.

    The stress at the bottom is density x g x height, and a squeeze takes three times the
    viscosity of a shear (Trouton), so the strain is stress x time / (3 viscosity). Higher up the
    stress is less.
    """
    return density * _gravity * height * time / (3 * viscosity_)


# The shear modulus of window glass up to its glass transition, 30 GPa (Zanotto, ref 6 there);
# silica's
# is 31.3 GPa at 25 C (Bansal and Doremus table 2.9).
window_modulus = measured("30(1) GPa", _ZANOTTO)

# How long Zanotto said glass needs to flow at room temperature, in years, from the equilibrium
# viscosity
# of GeO2 extrapolated down with eq. 3 of his paper (a = -9.94, b = 17962 K, T0 = 0, Pa s). The
# GeO2 curve is an upper bound on the time, since a glass out of equilibrium is thinner.
germania_fit = fit("-9.94", "17962 K", "0 K", 0, 12, "1", _ZANOTTO + ", GeO2")
cathedral_age = quantity("800 yr")


@theorem
def a_maxwell_body_flows_as_much_as_it_springs_at_the_maxwell_time():
    """After t = eta / G the flowed strain equals the sprung one. Before it, the glass acts as a
    solid."""
    stress, modulus, thick = quantity("1 MPa"), quantity("30 GPa"), quantity("1e24 Pa s")
    tau = maxwell_time(thick, modulus)
    sprung = stress / modulus
    return (
        maxwell_strain(stress, modulus, thick, tau) == 2 * sprung
        and maxwell_strain(stress, modulus, thick, tau / 100) <= exact("101/100") * sprung
        and abs(tau - quantity("3.33e13 s")) < quantity("0.01e13 s")
    )


@theorem
def a_hot_enough_window_would_flow_in_800_years_at_414_celsius():
    """Zanotto: a medieval glass flows in 800 years only near 414 C (687 K), by eq. 3 and tau = eta
    / G.

    That sits 130 K under the glass transition, far below the range of the fit (which
    ends near T_g), so it is an extrapolation of the equilibrium viscosity that the actual glass
    does not follow. It is what he says it is, and it is hot: the window would need an oven.
    """
    medieval = fit(
        "-4.22",
        "5460.9 K",
        "469.45 K",
        1,
        12,
        "1",
        _ZANOTTO + ", the Tours yellow glass; T0 = 196.3 C",
    )
    needed = log(window_modulus * cathedral_age / _PA_S) / log(10)
    temperature = temperature_at(needed, medieval)
    return agrees(temperature, quantity("687.15 K"), within=quantity("2 K")) and not (
        vogel_fulcher_tammann.applies(window_modulus * cathedral_age, temperature, medieval)
    )


@theorem
def the_room_temperature_glass_estimates_differ_by_25_decades_and_all_beat_800_years():
    """Maxwell times: 10^32 yr (Zanotto 1998), 2e23 yr (Zanotto and Gupta 1999), 1 to 10 million yr
    (Gulbiten et al. 2018).

    The first is eq. 3 for GeO2 at 300 K, which is recomputed here. The second is quoted from the
    paper; the
    parameters printed in the copy read here did not give it back, so I did not recompute it. The
    third has the measured viscosity of 10^24 to 10^25 Pa s of a Westminster glass, over
    G = 30 GPa. They differ by 25 orders of magnitude, so nobody knows the time, yet all of them
    are above 800 years by at least a factor of a thousand.
    """
    germania = maxwell_time(viscosity(quantity("300 K"), germania_fit), window_modulus)
    westminster_low = maxwell_time(quantity("1e24 Pa s"), window_modulus)
    westminster_high = maxwell_time(quantity("1e25 Pa s"), window_modulus)
    quoted = quantity("2e23 yr")
    return (
        germania > quantity("1e31 yr")
        and germania < quantity("1e33 yr")
        and westminster_low > 1000 * cathedral_age
        and westminster_high > westminster_low
        and quoted > 1000 * westminster_high
    )


@theorem
def a_pane_a_metre_tall_shrinks_by_a_billionth_in_800_years_if_glass_is_as_thick_as_measured():
    """With 10^24 Pa s at the base of a 1 m pane, the permanent squeeze is 2e-10, and the springing
    back 8e-7.

    Seeing it needs about 1% (0.01), a visible share of a pane's thickness, a value I chose
    as a rough threshold. Even Vannoni's silica flats, whose room-temperature viscosity of
    6e17 Pa s from a nanometre sag in ten years is 23 orders under the usual figure
    and whose cause is not settled (the authors also suggest a change in the glass),
    would squash a pane by 0.04%, 20 times under that threshold. So the glass does not flow into
    thicker bottoms, and the windows were made uneven, as Zanotto says (blown cylinders, split and
    flattened).
    """
    density, height = quantity("2500 kg/m^3"), quantity("1 m")
    measured_viscosity = quantity("1e24 Pa s")
    gentle = column_squash(density, height, measured_viscosity, cathedral_age)
    vannoni = measured(
        "5.7(10)e17 Pa s", _VANNONI + "; one order of magnitude only, +-50% as a stand-in"
    )
    worst = column_squash(density, height, vannoni, cathedral_age)
    elastic = density * _gravity * height / window_modulus
    return (
        gentle < exact("1e-9")
        and gentle * 1000 < elastic
        and worst < exact("1/1000")
        and exact("1/100") > 20 * worst.value
    )


# ----------------------------------------------------------------------------------------------
# How viscosities near the glass transition are measured: a ball that falls


def falling_sphere_viscosity(radius, ball_density, liquid_density, speed):
    """The viscosity from a ball that sinks at a steady speed: weight less buoyancy, over Stokes
    drag.

    Laughlin and Uhlmann used it up to about 10^8 poise (10^7 Pa s), and a bending beam beyond.
    """
    if not (radius > 0 * radius and speed > 0 * speed and ball_density > liquid_density):
        raise ChemError(
            "the ball needs a radius and a speed above zero, and must be heavier than the liquid"
        )
    pull = 4 * pi * radius**3 * (ball_density - liquid_density) * _gravity / 3
    return pull / _viscous.slow_drag(quantity("1 Pa s"), radius, speed) * _PA_S


@theorem
def a_steel_ball_in_a_liquid_of_10_million_pascal_seconds_sinks_thirty_micrometres_a_day():
    """The viscosity is given back by the speed, and the drag is that of Stokes."""
    radius, steel, liquid = quantity("0.5 mm"), quantity("7800 kg/m^3"), quantity("1200 kg/m^3")
    thick = quantity("1e7 Pa s")
    speed = 2 * (steel - liquid) * _gravity * radius**2 / (9 * thick)
    return (
        agrees(falling_sphere_viscosity(radius, steel, liquid, speed), thick)
        and quantity("0.02 mm") < speed * quantity("1 day") < quantity("0.05 mm")
        and _viscous.stokes_drag(
            4 * pi * radius**3 * (steel - liquid) * _gravity / 3, liquid, thick, radius, speed
        )
    )


@theorem
def a_ball_that_is_lighter_than_the_liquid_does_not_fall():
    """The viscometer refuses it."""
    try:
        falling_sphere_viscosity(
            quantity("1 mm"), quantity("500 kg/m^3"), quantity("1000 kg/m^3"), quantity("1 mm/s")
        )
    except ChemError as error:
        return "heavier" in str(error)
    return False
