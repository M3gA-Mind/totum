"""Measured turnover in central metabolism, with the conditions of each assay.

One Escherichia coli K-12 enzyme is covered, for one reaction: about 0.05% of the
roughly 2,000 E. coli enzyme-reaction pairs counted by Davidi and Milo (2017).
They found measured turnover for about 9% of those pairs.
https://doi.org/10.1016/j.copbio.2017.02.007

Look up a name in `turnovers` with `turnover` for kcat or `michaelis_constant` for
the named substrate's Km. An absent name raises ChemError. Each number describes
its assay. The diffusion comparison uses pure water as the model liquid.
"""

_catalysts = use("catalysts")
_metabolites = use("metabolites")

_MILLER = source(
    "miller-2007-glucokinase",
    "The mutability of enzyme active-site shape determinants",
    year=2007,
    doi="10.1110/ps.073040307",
)
_TEMPERATURE = quantity("298.15 K")
_PH = exact("7.6")
_SAMPLE = "Escherichia coli K-12, wild-type glucokinase, D-glucose"
# Table 1 gives the fitted values and their uncertainties. The identical wild-type
# values and assay temperature and pH are in Miller and Raines (2004), Table 2.
# https://doi.org/10.1021/bi049424m
# Treat the printed uncertainties as standard uncertainties: measured uses three
# times each as the bound.
# Glucokinase transfers phosphate from ATP to D-glucose, making ADP and
# D-glucose 6-phosphate. Km is for glucose (the two-substrate fit varies ATP too).
_ASSAYS = {
    "glucokinase": (
        measured("4.1(3)e2 s^-1", _MILLER, temperature=_TEMPERATURE, ph=_PH, sample=_SAMPLE),
        measured("7.6(4)e-5 mol/L", _MILLER, temperature=_TEMPERATURE, ph=_PH, sample=_SAMPLE),
        _metabolites.glucose,
    ),
}

turnovers = tuple(_ASSAYS)
"""Names with measured turnover and Michaelis constants in this catalog."""


def _assay(enzyme):
    if not isinstance(enzyme, str) or enzyme not in _ASSAYS:
        raise ChemError(f"no measured turnover for {enzyme!r}; choose a name from turnovers")
    return _ASSAYS[enzyme]


def turnover(enzyme):
    """The measured kcat at saturation, in turnovers per second per enzyme."""
    kcat, _, _ = _assay(enzyme)
    return kcat


def michaelis_constant(enzyme):
    """The measured Km for the named assay's substrate."""
    _, km, _ = _assay(enzyme)
    return km


def _neutral_in_liquid(specificity, substrate, viscosity, temperature):
    """A neutral substrate and positive specificity, viscosity, and absolute temperature."""
    return (
        substrate.charge == 0
        and specificity > 0 * specificity
        and viscosity > 0 * viscosity
        and temperature > 0 * temperature
    )


def _meeting_limit(viscosity, temperature):
    # Equal spheres give the lowest meeting rate in the Stokes-Einstein model.
    # Their common radius cancels, so any positive radius gives the same limit.
    radius = quantity("1 nm")
    return _catalysts.meeting_rate(viscosity, temperature, radius, radius)


_DIFFUSION_LIMIT = (
    "Alberty and Hammes, J. Phys. Chem. 62:154 (1958), doi:10.1021/j150560a005, diffusion-controlled "
    "reactions of enzymes; Bar-Even et al., Biochemistry 50:4402 (2011), doi:10.1021/bi2002289, "
    "enzyme kcat/Km far below the diffusion limit"
)


@law(when=_neutral_in_liquid, source=_DIFFUSION_LIMIT)
def below_diffusion_limit(specificity, substrate, viscosity, temperature):
    """Test kcat/Km against the equal-sphere Smoluchowski meeting rate.

    The enzyme and substrate are treated as spheres diffusing in a liquid.
    The substrate is neutral so the model ignores electrostatic attraction.
    Viscosity and temperature describe the model liquid.
    """
    return specificity < _meeting_limit(viscosity, temperature)


# Use the tabulated viscosity of pure water at 25 C and 0.1 MPa as the model
# input (IAEA, Thermophysical Properties of Materials, table 3.6).
# https://www-pub.iaea.org/MTCD/Publications/PDF/IAEA-THPH_web.pdf
_WATER_VISCOSITY = quantity("0.8901 mPa s")


@theorem
def every_listed_turnover_is_below_the_diffusion_limit():
    """Every catalog kcat/Km interval lies below the model meeting rate in water at 25 C.

    This assumes each fitted constant is within three times its printed uncertainty.
    """
    limit = _meeting_limit(_WATER_VISCOSITY, _TEMPERATURE)
    # Replay the inequality using the lower endpoint of the model's meeting rate.
    lower_limit = limit.least * quantity("1 m^3/mol/s")
    for enzyme, (kcat, km, substrate) in _ASSAYS.items():
        specificity = kcat / km
        if not below_diffusion_limit(specificity, substrate, _WATER_VISCOSITY, _TEMPERATURE):
            return False
        bounded_kcat = measured_unknown(f"{enzyme} kcat", kcat)
        bounded_km = measured_unknown(f"{enzyme} Km", km)
        # Division above checks that Km stays away from zero, and the assay Km is positive.
        if not show(bounded_kcat < bounded_km * lower_limit):
            return False
    return True


@theorem
def the_diffusion_law_refuses_a_charged_substrate():
    """The neutral-substrate model refuses glucose 6-phosphate."""
    specificity = turnover("glucokinase") / michaelis_constant("glucokinase")
    try:
        below_diffusion_limit(
            specificity, _metabolites.glucose_6_phosphate, _WATER_VISCOSITY, _TEMPERATURE
        )
    except ChemError as error:
        return "does not cover this case" in str(error)
    return False
