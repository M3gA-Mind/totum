"""Two ways a Coulomb spectrum approximates the spectrum of a many-electron atom.

Moseley's K-alpha model subtracts one unit from nuclear charge to represent screening. Sodium's
Rydberg model instead shifts the principal number by a defect inferred from one measured level.
The fitted defect is for the sodium s series. Its remaining errors vary with the level.
"""

_hydrogen = use("hydrogen")
_constants = use("constants")
_counting = use("counting")
_isotopes = use("isotopes")

_z, _rydberg = unknown("Z"), unknown("R", "J")
_photon, _lower = unknown("photon", "J"), unknown("lower", "J")


def _screened_range(z, rydberg, photon):
    """The atomic number is at least two and the Rydberg energy is positive."""
    return z >= 2, rydberg > 0


@law(
    when=_screened_range,
    over=(_z, _rydberg, _photon),
    context=(_lower,),
    from_=[
        (_hydrogen.coulomb_level, (1, _z - 1, _rydberg, _lower)),
        (_hydrogen.coulomb_level, (2, _z - 1, _rydberg, _lower + _photon)),
    ],
    example=[
        _z == 3,
        _rydberg == quantity("4 eV"),
        _lower == quantity("-16 eV"),
        _photon == quantity("12 eV"),
    ],
    agreement=True,
)
def moseley_k_alpha(z, rydberg, photon):
    """The 2 to 1 photon energy is 3 R (Z - 1)² / 4 for a fixed unit of screening.

    This holds exactly in the screened Coulomb model. For atoms with integer Z,
    the model ignores relativistic splitting and the detailed screening by other
    electrons. The measured K-alpha 1 lines below exceed its predictions.
    """
    return 4 * photon, 3 * rydberg * (z - 1) ** 2


def k_alpha_energy(z):
    """Predict the K-alpha photon energy of an element in the fixed-nucleus screening model."""
    _counting.no_truth_values(z=z)
    if not isinstance(z, int) or z < 2:
        raise ChemError("give an integer atomic number of at least 2")
    rydberg = _hydrogen.rydberg_energy
    return _hydrogen.coulomb_energy(2, z - 1, rydberg) - _hydrogen.coulomb_energy(1, z - 1, rydberg)


_XRAY = "NIST X-Ray Transition Energies, direct experimental KL3 column, Deslattes et al. (2003)"
# https://physics.nist.gov/cgi-bin/XrayTrans/search.pl?element=All&trans=KL3&units=eV
_K_ALPHA_1 = (
    (26, measured("6404.0062(99) eV", _XRAY), "0.0040", "0.0043"),
    (29, measured("8047.8227(26) eV", _XRAY), "0.0058", "0.0061"),
    (42, measured("17479.372(10) eV", _XRAY), "0.0185", "0.0188"),
)


@theorem
def the_screened_gap_follows_the_moseley_law():
    """The screened Coulomb calculation gives the certified scaling and excludes Z=1."""
    scale = _hydrogen.rydberg_energy
    return (
        moseley_k_alpha(26, scale, k_alpha_energy(26))
        and not moseley_k_alpha.applies(1, scale, 0 * scale)
        and _hydrogen.coulomb_level(2, 25, scale, _hydrogen.coulomb_energy(2, 25, scale))
        and not _hydrogen.coulomb_level.applies(0, 25, scale, 0 * scale)
    )


@theorem
def the_measured_k_alpha_lines_are_higher_than_the_screened_model():
    """The screened model underestimates Fe, Cu and Mo by 0.411%, 0.592% and 1.865%.

    NIST's direct KL3 column gives experimental K-alpha 1 energies for 2p₃/₂ to 1s₁/₂.
    The measurements were calibrated independently of the screened model.
    """
    return all(
        exact(low) < 1 - k_alpha_energy(z) / observed < exact(high)
        for z, observed, low, high in _K_ALPHA_1
    )


# Sansonetti, Wavelengths, Transition Probabilities, and Energy Levels for the
# Spectra of Sodium, J. Phys. Chem. Ref. Data 37, 1659 (2008), Table 2.
# https://www.nist.gov/system/files/documents/srd/jpcrd3720081763p.pdf
_NA_RISBERG = "Risberg, Ark. Fys. 10, 583 (1956), in Sansonetti (2008), Table 2"
_NA_CIOCCA = "Ciocca et al., Phys. Rev. A 45, 4720 (1992), in Sansonetti (2008), Table 2"
_sodium_limit = measured("41449.451(2) cm^-1", _NA_CIOCCA)
_sodium_8s = measured("38968.51(2) cm^-1", _NA_RISBERG)
# Divide the Na23 reduced-mass Coulomb ground binding by Z² and h c to get R_Na.
_sodium = _isotopes.isotope(Na, 23)
_sodium_rydberg = -_hydrogen.energy(1, _sodium) / (
    _sodium.protons**2 * _constants.planck * _constants.speed_of_light
)
# With equal quoted Risberg uncertainties, the lowest n in this range constrains
# the defect most strongly: the wavenumber changes faster with the defect there.
sodium_s_defect = 8 - sqrt(_sodium_rydberg / (_sodium_limit - _sodium_8s))


def _sodium_s_range(n, wavenumber):
    """Neutral sodium ns₁/₂ levels with integer n from 8 to 12 inclusive."""
    return isinstance(n, int) and not isinstance(n, bool) and 8 <= n <= 12


def sodium_s_wavenumber(n):
    """Predict excitation above the neutral sodium ground state, as a wavenumber."""
    if not _sodium_s_range(n, None):
        raise ChemError("give the sodium s series an integer n from 8 to 12")
    return _sodium_limit - _sodium_rydberg / (n - sodium_s_defect) ** 2


@law(when=_sodium_s_range, fitted_on=_NA_RISBERG + " (8s); " + _NA_CIOCCA + " (series limit)")
def sodium_quantum_defect(n, wavenumber):
    """The sodium s series follows an inverse square in n minus the fitted defect.

    The defect is about 1.34936 when fitted to 8s alone. This empirical law
    allows an error below 0.5 cm⁻¹ over the five stated levels. The real defect
    changes with energy, and the fixed defect gives visibly different residuals.
    """
    return abs(wavenumber - sodium_s_wavenumber(n)) < quantity("0.5 cm^-1")


_SODIUM_HELD_OUT = (
    (9, measured("39574.85(2) cm^-1", _NA_RISBERG)),
    (10, measured("39983.27(2) cm^-1", _NA_RISBERG)),
    (11, measured("40271.396(2) cm^-1", _NA_CIOCCA)),
    (12, measured("40482.236(2) cm^-1", _NA_CIOCCA)),
)


@theorem
def the_constant_defect_predicts_four_held_out_sodium_levels():
    """Central residuals (predicted minus observed) are -0.17, -0.20, -0.18, -0.15 cm⁻¹.

    The 9s and 10s levels come from Risberg's observed lines. Ciocca et al.
    measured 11s and 12s by Stark spectroscopy and used those levels with
    earlier optical data when estimating the series limit with an energy-dependent
    defect. The comparison shares that limit and so is only partly independent.
    None of the comparison levels was generated by this constant-defect formula.
    """
    return not sodium_quantum_defect.applies(13, _sodium_limit) and all(
        sodium_quantum_defect(n, observed) for n, observed in _SODIUM_HELD_OUT
    )


@theorem
def the_sodium_defect_agrees_with_an_independent_laser_spectrum():
    """Predictions for 9s and 12s are 0.27 and 0.29 cm⁻¹ below independent laser data.

    Baig et al. (1995), Table 2, calculate excitation wavenumbers from observed
    two-step laser lines. The table quotes an accuracy of 0.35 cm⁻¹, treated here
    conservatively as a standard uncertainty. These measurements postdate the
    ionization-limit fit and were not used to choose either input.
    """
    source = "Baig et al. (1995), Table 2, https://doi.org/10.1088/0953-4075/28/8/007"
    return all(
        agrees(sodium_s_wavenumber(n), measured(observed, source), within=quantity("1.4 cm^-1"))
        for n, observed in ((9, "39574.95(35) cm^-1"), (12, "40482.37(35) cm^-1"))
    )
