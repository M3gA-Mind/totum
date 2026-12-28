"""Electronic stopping of protons in liquid water, and how much of a recoiling nucleus's energy
goes into ionization.

Multiply the mass stopping power by the water density to get the mean energy lost per length.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_particles = use("particles")

_KEV = quantity("1 keV")
_MASS_STOPPING = quantity("1 MeV cm^2/g")
_ELECTRON_REST = _particles.electron.mass * _constants.speed_of_light**2
_PROTON_REST = _particles.proton.mass * _constants.speed_of_light**2
_COULOMB_COUPLING = _constants.coulomb * _constants.elementary_charge**2

# This is the mean excitation energy used by ICRU 49 and NIST PSTAR for liquid water:
# https://physics.nist.gov/cgi-bin/Star/compos.pl?matno=276
# It is an empirical model input that predates the measurements below.
_EXCITATION = quantity("75 eV")
_MOLAR_MASS = mass(water) * quantity("1 g/mol")
_ELECTRONS_PER_MASS = 10 * _constants.avogadro / _MOLAR_MASS


def _water_window(kinetic_energy):
    """Protons in liquid water with kinetic energies from 4758 to 15243 keV, inclusive."""
    return (
        isinstance(kinetic_energy, Quantity)
        and kinetic_energy.dimension == _KEV.dimension
        and kinetic_energy.least >= (4758 * _KEV).value
        and kinetic_energy.most <= (15243 * _KEV).value
    )


def proton_mass_stopping_power(kinetic_energy):
    """Predict the positive electronic energy loss per unit mass thickness of liquid water."""
    if not _water_window(kinetic_energy):
        raise ChemError(_water_window.__doc__)
    gamma = 1 + kinetic_energy / _PROTON_REST
    beta_squared = 1 - 1 / gamma**2
    transfer_scale = 2 * _ELECTRON_REST * beta_squared * gamma**2
    mass_ratio = _ELECTRON_REST / _PROTON_REST
    maximum_transfer = transfer_scale / (1 + 2 * gamma * mass_ratio + mass_ratio**2)
    stopping_number = log(transfer_scale * maximum_transfer / _EXCITATION**2) / 2 - beta_squared
    prefactor = 4 * pi * _ELECTRONS_PER_MASS * _COULOMB_COUPLING**2
    return prefactor * stopping_number / (_ELECTRON_REST * beta_squared)


def _bethe_bloch_range(kinetic_energy, stopping_power):
    """Protons in liquid water with kinetic energies from 4758 to 15243 keV, inclusive."""
    return _water_window(kinetic_energy)


@law(
    when=_bethe_bloch_range,
    source=(
        "PDG 2025, Passage of Particles Through Matter, §34.2.3, Eq. (34.5), "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-passage-particles-matter.pdf"
    ),
)
def bethe_bloch(kinetic_energy, stopping_power):
    """The uncorrected relativistic Bethe-Bloch formula gives electronic mass stopping power.

    For hard collisions, changing Rutherford's scattering angle to electron recoil energy W
    gives a cross section per energy proportional to 1/W². Weighting by W and integrating
    gives a logarithm up to the relativistic maximum transfer to one electron. Soft collisions
    require the response of bound electrons. In Bethe's first Born treatment their oscillator
    strengths give the mean excitation energy I as a weighted geometric mean. The arbitrary
    split between hard and soft transfers cancels, leaving half the logarithm of
    (2 m_e c² β² γ²) W_max / I². Relativistic terms give the subtraction of β².
    See Particle Data Group, Passage of Particles Through Matter, 2024, sections 34.2-34.3.

    The certificate is open under tinyhumansai/totum#321. The screened, nonrelativistic
    Rutherford law in scattering covers hard collisions in its range. The full derivation
    also needs relativistic recoil, the bound-electron response, and their joint integration.

    This is the electronic loss for fully charged protons in liquid water. The implemented
    window spans the independent liquid-water data below. Shell, Barkas, Bloch, density-effect
    and nuclear stopping terms are omitted. The numerical error of the formula excludes these
    model errors.
    """
    if (
        not isinstance(stopping_power, Quantity)
        or stopping_power.dimension != _MASS_STOPPING.dimension
    ):
        raise ChemError(
            "give the mass stopping power in energy times area per mass, such as MeV cm^2/g"
        )
    return agrees(stopping_power, proton_mass_stopping_power(kinetic_energy))


_DATA = "siiskonen-2011-water"

# The IAEA table records each proton energy in keV and the cross section per atom in
# 10^-15 eV cm². Each water molecule has three atoms. The reported 4.6% uncertainty
# is rounded up to the last displayed digits for measured().
_OBSERVATIONS = [
    (
        energy * _KEV,
        measured(f"{cross_section}e-15 eV cm^2", _DATA) * 3 * _constants.avogadro / _MOLAR_MASS,
    )
    for energy, cross_section in (
        (4758, "0.8046(371)"),
        (4762, "0.8046(371)"),
        (6152, "0.6571(303)"),
        (7707, "0.5544(256)"),
        (9848, "0.4606(212)"),
        (11722, "0.4088(189)"),
        (13546, "0.3540(163)"),
        (15243, "0.3121(144)"),
    )
]


@theorem
def proton_stopping_is_held_against_liquid_water_data():
    """The greatest central miss in eight time-of-flight observations is +4.21% at 15.243 MeV.

    At 11.722 MeV the formula gives 1.48% less than measured. The reported uncertainty is 4.6%.
    Siiskonen et al. measured the energy lost in transmission by time of flight, independently
    of the stopping formula. The ICRU mean excitation energy was taken from earlier work.
    """
    misses = [
        proton_mass_stopping_power(energy) / middle(observed) - 1
        for energy, observed in _OBSERVATIONS
    ]
    return (
        all(abs(miss) < exact("0.046") for miss in misses)
        and exact("0.0420") < misses[-1] < exact("0.0422")
        and all(abs(miss) < misses[-1] for miss in misses[:-1])
        and exact("-0.0149") < misses[-3] < exact("-0.0147")
    )


@theorem
def the_water_window_refuses_both_ends_outside_the_data():
    """The law covers both measured endpoints and refuses energies immediately outside."""
    return (
        all(
            bethe_bloch.applies(energy, power)
            for energy, power in (_OBSERVATIONS[0], _OBSERVATIONS[-1])
        )
        and not bethe_bloch.applies(4757 * _KEV, _MASS_STOPPING)
        and not bethe_bloch.applies(15244 * _KEV, _MASS_STOPPING)
    )


# A nucleus knocked by a neutron, or by a neutrino or a dark matter particle, slows down in its
# own crystal partly by kicking other nuclei, which leaves no charge behind, and partly by
# exciting electrons. Only the second share, the quenching factor q, shows up as ionization:
# a recoil of E_nr is read as E_ee = q E_nr. Lindhard's theory gives q = k g / (1 + k g), with
# g(eps) = 3 eps^0.15 + 0.7 eps^0.6 + eps of the reduced energy eps = 11.5 Z^(-7/3) E_nr / keV,
# and the electronic loss k = 0.133 Z^(2/3) A^(-1/2), 0.157 for germanium.
_LINDHARD = (
    "Lindhard, Nielsen, Scharff and Thomsen, Mat. Fys. Medd. Dan. Vid. Selsk. 33, 10 (1963), "
    "in the form of Scholz et al., Measurement of the low-energy quenching factor in germanium "
    "using an 88Y/Be photoneutron source, Phys. Rev. D 94, 122003 (2016), "
    "doi:10.1103/PhysRevD.94.122003, arXiv:1608.03588, eqs. 1-3, and of Bonhomme et al., Eur. "
    "Phys. J. C 82, 815 (2022), doi:10.1140/epjc/s10052-022-10768-1, arXiv:2202.03754, eq. 1"
)


def _nucleus(atomic_number):
    """Refuse an atomic number that is not a whole number of 1 or more."""
    if isinstance(atomic_number, bool) or not isinstance(atomic_number, int) or atomic_number < 1:
        raise ChemError(f"the atomic number must be a whole number of 1 or more: {atomic_number!r}")


def _power(x, y):
    """x to a power that is not whole, through the logarithm."""
    return exp(y * log(x))


def lindhard_k(atomic_number, mass_number):
    """k = 0.133 Z^(2/3) A^(-1/2): Lindhard's electronic loss for a nucleus in its own element.
    (Scholz et al. print A^(-1/3), but their 0.157 for germanium is A^(-1/2).)"""
    _nucleus(atomic_number)
    return exact("0.133") * _power(atomic_number, exact("2/3")) / sqrt(mass_number)


def reduced_recoil_energy(recoil, atomic_number):
    """eps = 11.5 Z^(-7/3) E_nr / keV: the recoil energy in Lindhard's units."""
    _nucleus(atomic_number)
    if not (isinstance(recoil, Quantity) and recoil.dimension == _KEV.dimension):
        raise ChemError(f"the recoil must be an energy: it is {recoil!r}")
    return exact("11.5") * _power(atomic_number, exact("-7/3")) * (recoil / _KEV)


def lindhard_quenching(recoil, atomic_number, k):
    """q = k g(eps) / (1 + k g(eps)): the share of a recoil's energy read as ionization."""
    eps = reduced_recoil_energy(recoil, atomic_number)
    g = 3 * _power(eps, exact("0.15")) + exact("0.7") * _power(eps, exact("0.6")) + eps
    return k * g / (1 + k * g)


def _a_recoil_lindhard_covers(quenching, recoil, atomic_number, k):
    """A recoil from 0.6 to 100 keV, a whole atomic number of 1 or more, and k above zero."""
    if isinstance(atomic_number, bool) or not isinstance(atomic_number, int) or atomic_number < 1:
        return False
    if not (isinstance(recoil, Quantity) and recoil.dimension == _KEV.dimension):
        return False
    return 6 * _KEV / 10 <= recoil <= 100 * _KEV and k > 0


@law(when=_a_recoil_lindhard_covers, source=_LINDHARD)
def lindhard_quenching_factor(quenching, recoil, atomic_number, k):
    """A recoiling nucleus is read as k g(eps) / (1 + k g(eps)) of its energy in ionization.

    Approximate: Lindhard's theory, for a nucleus slowing in a crystal of its own element. Below
    about a keV the data scatter about it and depend on temperature and field (Bonhomme et al.
    against measurements at 50 mK); the binding of atoms in the crystal, which cuts off the
    lowest recoils, is left out.
    """
    return agrees(quenching, lindhard_quenching(recoil, atomic_number, k))


_RECOILS = "bonhomme-2022-germanium"

# Recoils in keV and quenching factors from table 5, the statistical and systematic errors
# added in quadrature and rounded up. The authors fit k = 0.162 to these points; Lindhard's own
# k for germanium, set before them, is what is held against them here.
_QUENCHED = [
    (energy * _KEV, measured(f"{quenching}({error})", _RECOILS), exact(f"0.{error:03}"))
    for energy, quenching, error in (
        (exact("0.97"), "0.181", 17),
        (exact("1.17"), "0.192", 25),
        (exact("1.54"), "0.190", 14),
        (exact("1.58"), "0.193", 13),
        (exact("1.92"), "0.182", 8),
        (exact("1.99"), "0.187", 8),
    )
]


@theorem
def lindhard_holds_for_germanium_recoils_of_one_to_two_kev():
    """With Lindhard's own k, 0.157 for germanium (Z = 32, A = 72.63), each of six measured
    quenching factors from 0.97 to 1.99 keV lies within one of its errors: the theory gives 0.171
    to 0.188, the data 0.181 to 0.193, and the largest miss, 0.017 at 1.17 keV, is under its
    error of 0.025."""
    k = lindhard_k(32, exact("72.63"))
    misses = [
        abs(lindhard_quenching(recoil, 32, k) - middle(observed)) / error
        for recoil, observed, error in _QUENCHED
    ]
    return exact("0.157") < k < exact("0.158") and all(miss < 1 for miss in misses)


@theorem
def a_faster_recoil_gives_more_of_its_energy_to_electrons():
    """q rises with the recoil, from 0.17 at 1 keV to 0.26 at 20 keV in germanium, and stays
    below 1; the law holds at 20 keV, and does not reach below 0.6 keV."""
    k = lindhard_k(32, exact("72.63"))
    low, high = lindhard_quenching(_KEV, 32, k), lindhard_quenching(20 * _KEV, 32, k)
    return (
        exact("0.17") < low < high < 1
        and exact("0.25") < high < exact("0.27")
        and lindhard_quenching_factor(high, 20 * _KEV, 32, k)
        and not lindhard_quenching_factor.applies(low, _KEV / 2, 32, k)
    )
