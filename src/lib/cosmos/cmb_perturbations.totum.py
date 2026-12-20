"""What can travel before the oldest light, and what marks it was left with.

The particle horizon bounds where light could have travelled since the start of
the hot universe. Acoustic waves travel less far. Their reach when baryons stop
being dragged by photons gives the ruler seen in galaxy clustering. Photon
diffusion smears small temperature features, while the ordinary Sachs-Wolfe
effect changes the temperature seen from large gravitational wells.
"""

from itertools import pairwise

from totum.numbers.units import middle

use("sources")
_expansion = use("expansion")
_oldest = use("oldest_light")
_atoms = use("first_atoms")
_c = use("constants").speed_of_light
_thomson = use("quantum_electrodynamics").thomson_area
_MPC = _expansion.megaparsec
_SOURCE = "David Tong, Lectures on Cosmology, §3.4, https://www.damtp.cam.ac.uk/user/tong/cosmo/cosmohtml/S3.html"

_phi, _shift, _matter, _photons = (
    unknown(name)
    for name in ("potential", "temperature shift", "matter contrast", "photon contrast")
)


def _linear(phi, *others):
    """The dimensionless gravitational potential has magnitude under one hundredth."""
    return phi > exact("-1/100"), phi < exact("1/100")


@law(when=_linear, over=(_phi, _matter), source=_SOURCE)
def superhorizon_matter(phi, contrast):
    """In flat matter domination the growing superhorizon mode has δ_m = -2Φ.

    Φ is the Newtonian potential divided by c², negative in a well. This is the
    linear, large-wavelength limit of the perturbed Einstein constraint.
    """
    return contrast == -2 * phi


@law(when=_linear, over=(_phi, _matter, _photons), source=_SOURCE)
def adiabatic_photons(phi, matter_contrast, photon_contrast):
    """Adiabatic density perturbations obey delta_gamma = 4δ_m/3."""
    return 3 * photon_contrast == 4 * matter_contrast


@law(when=_linear, over=(_phi, _photons, _shift), source=_SOURCE)
def emission_temperature(phi, photon_contrast, shift):
    """The intrinsic blackbody shift is delta_gamma/4. Climbing out adds Φ.

    This is the local emission contribution in a static potential. It omits
    the emitter's motion and changes of the potential along the light path.
    """
    return 4 * shift == photon_contrast + 4 * phi


@law(
    when=_linear,
    over=(_phi, _shift),
    context=(_matter, _photons),
    from_=[
        (superhorizon_matter, (_phi, _matter)),
        (adiabatic_photons, (_phi, _matter, _photons)),
        (emission_temperature, (_phi, _photons, _shift)),
    ],
    example=[_phi == 0, _matter == 0, _photons == 0, _shift == 0],
)
def sachs_wolfe(phi, shift):
    """The ordinary Sachs-Wolfe temperature shift ΔT/T is Φ/3.

    This is the leading-order result for adiabatic scalar modes far outside
    the horizon at last scattering in matter domination. It covers only the
    temperature shift at emission.
    """
    return 3 * shift == phi


def _disjoint_range(separation, horizon):
    """The comoving separation and particle-horizon radius are positive lengths."""
    return separation > 0 * _MPC and horizon > 0 * _MPC


@law(
    when=_disjoint_range,
    source=("Baumann, TASI Lectures on Inflation, arXiv:0907.5424, §4.2, Horizon Problem"),
)
def causally_disconnected(separation, horizon):
    """Two points on a flat last-scattering surface have disjoint pasts if d > 2χ.

    Here χ is the comoving particle horizon at their common emission time, in
    a hot Big Bang without an earlier phase. The full derivation from the
    expansion and the integral for χ waits on #321 for proofs that carry
    declared laws through definite-integral bounds and spatial geometry.
    """
    return separation > 2 * horizon


@theorem
def opposite_patches_at_recombination_could_not_share_a_signal():
    """Even loose analytic distance bounds separate the pasts of antipodal patches.

    Radiation alone bounds H below by H0 sqrt(Ω_r)/a², so integrating c/(a²H)
    from a=0 to recombination bounds the comoving particle horizon above.
    Conversely H(z) ≤ H(1) from z=0 to 1, so c/H(1) bounds the radial
    distance to recombination below. Both bounds use flat hot Big Bang inputs.
    """
    size = 1 / (1 + _expansion.last_scattering)
    # At z=0 oldest_light supplies the reference rate used in its radiation share.
    upper = _c * size / (_oldest.expansion_rate(0) * sqrt(_oldest.radiation_share()))
    lower = _c / _oldest.expansion_rate(1)
    return (
        upper < 450 * _MPC
        and lower > 2400 * _MPC
        and causally_disconnected(2 * lower, upper)
        and not causally_disconnected.applies(2 * lower, 0 * _MPC)
    )


def diffusion_per_distance(loading, opacity):
    """The growth of k_D^-2 per comoving distance in tight coupling.

    R is baryon loading. The opacity a n_e sigma_T is the inverse comoving mean
    free path. The R² term is heat conduction and 16/15 is photon shear viscosity
    including polarization (Hu and Dodelson 2002, §3.6, arXiv:astro-ph/0110414).
    """
    if not (loading >= 0 and opacity > quantity("0 m^-1")):
        raise ChemError("diffusion needs nonnegative baryon loading and positive opacity")
    return (loading**2 + exact("16/15") * (1 + loading)) / (6 * opacity * (1 + loading) ** 2)


def _diffusion_at(size, free_share):
    """The growth of k_D^-2 per unit scale factor in the flat hot Big Bang."""
    # a n_e sigma_T is comoving opacity, and c da/(a² H) is comoving path length.
    redshift = 1 / size - 1
    opacity = size * free_share * _oldest.hydrogen_atoms(redshift) * _thomson
    return diffusion_per_distance(_oldest.baryon_loading(size), opacity) * (
        _c / (size**2 * _oldest.expansion_rate(redshift))
    )


def diffusion_length(redshift, steps=120):
    """Comoving Silk length 1/k_D, using the hydrogen recombination history.

    Above z=1700 hydrogen is taken as fully ionized. The two-level hydrogen
    model supplies middle values below z=1700. Only hydrogen supplies electrons.
    This tight-coupling estimate is for a single epoch. The quadrature has no
    certified truncation bound.
    """
    if not 1000 <= redshift <= 1500:
        raise ChemError("the diffusion estimate covers redshifts from 1000 to 1500")
    if not isinstance(steps, int) or isinstance(steps, bool) or not 60 <= steps <= 10000:
        raise ChemError("the diffusion estimate takes 60 to 10000 steps")
    start = 1700
    width = exact(1) / ((1 + start) * steps)
    early = width * sum(_diffusion_at(width * (i + exact("1/2")), 1) for i in range(steps))
    path = [
        (1 / (1 + z), free) for z, free in _atoms.follow(start=start, end=redshift, steps=steps)
    ]
    late = sum(
        (right - left) * (_diffusion_at(left, first) + _diffusion_at(right, last)) / 2
        for (left, first), (right, last) in pairwise(path)
    )
    return sqrt(early + late)


def _at_recombination(length, redshift):
    """The length is positive and redshift is between 1000 and 1500 inclusive."""
    return length > 0 * _MPC and 1000 <= redshift <= 1500


@law(
    when=_at_recombination,
    source=(
        "Hu and Dodelson, Cosmic Microwave Background Anisotropies (2002), "
        "doi:10.1146/annurev.astro.40.060401.093926, and Silk (1968), doi:10.1086/149449"
    ),
)
def silk_damping(length, redshift):
    """The comoving Silk scale is k_D^-1, so the amplitude falls as exp(-k²/k_D²).

    The scale squares to the integral of the tight-coupling diffusion
    coefficient over comoving light travel, using Friedmann expansion.
    A certified derivation waits on #321 for named-law proofs of the coupled
    perturbation equations and a bound on the diffusion integral.
    """
    return agrees(length, diffusion_length(redshift))


# Drag ends after photons last scatter, when the baryons stop following the photons.
# This redshift is calculated by Planck's recombination model (2018 VI, table 2, baseline).
drag_redshift = exact("1059.94")
desi_radial_ratio = measured("20.98(61)", "desi-2024-vi")


def drag_sound_horizon(redshift=drag_redshift):
    """The comoving distance traversed by sound by the specified baryon drag epoch."""
    return _oldest.sound_horizon(redshift)


def _drag_range(length, redshift):
    """The length is positive and the drag redshift is above zero and below ten million."""
    return length > 0 * _MPC and 0 < redshift < 10**7


@law(
    when=_drag_range,
    source=(
        "Eisenstein and Hu, Baryonic Features in the Matter Transfer Function (1998), "
        "doi:10.1086/305424"
    ),
)
def bao_ruler(length, redshift):
    """The BAO ruler is the sound horizon at baryon drag.

    The length comes from integrating the sound speed over the Friedmann
    background. The universal derivation waits on #321 for integral
    equalities from declared laws and the photon-baryon perturbation equations.
    """
    return agrees(length, drag_sound_horizon(redshift))


def desi_radial_prediction():
    """Predict D_H/r_d at the DESI LRG1 redshift using Planck-only background inputs."""
    return _c / (_oldest.expansion_rate(exact("0.51")) * drag_sound_horizon())


@theorem
def desi_radial_clustering_checks_the_ruler():
    """DESI fits D_H/r_d with a free ruler scale using its own galaxy observations.

    The prediction uses Planck's cosmology and calculated drag redshift.
    DESI fits the displacement of a template in its galaxy correlation data,
    allowing the scale to vary. The predicted ratio is about 22.75, above
    DESI's 20.98 by 1.77 (about 2.9 times the quoted standard error).
    """
    theory = desi_radial_prediction()
    miss = abs(middle(theory) - middle(desi_radial_ratio))
    return (
        bao_ruler(drag_sound_horizon(), drag_redshift)
        and not bao_ruler.applies(drag_sound_horizon(), 0)
        and agrees(theory, desi_radial_ratio)
        and exact("1.7") < miss < exact("1.8")
    )


@theorem
def large_scale_temperature_and_small_scale_diffusion():
    """A potential well is cold, and positive photon diffusion smooths small features."""
    length = diffusion_length(exact(1090))
    return (
        sachs_wolfe(exact("-3e-6"), exact("-1e-6"))
        and superhorizon_matter(0, 0)
        and adiabatic_photons(0, 0, 0)
        and emission_temperature(0, 0, 0)
        and not superhorizon_matter.applies(exact("0.02"), 0)
        and not adiabatic_photons.applies(exact("0.02"), 0, 0)
        and not emission_temperature.applies(exact("0.02"), 0, 0)
        and not sachs_wolfe.applies(exact("0.02"), 0)
        and 3 * _MPC < length < 15 * _MPC
        and silk_damping.applies(length, 1090)
        and not silk_damping.applies(length, 999)
    )
