"""Spin-orbit coupling of electrons in a layer whose two sides differ: the Rashba effect.

An electron moving through an electric field sees, in its own frame, a magnetic field at right
angles to both its motion and the field. In a layer whose two sides are not alike, such as a
quantum well with a field across it or the surface of a crystal without a centre of symmetry,
this adds alpha (sigma x k) . z to the energy of an electron of wavevector k (Bychkov and Rashba
1984). The spin then points across the motion, one way in one band and the other way in the
other, and the two bands split by 2 alpha k:

    E = hbar^2 k^2 / 2m +- alpha k

Each band is the free parabola shifted sideways by k0 = m alpha / hbar^2. At one energy the two
bands differ in wavenumber by 2 k0, so a spin sent along the layer turns as it goes, by half a
turn over pi / (2 k0) = pi hbar^2 / (2 m alpha).
"""

# Other programs of the library, which this one builds on.
_constants = use("constants")
_m = use("matrices")
_electron = use("particles").electron

# Where the measured numbers below come from.
use("sources")

_hbar = _constants.reduced_planck


def rashba_energy(wavenumber, alpha, mass, branch):
    """The energy of an electron of `wavenumber` in band `branch`, +1 or -1, above where the two
    bands cross: hbar^2 k^2 / 2m + branch alpha k."""
    return _hbar**2 * wavenumber**2 / (2 * mass) + branch * alpha * wavenumber


def band_offset(alpha, mass):
    """How far each band's bottom lies from k = 0: m alpha / hbar^2."""
    return mass * alpha / _hbar**2


def precession_length(alpha, mass):
    """How far an electron goes along the layer while its spin turns half round:
    pi hbar^2 / (2 m alpha), that is pi / (2 k0)."""
    return pi * _hbar**2 / (2 * mass * alpha)


def _a_band(energy, wavenumber, alpha, mass, branch):
    """The wavenumber and alpha are not below zero, the mass is above zero, and the branch is +1
    or -1."""
    return (
        wavenumber >= quantity("0 m^-1")
        and alpha >= quantity("0 J m")
        and mass > quantity("0 kg")
        and branch in (1, -1)
    )


@law(
    when=_a_band,
    source=(
        "Bychkov and Rashba, Oscillatory effects and the magnetic susceptibility of carriers in "
        "inversion layers, J. Phys. C 17, 6039 (1984), doi:10.1088/0022-3719/17/33/015; in the "
        "form of Sakano et al., Phys. Rev. B 86, 085204 (2012), arXiv:1205.3005"
    ),
)
def rashba_bands(energy, wavenumber, alpha, mass, branch):
    """The energy of an electron of `wavenumber` in a layer whose sides differ agrees with
    `rashba_energy`: a parabola raised or lowered by alpha k according to its spin.

    Approximate: it keeps only the term linear in k, for a band with one effective mass that is
    the same in every direction in the layer; at larger k other terms bend and warp the bands.
    """
    return agrees(energy, rashba_energy(wavenumber, alpha, mass, branch))


@theorem
def the_spin_term_splits_each_wavevector_by_twice_alpha_k():
    """The spin term alpha (sigma_x k_y - sigma_y k_x), squared, is alpha^2 k^2 times the
    identity: its two energies are +- alpha k, so the bands split by 2 alpha k. Shown for
    k = (3, 4), of length 5."""
    x, y, _ = _m.pauli
    kx, ky = 3, 4
    term = x * amplitude(ky) - y * amplitude(kx)
    return _m.same(term @ term, _m.identity(2) * amplitude(25))


@theorem
def at_one_energy_the_two_bands_are_twice_the_offset_apart():
    """At the energy where the lower band meets k = 0 again, it lies at 2 k0, while the upper
    band is at 0: two spins of one energy differ in wavenumber by 2 k0."""
    alpha, mass = quantity("0.1 eV nm"), exact("0.1") * _electron.mass
    offset = band_offset(alpha, mass)
    zero = quantity("0 eV")
    return (
        rashba_bands(zero, 2 * offset, alpha, mass, -1)
        and rashba_bands(zero, 0 * offset, alpha, mass, 1)
        and agrees(precession_length(alpha, mass) * offset, pi / 2)
    )


# The conduction band of bismuth tellurium iodide, a crystal without a centre of symmetry, seen
# by soft X-ray photoemission (Sakano et al. 2012): its bottom lies 0.04 +- 0.01 per angstrom from
# k = 0, it crosses the Fermi level at 0.10 +- 0.01 per angstrom, and its bottom is 220 +- 30 meV
# below the Fermi level. From these, taking the bands as parabolas, they find alpha =
# 4.9 +- 1.6 eV angstrom.
_bitei_offset = quantity("0.4 nm^-1")
_bitei_fermi = quantity("1.0 nm^-1")
_bitei_depth = quantity("220 meV")


@theorem
def bismuth_tellurium_iodide_splits_its_bands_by_five_electronvolt_angstroms():
    """From the centres of its measured offset, Fermi wavenumber, and depth, the mass of its
    electrons is 0.062 of a free electron's, alpha is 4.9 eV angstrom as Sakano et al. find, and
    a spin turns half round in 39 angstroms. With the errors of 0.01 per angstrom on both
    wavenumbers, alpha could lie anywhere from about 2 to 20, so only the centres are used."""
    mass = _hbar**2 * (_bitei_fermi - _bitei_offset) ** 2 / (2 * _bitei_depth)
    alpha = _hbar**2 * _bitei_offset / mass
    return (
        exact("0.061") < mass / _electron.mass < exact("0.063")
        and quantity("0.48 eV nm") < alpha < quantity("0.50 eV nm")
        and quantity("3.9 nm") < precession_length(alpha, mass) < quantity("4.0 nm")
    )


@theorem
def a_band_that_is_neither_up_nor_down_is_refused():
    """The branch is the sign of the spin term, so only +1 and -1 are bands."""
    alpha, mass = quantity("0.1 eV nm"), exact("0.1") * _electron.mass
    law = rashba_bands
    k = quantity("1 nm^-1")
    return law.applies(quantity("0 eV"), k, alpha, mass, 1) and not law.applies(
        quantity("0 eV"), k, alpha, mass, 0
    )
