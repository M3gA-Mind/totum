"""Fermions of two spin states that interact as strongly as they can: the unitary gas.

At a Feshbach resonance the scattering length of two atoms grows without bound and drops out.
Then the only energy left is the Fermi energy E_F of a free gas of the same density, and every
quantity at zero temperature is a pure number times its free-gas value. The chemical potential
is mu = xi E_F, where xi, the Bertsch parameter, was measured as 0.376(5) (Ku et al. 2012). From
that follow the energy (3/5) N xi E_F and the speed of sound sqrt(xi / 3) v_F. The gas turns
superfluid below T_c = 0.167(13) T_F.

The gas is named by the Fermi wave number k_F, with n = k_F^3 / (3 pi^2) atoms per volume over
both spin states. xi itself cannot be worked out here: that needs quantum Monte Carlo.
"""

from totum.numbers.units import as_quantity as _as_quantity

use("sources")

_hbar = use("constants").reduced_planck

# Ku, Sommer, Cheuk and Zwierlein, Science 335, 563 (2012), from the coldest points of the
# chemical potential, the energy and the free energy, with the systematic error of the range
# of the interaction. The position of the resonance may shift it by at most 2% more.
bertsch = measured("0.376(5)", "ku-2012")

# The same work: the superfluid transition, from the peak of the compressibility and the
# specific heat.
critical_ratio = measured("0.167(13)", "ku-2012")


def _need(**values):
    """Refuse a value that is not above zero, saying which it was."""
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def fermi_energy(wave_number, mass):
    """E_F = hbar^2 k_F^2 / (2 m): the highest filled level of a free gas of this density."""
    _need(wave_number=wave_number, mass=mass)
    return (_hbar * wave_number) ** 2 / (2 * mass)


def number_density(wave_number):
    """n = k_F^3 / (3 pi^2): the atoms per volume in both spin states, up to k_F."""
    _need(wave_number=wave_number)
    return wave_number**3 / (3 * pi**2)


def energy_per_atom(wave_number, mass, xi=bertsch):
    """The energy per atom at zero temperature: (3/5) xi E_F, with the measured xi unless given."""
    return exact("3/5") * xi * fermi_energy(wave_number, mass)


def sound_speed(wave_number, mass, xi=bertsch):
    """The speed of sound at zero temperature: sqrt(xi / 3) v_F, with v_F = hbar k_F / m."""
    return sqrt(xi / 3) * _hbar * wave_number / mass


def _positive_fermi_energy(chemical_potential, fermi):
    """The Fermi energy is above zero."""
    return fermi > 0 * fermi


@law(
    when=_positive_fermi_energy,
    source=(
        "Ku, Sommer, Cheuk and Zwierlein, Revealing the superfluid lambda transition in the"
        " universal thermodynamics of a unitary Fermi gas, Science 335, 563 (2012),"
        " arXiv:1110.3309"
    ),
)
def bertsch_chemical_potential(chemical_potential, fermi):
    """At zero temperature and infinite scattering length, mu = xi E_F with xi = 0.376(5).

    That mu is a pure number times E_F follows because E_F is the only energy left; the number
    is measured. A range of the interaction, or a little temperature, moves it.
    """
    return agrees(chemical_potential, bertsch * fermi)


def _positive_fermi_temperature(critical, fermi_temperature):
    """The Fermi temperature is above zero."""
    return fermi_temperature > 0 * fermi_temperature


@law(
    when=_positive_fermi_temperature,
    source=(
        "Ku, Sommer, Cheuk and Zwierlein, Science 335, 563 (2012): T_c / T_F = 0.167(13),"
        " arXiv:1110.3309"
    ),
)
def superfluid_onset(critical, fermi_temperature):
    """A unitary gas turns superfluid at T_c = 0.167(13) T_F, with T_F = E_F / k.

    A temperature fits if its ratio to T_F lies within the measured error of 0.167.
    """
    gap = _as_quantity(critical / fermi_temperature - critical_ratio)
    return gap.least <= 0 <= gap.most


@theorem
def the_energy_is_three_fifths_of_the_chemical_potential_per_atom():
    """Adding atoms at mu = xi E_F up to k_F builds the energy N (3/5) xi E_F.

    The change of the energy with k_F is mu times the change of the number of atoms, as it
    must be at zero temperature.
    """
    number = unknown("fermi_wave_number", "m^-1")
    mass = unknown("atom_mass", "kg")
    volume = unknown("volume", "m^3")
    xi = unknown("bertsch_parameter")
    # hbar and 3 pi^2 are not exact, and the steps hold for any positive values of them.
    hbar = unknown("reduced_planck", "J s")
    sphere = unknown("three_pi_squared")
    with given(number > 0, mass > 0, volume > 0, xi > 0, hbar > 0, sphere > 0):
        fermi = (hbar * number) ** 2 / (2 * mass)
        atoms = volume * number**3 / sphere
        energy = atoms * exact("3/5") * xi * fermi
        rates = [(number, 1)]
        return show(change(energy, rates) == xi * fermi * change(atoms, rates))


@theorem
def sound_travels_at_the_root_of_xi_over_three_times_the_fermi_speed():
    """c^2 = (n / m) d mu / dn gives xi v_F^2 / 3, with mu = xi E_F and n = k_F^3 / (3 pi^2)."""
    number = unknown("fermi_wave_number", "m^-1")
    mass = unknown("atom_mass", "kg")
    xi = unknown("bertsch_parameter")
    # As above, hbar and 3 pi^2 stand for any positive values.
    hbar = unknown("reduced_planck", "J s")
    sphere = unknown("three_pi_squared")
    with given(number > 0, mass > 0, xi > 0, hbar > 0, sphere > 0):
        potential = xi * (hbar * number) ** 2 / (2 * mass)
        density = number**3 / sphere
        rates = [(number, 1)]
        squared = density / mass * change(potential, rates) / change(density, rates)
        return show(squared == xi * (hbar * number / mass) ** 2 / 3)


@theorem
def the_free_gas_quantities_scale_by_xi():
    """mu, the energy per atom and the square of the speed of sound are xi times their free-gas
    values, (1, 3/5 and 1/3) times E_F or v_F^2."""
    mass = quantity("1e-26 kg")
    wave = quantity("1e7 m^-1")
    fermi = fermi_energy(wave, mass)
    return (
        bertsch_chemical_potential(bertsch * fermi, fermi)
        and not bertsch_chemical_potential(fermi, fermi)
        and not bertsch_chemical_potential.applies(fermi, 0 * fermi)
        # With xi = 3/4 the numbers are plain: 9/20 of E_F, and half of v_F.
        and agrees(energy_per_atom(wave, mass, exact("3/4")), exact("9/20") * fermi)
        and agrees(sound_speed(wave, mass, exact("3/4")), _hbar * wave / mass / 2)
        and agrees(sound_speed(wave, mass), quantity("37.3 mm/s"))
        and agrees(number_density(wave), quantity("1e21 m^-3") / (3 * pi**2))
    )


@theorem
def a_gas_at_one_microkelvin_of_fermi_temperature_turns_superfluid_near_170_nk():
    """T_c = 0.167(13) T_F: 167 nK at T_F = 1 uK, and not at half that."""
    fermi_temperature = quantity("1 uK")
    return (
        superfluid_onset(quantity("167 nK"), fermi_temperature)
        and not superfluid_onset(quantity("80 nK"), fermi_temperature)
        and superfluid_onset.applies(quantity("167 nK"), fermi_temperature)
        and not superfluid_onset.applies(quantity("167 nK"), 0 * fermi_temperature)
    )
