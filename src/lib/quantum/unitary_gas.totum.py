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


# Tan's contact: what every two-spin Fermi gas with a large scattering length a shares, at any
# 1/a, not only at 1/a = 0. The contact C is the weight of the momentum tail, n(k) -> C / k^4 in
# each spin state, for |a|^-1 << k << 1 / (range of the force).

_TAN = (
    "Braaten, Universal relations for fermions with large scattering length, arXiv:1008.2922"
    " (2010), eqs. 2, 8, 12, 17 and 18; Tan, Ann. Phys. 323, 2952 and 2971 (2008)"
)
_kg = quantity("1 kg")


def _a_tail_that_is_not_below_zero(slope, contact, mass):
    """The contact is not below zero, and the mass is above zero."""
    return contact >= 0 * contact and mass > 0 * _kg


@law(when=_a_tail_that_is_not_below_zero, source=_TAN)
def tan_adiabatic(slope, contact, mass):
    """Turning 1/a slowly changes the energy at the rate dE / d(1/a) = -hbar^2 C / (4 pi m).

    The derivative is at fixed entropy and fixed numbers of atoms. A contact below zero is
    refused: C / k^4 is how many atoms are at a large wave number, which cannot be negative.
    """
    return agrees(slope, -(_hbar**2) * contact / (4 * pi * mass))


def _a_homogeneous_gas(pressure, energy_density, contact_density, mass, inverse_length):
    """The contact density is not below zero, and the mass is above zero."""
    return contact_density >= 0 * contact_density and mass > 0 * _kg


@law(when=_a_homogeneous_gas, source=_TAN)
def tan_pressure(pressure, energy_density, contact_density, mass, inverse_length):
    """In a uniform gas, P = (2/3) E/V + hbar^2 (C/V) / (12 pi m a), written with 1/a.

    At 1/a = 0, the unitary gas, it is P = (2/3) E/V, as for a free gas. A contact below zero
    is refused, as in `tan_adiabatic`.
    """
    expected = exact("2/3") * energy_density + (
        _hbar**2 * contact_density * inverse_length / (12 * pi * mass)
    )
    return agrees(pressure, expected)


@theorem
def a_shallow_dimer_has_contact_eight_pi_over_a():
    """A weakly bound pair, E = -hbar^2 / (m a^2), has by the adiabatic relation
    C = 8 pi / a (eq. 18) for every a > 0. For a = 100 nm the law holds at that contact and
    refuses a negative one."""
    x, hbar = unknown("inverse length"), unknown("reduced planck")
    m, circle = unknown("mass"), unknown("circle constant")
    with given(x > 0, m > 0, hbar > 0, circle > 0):
        slope = change(-(hbar**2) * x**2 / m, [(x, 1)])
        contact = -4 * circle * m * slope / hbar**2
        dimer = show(contact == 8 * circle * x)
    inverse, mass = 1 / quantity("100 nm"), quantity("1e-26 kg")
    found = -2 * _hbar**2 * inverse / mass
    return (
        dimer
        and tan_adiabatic(found, 8 * pi * inverse, mass)
        and not tan_adiabatic(found, 4 * pi * inverse, mass)
        and tan_adiabatic.applies(found, 8 * pi * inverse, mass)
        and not tan_adiabatic.applies(-found, -8 * pi * inverse, mass)
    )


@theorem
def the_pressure_relation_follows_from_the_adiabatic_one_and_scaling():
    """Lengths are the only scale: shrink every length by s and E grows by s^2. So
    E = F(L / a) / L^2 for a box of side L. For every cubic F, P = -dE/dV and the contact from
    dE/d(1/a) obey the pressure relation (eq. 12). At 1/a = 0 a unitary gas at k_F = 1 per um
    has P = (2/3) E/V."""
    side, x = unknown("side"), unknown("inverse length")
    hbar, m, circle = unknown("reduced planck"), unknown("mass"), unknown("circle constant")
    c0, c1, c2, c3 = (unknown(f"c{k}") for k in range(4))
    with given(side > 0, m > 0, hbar > 0, circle > 0):
        y = side * x
        energy = (c0 + c1 * y + c2 * y**2 + c3 * y**3) / side**2
        pressure = -change(energy, [(side, 1)]) / (3 * side**2)
        contact = -4 * circle * m * change(energy, [(x, 1)]) / hbar**2
        volume = side**3
        relation = show(
            pressure
            == exact("2/3") * energy / volume + hbar**2 * (contact / volume) * x / (12 * circle * m)
        )
    wave, mass = quantity("1 um^-1"), quantity("1e-26 kg")
    density = number_density(wave) * energy_per_atom(wave, mass)
    zero = 0 * wave
    contact = quantity("1 um^-4")
    return (
        relation
        and tan_pressure(exact("2/3") * density, density, contact, mass, zero)
        and not tan_pressure(density, density, contact, mass, zero)
        and tan_pressure.applies(exact("2/3") * density, density, contact, mass, zero)
        and not tan_pressure.applies(exact("2/3") * density, density, -contact, mass, zero)
    )
