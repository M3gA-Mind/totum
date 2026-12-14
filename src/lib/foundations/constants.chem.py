"""The constants of nature.

The speed of light, the Planck constant, the elementary charge, and the Boltzmann and
Avogadro constants are exact: they define the SI units. The others are measured, or follow
from measured ones.
"""

from totum import *

_CODATA = "CODATA 2022, https://physics.nist.gov/cuu/Constants"

speed_of_light = quantity("299792458 m/s")
planck = quantity("6.62607015e-34 J s")
elementary_charge = quantity("1.602176634e-19 C")
boltzmann = quantity("1.380649e-23 J/K")
avogadro = quantity("6.02214076e23 mol^-1")

gas_constant = avogadro * boltzmann
faraday = avogadro * elementary_charge
reduced_planck = planck / (2 * pi)
stefan_boltzmann = 2 * pi**5 * boltzmann**4 / (15 * planck**3 * speed_of_light**2)

# Set by convention, for falling bodies on Earth.
standard_gravity = quantity("9.80665 m s^-2")

gravitational = measured("6.67430(15)e-11 m^3 kg^-1 s^-2", _CODATA)
fine_structure = measured("7.2973525643(11)e-3", _CODATA)
vacuum_permittivity = measured("8.8541878188(14)e-12 F/m", _CODATA)
vacuum_permeability = measured("1.25663706127(20)e-6 N A^-2", _CODATA)
dalton = measured("1.66053906892(52)e-27 kg", _CODATA)

coulomb = 1 / (4 * pi * vacuum_permittivity)


@theorem
def gas_constant_value():
    return gas_constant == quantity("8.31446261815324 J/mol/K")


@theorem
def faraday_value():
    return faraday == quantity("96485.3321233100184 C/mol")


@theorem
def stefan_boltzmann_value():
    published = quantity("5.670374419e-8 J s^-1 m^-2 K^-4")
    return abs(stefan_boltzmann - published) < quantity("1e-17 J s^-1 m^-2 K^-4")


@theorem
def light_is_fixed_by_electricity_and_magnetism():
    return agrees(1 / (vacuum_permittivity * vacuum_permeability), speed_of_light**2)


@theorem
def the_fine_structure_constant_compares_electricity_with_quantum_action():
    strength = coulomb * elementary_charge**2 / (reduced_planck * speed_of_light)
    return agrees(strength, fine_structure)


@theorem
def a_mole_of_daltons_is_almost_a_gram():
    return abs(avogadro * dalton - quantity("1 g/mol")) < quantity("1e-8 g/mol")
