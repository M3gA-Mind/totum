"""Hawking radiation and blackbody evaporation.

For a free bosonic field near a settled horizon, the library derives the thermal
occupation from mode mixing. Together with the Kerr first law, the temperature fixes
the entropy to one quarter of the area in Planck units, with zero additive constant.

Lighter Schwarzschild holes are hotter. A subextremal Kerr hole losing mass at fixed
angular momentum has a shrinking horizon. The nonrotating lifetime assumes that the
horizon radiates as a blackbody into vacuum, without accretion or exterior scattering.
"""

_holes = use("rotating_black_holes")
_quanta = use("hawking_quanta")
_solar = use("stars").solar_mass
_year = quantity("365.25 day")

assert _quanta.mode_mixing_gives_the_bose_einstein_number_for_every_frequency()
assert _quanta.the_entropy_must_be_a_quarter_of_the_area()
assert _quanta.the_area_entropy_accounts_for_heat_along_every_kerr_change()
assert _holes.a_smaller_black_hole_is_hotter()
assert _holes.shining_shrinks_the_edge_of_a_turning_hole()
assert _holes.blackbody_mass_cubed_falls_at_a_constant_rate()


# Prints:
#
#     one sun: 61.7 billionths of a kelvin, gone after 2.1e+67 years
#     170 million tonnes: gone after 1.3e+10 years
@main
def watch_them_fade():
    """Print the temperature and the life of a hole of one sun, and the life of a small one."""
    pull = _quanta.pull_of_a_still_hole(_solar)
    warmth = _quanta.temperature_of_pull(pull) / quantity("1 K")
    sun = _holes.life_left(_solar) / _year
    small = _holes.life_left(quantity("1.7e11 kg")) / _year
    print(f"one sun: {float(warmth.value * 10**9):.1f} billionths of a kelvin, ", end="")
    print(f"gone after {float(sun.value):.1e} years")
    print(f"170 million tonnes: gone after {float(small.value):.1e} years")
