"""Why formulas are worth having: they give what nature does without following every step.

Each question below is answered twice. The raw way lets things interact: stars pull on each
other, molecules collide, and light bounces. The short way is one formula. `totum` compares
the two whenever it checks the library, so here the formula can be used on its own.
"""

from totum import *

orbits, gases, relativity = use("orbits"), use("gases"), use("relativity")
wells, electron = use("wells"), use("particles").electron

# None of these cases is among those that the library tried.
questions = {
    "how long two stars take to circle": (
        orbits.two_body_period,
        (quantity("3 au"), exact("0.3"), orbits.sun.pull, orbits.sun.pull / 2),
    ),
    "how hard 20 molecules push": (
        gases.pressure_of_molecules,
        (20, quantity("30 nm"), quantity("1 nm"), quantity("500 K")),
    ),
    "what a joule of light weighs": (
        relativity.mass_of_trapped_energy,
        (quantity("1 J"), quantity("30 cm"), quantity("2 m s^-2")),
    ),
    "how often an electron tunnels": (
        wells.tunnelling_chance,
        (quantity("2 eV"), quantity("6 eV"), quantity("0.3 nm"), electron.mass),
    ),
}


@theorem
def the_shortcuts_hold_for_new_cases():
    return all(shortcut.gap(*case) < shortcut.within for shortcut, case in questions.values())


@theorem
def four_billion_years_take_one_line():
    """Following Earth this long would take over 10^12 steps. It went round 4.54 billion times."""
    path = orbits.earth_orbit
    year = orbits.two_body_period(
        path.half_length, path.eccentricity, orbits.sun.pull, orbits.earth.pull
    )
    laps = quantity("4.54e9 yr") / year
    return abs(laps / exact("4.54e9") - 1) < exact("0.0001")


@theorem
def the_sun_loses_four_million_tonnes_a_second():
    """It shines energy away, and by E = m c^2 that energy had a mass."""
    second = quantity("1 s")
    lost = relativity.mass_of_trapped_energy(
        orbits.sun.brightness * second, quantity("1 m"), quantity("1 m s^-2")
    )
    return abs(lost - quantity("4.26e9 kg")) < quantity("0.01e9 kg")


# Prints:
#
#     how long two stars take to circle: 133890086.4 ± 0.049 s
#       the raw way differs by 5e-06 of that
#     how hard 20 molecules push: 5113.514815 kg m^-1 s^-2
#       the raw way differs by 0.002 of that
#     what a joule of light weighs: 1.112650056e-17 kg
#       the raw way differs by 7e-18 of that
#     how often an electron tunnels: 0.007577178059 ± 4.3e-11
#       the raw way differs by 2e-06 of that
#
@main
def answer_each_question_both_ways():
    for question, (shortcut, case) in questions.items():
        print(f"{question}: {shortcut(*case)}")
        print(f"  the raw way differs by {float(shortcut.gap(*case).most):.1g} of that")
