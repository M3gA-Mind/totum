"""Why formulas are worth having: they give what nature does without following every step.

Each question below is answered twice. The raw way lets things interact: stars pull on each
other, molecules collide, and light bounces. The short way is one formula. `totum` compares
the two whenever it checks the library, so here the formula can be used on its own.
"""

# The laws that give the shortcuts, each a program in the library.
orbits, gases, relativity = use("orbits"), use("gases"), use("relativity")
wells, electron = use("wells"), use("particles").electron

# None of these cases is among those that the library tried.
questions = {
    # Two stars 3 au apart on average, in an orbit stretched by 0.3: one
    # like the sun, and one of half its mass.
    "how long two stars take to circle": (
        orbits.two_body_period,
        (quantity("3 au"), exact("0.3"), orbits.sun.pull, orbits.sun.pull / 2),
    ),
    # 20 molecules, each 1 nm across, in a box 30 nm wide, at 500 K.
    "how hard 20 molecules push": (
        gases.pressure_of_molecules,
        (20, quantity("30 nm"), quantity("1 nm"), quantity("500 K")),
    ),
    # A joule of light, held in a body 30 cm long and pushed at 2 m/s^2.
    "what a joule of light weighs": (
        relativity.mass_of_trapped_energy,
        (quantity("1 J"), quantity("30 cm"), quantity("2 m s^-2")),
    ),
    # An electron with 2 eV, at a barrier 6 eV high and 0.3 nm thick.
    "how often an electron tunnels": (
        wells.tunnelling_chance,
        (quantity("2 eV"), quantity("6 eV"), quantity("0.3 nm"), electron.mass),
    ),
}


@theorem
def the_shortcuts_hold_for_new_cases():
    """In each new case, the formula is as close to the raw way as it claims."""
    return all(shortcut.gap(*case) < shortcut.within for shortcut, case in questions.values())


@theorem
def four_billion_years_take_one_line():
    """Following Earth this long would take over 10^12 steps. It went round 4.54 billion times."""
    path = orbits.earth_orbit

    # Earth's year, from the formula for the sun and Earth together.
    year = orbits.two_body_period(
        path.half_length, path.eccentricity, orbits.sun.pull, orbits.earth.pull
    )

    # The laps in 4.54 billion years, against 4.54 billion.
    laps = quantity("4.54e9 yr") / year
    return abs(laps / exact("4.54e9") - 1) < exact("0.0001")


@theorem
def the_sun_loses_four_million_tonnes_a_second():
    """It shines energy away, and by E = m c^2 that energy had a mass."""
    # The energy that the sun shines away in one second, held as if in a body.
    # Its size and the push do not matter. 4.26e9 kg is E / c^2.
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
    """Print each formula's answer, and how far the raw way differs."""
    for question, (shortcut, case) in questions.items():
        print(f"{question}: {shortcut(*case)}")
        print(f"  the raw way differs by {float(shortcut.gap(*case).most):.1g} of that")
