"""Pascal, Gay-Lussac, Joule, and Beer and Lambert: cases that the library does not try itself."""

import pytest

from totum import ChemError, agrees, balance, exact, log, mass, molecule, quantity, use
from totum.chemistry.atoms import C, H, O

DYE, CELL = quantity("10000 L mol^-1 cm^-1"), quantity("1 cm")


@pytest.mark.parametrize(
    ("concentration", "length", "absorptivity"),
    [
        ("0.00001 mol/L", "10 cm", "1000 L mol^-1 cm^-1"),
        ("1.05 mol/L", "38 um", "1000 L mol^-1 cm^-1"),
        ("0.12 mol/L", "3 nm", "100000 L mol^-1 cm^-1"),
        ("0 mol/L", "1 cm", "100000 L mol^-1 cm^-1"),
    ],
)
def test_light_goes_through_as_layer_by_layer(
    concentration: str, length: str, absorptivity: str
) -> None:
    """From ten layers to a hundred million, and up to the strongest solution of the range."""
    case = quantity(concentration), quantity(length), quantity(absorptivity)
    light = use("solutions").light_through
    assert light.applies(*case)
    assert light.gap(*case) < exact("0.005")


def test_two_dyes_in_one_cell_leave_the_share_of_one_after_the_other() -> None:
    solutions, some = use("solutions"), quantity("0.00002 mol/L")
    both = solutions.light_through(some, CELL, DYE) * solutions.light_through(some, CELL, 2 * DYE)
    assert agrees(both, solutions.light_through(some, CELL, 3 * DYE))


def test_a_solution_that_is_too_dark_or_too_strong_is_refused() -> None:
    light = use("solutions").light_through
    with pytest.raises(ChemError, match="does not cover this case"):
        light(quantity("0.001 mol/L"), CELL, DYE)
    with pytest.raises(ChemError, match="does not cover this case"):
        light(quantity("0.5 mol/L"), quantity("10 nm"), quantity("100000 L mol^-1 cm^-1"))


def test_light_and_amounts_below_zero_are_refused() -> None:
    solutions = use("solutions")
    with pytest.raises(ChemError, match="the concentration cannot be below zero"):
        solutions.absorbance(quantity("-1 mol/L"), CELL, DYE)
    for share in (0, exact("1.1")):
        with pytest.raises(ChemError, match="a share of light is above 0 and at most 1"):
            solutions.dissolved(share, CELL, DYE)
    with pytest.raises(ChemError, match="the absorptivity must be a quantity in"):
        solutions.absorbing_area(quantity("1 cm^2"))


def test_the_volumes_of_burning_methane() -> None:
    """One of methane and two of oxygen make one of carbon dioxide and two of steam."""
    methane, oxygen = molecule(C + H * 4), molecule(O * 2)
    carbon_dioxide, steam = molecule(C + O * 2), molecule(H * 2 + O)
    burn = balance(methane + oxygen >> carbon_dioxide + steam)
    used, made = use("gases").combining_volumes(burn, quantity("1 bar"), quantity("500 K"))
    unit = used[methane]
    assert (used[oxygen] / unit, made[carbon_dioxide] / unit, made[steam] / unit) == (2, 1, 2)


def test_the_mass_of_combining_gases_is_kept_though_their_volume_is_not() -> None:
    gases = use("gases")
    hydrogen, oxygen, steam = molecule(H * 2), molecule(O * 2), molecule(H * 2 + O)
    burn = balance(hydrogen + oxygen >> steam)
    used, made = gases.combining_volumes(burn, quantity("1 bar"), quantity("400 K"))
    assert sum(made.values()) / sum(used.values()) == exact("2/3")
    weigh = [sum(v * mass(s) for s, v in side.items()) for side in (used, made)]
    assert weigh[0] == weigh[1]


def test_a_narrower_piston_gets_a_smaller_force() -> None:
    force = use("fluids").pressed_force(quantity("100 N"), quantity("4 cm^2"), quantity("1 cm^2"))
    assert force == quantity("25 N")


def test_a_resistor_turns_all_that_a_capacitor_held_into_heat() -> None:
    """Add up the heat in 4000 slices of 20 time constants, each taken at its middle."""
    circuits = use("circuits")
    volts, ohms, farads = quantity("5 V"), quantity("1 kohm"), quantity("1 uF")
    slice_ = ohms * farads / 200
    heat = sum(
        circuits.heat_per_time(
            circuits.discharging(volts, ohms, farads, slice_ * (2 * k + 1) / 2) / ohms, ohms
        )
        * slice_
        for k in range(4000)
    )
    # Such slices miss a share of (slice / half the time constant)^2 / 24: 4 millionths.
    assert abs(heat / circuits.stored_energy(farads, volts) - 1) < exact("0.00001")


def test_an_absorptivity_is_an_area_per_molecule() -> None:
    area = use("solutions").absorbing_area(DYE)
    per_mole = area * use("constants").avogadro / log(10)
    assert agrees(per_mole, quantity("1000 m^2/mol"))
