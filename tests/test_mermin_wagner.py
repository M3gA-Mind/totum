"""No order in a chain or a sheet of spins that can turn (Mermin and Wagner)."""

from totum import exact, quantity, use


def test_turning_spins_in_a_chain_or_a_sheet_have_no_order() -> None:
    spins = use("lined_up_spins")
    warm = quantity("10 K")
    for dimensions in (1, 2):
        for components in (2, 3):
            assert spins.mermin_wagner(exact(0), dimensions, warm, components)
            assert not spins.mermin_wagner(exact("0.1"), dimensions, warm, components)


def test_the_theorem_is_silent_on_flipping_spins_solids_and_zero_heat() -> None:
    spins = use("lined_up_spins")
    law, warm = spins.mermin_wagner, quantity("10 K")
    assert not law.applies(exact("0.9"), 2, warm, 1)
    assert not law.applies(exact("0.9"), 3, warm, 3)
    assert not law.applies(exact("0.9"), 2, 0 * warm, 3)
    assert not law.applies(exact("0.9"), 2, warm, True)
