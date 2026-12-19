from totum import amplitude, use


def test_a_medium_wave_uses_displacement_in_maxwells_current() -> None:
    maxwell = use("maxwell")
    electric = (1, 0, 0)
    electric_slopes = ((0, 0, amplitude(0, 2)), (0, 0, 0), (0, 0, 0))
    magnetic_slopes = ((0, 0, 0), (0, 0, amplitude(0, 4)), (0, 0, 0))
    case = (1, electric, (0, 2, 0), electric_slopes, magnetic_slopes)
    assert maxwell.matter_maxwell(*case, 4, 0, (0, 0, 0))
    assert not maxwell.matter_maxwell(*case, 1, 0, (0, 0, 0))
    assert maxwell.matter_maxwell(*case, amplitude(4, 1), 0, (-1, 0, 0))
    assert not maxwell.matter_maxwell.applies(0, *case[1:], 4, 0, (0, 0, 0))
