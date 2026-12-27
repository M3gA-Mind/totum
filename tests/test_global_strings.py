"""What the global string of `ideal_flow` refuses, and its loop law on a case of its own."""

import pytest

from totum import ChemError, exact, exp, use


def test_a_loop_shrinks_by_kappa_and_the_law_refuses_one_that_is_gone() -> None:
    """With ln(R / delta) = 50 and Gamma = 65, kappa is 65 / (100 pi), about 0.207: a loop of
    length 10 is 7.93 long after 10. The law refuses a loop past its end and a ratio of 1, and
    the tension refuses a string no wider than its core, with a message."""
    flow = use("ideal_flow")
    law = flow.global_string_loop_decays
    ratio = exp(50)
    kappa = flow.shrinking_rate(ratio)
    assert exact("0.206") < kappa < exact("0.207")
    length = flow.loop_length(exact(10), exact(10), ratio)
    assert law(length, exact(10), exact(10), ratio, 65)
    assert not law(length + 1, exact(10), exact(10), ratio, 65)
    assert not law.applies(length, exact(10), exact(60), ratio, 65)
    assert not law.applies(length, exact(10), exact(10), exact(1), 65)
    with pytest.raises(ChemError, match="must be above 1"):
        flow.global_string_tension(exact(1), exact(1))
