"""Measured quantities give proofs their exact, closed bounds and evidence."""

from totum.checking.checker import check


def test_a_measured_constant_is_an_unknown_inside_its_ball() -> None:
    result = check(
        "from totum import *\n"
        'source("test-measurement", "A test measurement")\n'
        'constant = measured("1.0(1) m", "test-measurement")\n'
        'x = measured_unknown("x", constant)\n'
        'low = constant.least * quantity("1 m")\n'
        'high = constant.most * quantity("1 m")\n'
        "assert x >= low\n"
        "assert x <= high\n"
        "assert not x < low\n"
        "assert not x > high\n"
    )
    assert result.ok, result.problems
    assert all(evidence.measured for evidence in result.evidence)


def test_evidence_lists_the_measurement_a_proof_rests_on() -> None:
    result = check(
        "from totum import *\n"
        'source("test-measurement", "A test measurement")\n'
        'constant = measured("1.0(1) m", "test-measurement", sample="sample A")\n'
        'x = measured_unknown("x", constant)\n'
        'low = constant.least * quantity("1 m")\n'
        "@theorem\n"
        "def x_is_positive():\n"
        "    return show(x >= low)\n"
    )
    assert result.ok, result.problems
    [evidence] = result.evidence
    assert evidence.measured
    assert {ref.key for ref in evidence.sources} == {"test-measurement"}
    assert {ctx.sample for ctx in evidence.contexts} == {"sample A"}


def test_evidence_keeps_measurements_used_by_symbolic_assumptions() -> None:
    result = check(
        """
source("test-measurement", "A test measurement")
reading = measured("2.00(1) m", "test-measurement")
x = measured_unknown("x", reading)
y = unknown("y", "m")

@theorem
def y_is_positive():
    with given(y == x):
        return show(y > quantity("1 m"))
"""
    )
    assert result.ok, result.problems
    [evidence] = result.evidence
    assert {ref.key for ref in evidence.sources} == {"test-measurement"}


def test_a_dimensionless_measurement_keeps_its_bounds() -> None:
    result = check(
        "from totum import *\n"
        'source("test-measurement", "A test measurement")\n'
        'constant = measured("1.0(1)", "test-measurement")\n'
        'x = measured_unknown("x", constant)\n'
        "assert x >= constant.least\n"
        "assert x <= constant.most\n"
    )
    assert result.ok, result.problems


def test_exact_measurement_keeps_its_source_when_named_in_a_symbolic_formula() -> None:
    result = check(
        """
source("exact-test-reading", "An exact test reading")
reading = measured("2(0)", "exact-test-reading")
coefficient = measured_unknown("coefficient", reading)
x = unknown("x")
twice = coefficient * x

@theorem
def coefficient_is_two():
    return show(twice == x + x)
"""
    )
    assert result.ok, result.problems
    [evidence] = result.evidence
    assert {reference.key for reference in evidence.sources} == {"exact-test-reading"}
