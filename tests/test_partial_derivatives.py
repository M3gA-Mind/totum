"""Independent replay of exact polynomial partial derivative records."""

import copy
from typing import Any

from totum import check_partial_derivative_certificate


def test_replays_a_partial_derivative_in_the_selected_variable() -> None:
    certificate: dict[str, Any] = {
        "kind": "polynomial_partial_derivative",
        "variables": ["t", "x"],
        "axis": 1,
        "source": [["3", [[0, 2], [1, 1]]], ["2", [[1, 2]]], ["5", []]],
        "derivative": [["3", [[0, 2]]], ["4", [[1, 1]]]],
    }
    assert check_partial_derivative_certificate(certificate)

    changed_source = copy.deepcopy(certificate)
    changed_source["source"][0][0] = "4"
    assert not check_partial_derivative_certificate(changed_source)

    changed_axis = copy.deepcopy(certificate)
    changed_axis["axis"] = 0
    assert not check_partial_derivative_certificate(changed_axis)

    changed_derivative = copy.deepcopy(certificate)
    changed_derivative["derivative"][1][0] = "5"
    assert not check_partial_derivative_certificate(changed_derivative)


def test_rejects_malformed_or_noncanonical_partial_derivative_records() -> None:
    certificate: dict[str, Any] = {
        "kind": "polynomial_partial_derivative",
        "variables": ["t", "x"],
        "axis": 1,
        "source": [["3", [[0, 2], [1, 1]]], ["2", [[1, 2]]], ["5", []]],
        "derivative": [["3", [[0, 2]]], ["4", [[1, 1]]]],
    }
    forged = copy.deepcopy(certificate)
    forged["variables"] = ["t", "t"]
    assert not check_partial_derivative_certificate(forged)
    forged = copy.deepcopy(certificate)
    forged["axis"] = True
    assert not check_partial_derivative_certificate(forged)
    forged = copy.deepcopy(certificate)
    forged["derivative"] = [[1.0, [[0, 2]]], ["4", [[1, 1]]]]
    assert not check_partial_derivative_certificate(forged)
