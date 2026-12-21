"""Things that exist, and drawing outcomes at random."""

import copy
import pickle
from fractions import Fraction

import pytest

from totum import ChemError, quantity, sample, sin, thing
from totum.language.things import Thing

COIN = {"heads": Fraction(1, 2), "tails": Fraction(1, 2)}


def test_a_thing_holds_its_properties() -> None:
    photon = thing("photon", charge=0, spin=1)
    assert (photon.charge, photon.spin, str(photon)) == (0, 1, "photon")
    for again in (copy.copy(photon), copy.deepcopy(photon), pickle.loads(pickle.dumps(photon))):
        assert again == photon
    assert {photon: "light"}[thing("photon", charge=0, spin=1)] == "light"


def test_a_missing_property_is_named() -> None:
    with pytest.raises(ChemError, match="photon has no 'colour' on record, only: charge"):
        _ = thing("photon", charge=0).colour


def test_sampling_repeats_for_the_same_seed() -> None:
    assert sample(COIN, 50, seed=1) == sample(COIN, 50, seed=1)
    assert sample(COIN, 50, seed=1) != sample(COIN, 50, seed=2)
    assert sample(COIN, 0, seed=1) == []


def test_sampling_follows_the_chances() -> None:
    draws = sample({"never": 0, "rare": Fraction(1, 10), "common": Fraction(9, 10)}, 10_000, seed=3)
    # Five standard deviations of a count with this chance is 150.
    assert abs(draws.count("rare") - 1000) < 150
    assert "never" not in draws


def test_sampling_accepts_chances_with_errors() -> None:
    up = sin(1) ** 2
    assert set(sample({"up": up, "down": 1 - up}, 100, seed=4)) == {"up", "down"}


def test_sampling_rejects_impossible_chances() -> None:
    with pytest.raises(ChemError, match=r"add up to 0\.5, not 1"):
        sample({"heads": Fraction(1, 2)}, 1, seed=1)
    with pytest.raises(ChemError, match="not negative"):
        sample({"a": 2, "b": -1}, 1, seed=1)
    with pytest.raises(ChemError, match="exact number"):
        sample({"a": quantity("1 m")}, 1, seed=1)
    with pytest.raises(ChemError, match="cannot be negative"):
        sample(COIN, -1, seed=1)


def test_nobody_can_change_a_thing_later() -> None:
    """Programs that use a library share its things, so one could change them for all others."""
    known = {"charge": 0}
    made = Thing("photon", known)
    for one in (thing("photon", charge=0), made):
        with pytest.raises(TypeError, match="does not support item assignment"):
            one.properties["charge"] = 1  # type: ignore[index]
    known["charge"] = 1
    assert made == thing("photon", charge=0)
