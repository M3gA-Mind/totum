"""The chemical elements: symbols, atomic numbers, and standard atomic weights.

`Element` is one element, or one isotope of it. `atoms.py` makes one variable for each.
"""

from dataclasses import dataclass
from fractions import Fraction

from totum.errors import ChemError

# Every element in order of atomic number, as `symbol:weight`. Weights are the
# abridged (at most five significant figure) IUPAC standard atomic weights in g/mol.
# Elements with no characteristic isotopic composition have no weight.
_TABLE = """
H:1.008 He:4.0026 Li:6.94 Be:9.0122 B:10.81 C:12.011 N:14.007 O:15.999 F:18.998 Ne:20.18
Na:22.99 Mg:24.305 Al:26.982 Si:28.085 P:30.974 S:32.06 Cl:35.45 Ar:39.95 K:39.098
Ca:40.078 Sc:44.956 Ti:47.867 V:50.942 Cr:51.996 Mn:54.938 Fe:55.845 Co:58.933 Ni:58.693
Cu:63.546 Zn:65.38 Ga:69.723 Ge:72.63 As:74.922 Se:78.971 Br:79.904 Kr:83.798 Rb:85.468
Sr:87.62 Y:88.906 Zr:91.224 Nb:92.906 Mo:95.95 Tc Ru:101.07 Rh:102.91 Pd:106.42
Ag:107.87 Cd:112.41 In:114.82 Sn:118.71 Sb:121.76 Te:127.6 I:126.9 Xe:131.29 Cs:132.91
Ba:137.33 La:138.91 Ce:140.12 Pr:140.91 Nd:144.24 Pm Sm:150.36 Eu:151.96 Gd:157.25
Tb:158.93 Dy:162.5 Ho:164.93 Er:167.26 Tm:168.93 Yb:173.05 Lu:174.97 Hf:178.49 Ta:180.95
W:183.84 Re:186.21 Os:190.23 Ir:192.22 Pt:195.08 Au:196.97 Hg:200.59 Tl:204.38 Pb:207.2
Bi:208.98 Po At Rn Fr Ra Ac Th:232.04 Pa:231.04 U:238.03 Np Pu Am Cm Bk Cf Es Fm Md No
Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og
"""


@dataclass(frozen=True)
class Element:
    """A chemical element, or one isotope of it.

    `weight` is exact, or `None` if none is standardized, as for a single isotope. Without
    `isotope`, an atom is of the usual mix, which is not the same as any one isotope.
    """

    number: int
    symbol: str
    weight: Fraction | None
    isotope: int | None = None
    """The mass number: how many protons and neutrons this isotope has."""

    def __str__(self) -> str:
        return f"[{self.isotope}{self.symbol}]" if self.isotope else self.symbol

    def of_mass(self, number: int) -> Element:
        """The isotope of this element with this many protons and neutrons."""
        if not isinstance(number, int) or isinstance(number, bool) or number < self.number:
            raise ChemError(f"{self} has no isotope {number!r}: it has {self.number} protons")
        return Element(self.number, self.symbol, None, number)


def _load() -> dict[str, Element]:
    elements = {}
    for number, entry in enumerate(_TABLE.split(), start=1):
        symbol, _, weight = entry.partition(":")
        elements[symbol] = Element(number, symbol, Fraction(weight) if weight else None)
    return elements


ELEMENTS = _load()
"""Every element, keyed by symbol."""
