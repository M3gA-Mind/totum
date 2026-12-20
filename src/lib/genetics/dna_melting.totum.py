"""When two strands of DNA come apart: the nearest-neighbour model of SantaLucia.

A double strand is held by the hydrogen bonds of each pair and, more, by how each pair stacks on
the next. So the energy of a double strand is a sum over each two pairs in a row, its nearest
neighbours, and two more terms for starting it at its two ends. From the enthalpy H and entropy S
of that sum, the strands are half apart at the melting temperature

    Tm = H / (S + R ln C)

where C is the total concentration of strands, in mol/L, when a strand pairs with itself, and a
quarter of it when two different strands pair in equal amounts.

The parameters are the unified ones of SantaLucia (1998), PNAS 95:1460, Table 2, for 1 M NaCl. They
were fit to 108 double strands measured by Allawi and SantaLucia (1997). The paper puts the Tm of
26 duplexes shorter than 17 pairs within 2.2 C on average; the duplexes here all have 8 pairs. They
are from Bommarito, Peyret, and SantaLucia (2000), Nucleic Acids Research 28:1929, Table 1, in 1 M
NaCl at pH 7, where each Tm is worked out at 0.1 mM of strands from the H and S that were measured
at 8 to 10 concentrations. TTAGCTAA and ACAGCTGT were first measured there, after the parameters
were fit. The others are older, and may have been among the 108.

The paper prints its H and S without an uncertainty, and says they are less accurate than the
free energy at 37 C, since their errors cancel there. So the numbers below are written exactly:
they define the model, as the coefficients of a formula do, and no bound is made up for them.
Whether the model fits nature is asked only of measured melting temperatures, through
`melts_within`, and those claims rest on the measurements.

The model holds for two strands that match base for base, with no other salt. It knows nothing
of a mismatch, a strand that folds on itself, or magnesium.
"""

use("sources")

# The gas constant R, and the count of hydrogen bonds between paired bases.
_R = use("constants").gas_constant
_nucleic_acids = use("nucleic_acids")

# The two papers that the numbers below come from, as each measurement names
# them.
_SANTALUCIA = "SantaLucia 1998, PNAS 95:1460, Table 2, 1 M NaCl"
# Bommarito, Peyret, and SantaLucia 2000, NAR 28:1929, Table 1, 1 M NaCl, 0.1 mM

# The standard concentration, 1 mol/L, which makes the C of R ln C a bare
# number; and the salt the parameters hold in.
one_molar = quantity("1 mol/L")

# The enthalpy (kcal/mol) and entropy (cal/K/mol) of each two pairs in a row, read along the
# first strand: "CA" is C then A on it, facing G then T on the other.
_STACKS = {
    "AA": ("-7.9", "-22.2"),
    "AT": ("-7.2", "-20.4"),
    "TA": ("-7.2", "-21.3"),
    "CA": ("-8.5", "-22.7"),
    "GT": ("-8.4", "-22.4"),
    "CT": ("-7.8", "-21.0"),
    "GA": ("-8.2", "-22.2"),
    "CG": ("-10.6", "-27.2"),
    "GC": ("-9.8", "-24.4"),
    "GG": ("-8.0", "-19.9"),
}

# From the same table: the cost of starting a double strand at a G-C pair or at
# an A-T pair, once for each end, and the entropy lost by a strand that pairs
# with itself, whose two halves are alike.
_START_AT_GC = ("0.1", "-2.8")
_START_AT_AT = ("2.3", "4.1")
_SYMMETRY = ("0", "-1.4")


def _energy(pair):
    """An (enthalpy, entropy) pair of the table, as quantities.

    The enthalpy is in kcal/mol and the entropy in cal/K/mol.
    """
    enthalpy, entropy = pair
    return quantity(f"{enthalpy} kcal/mol"), quantity(f"{entropy} cal/K/mol")


def _stack(two):
    """A stack read along either strand: AA/TT is also TT/AA read from the other end."""
    # The table lists each stack once, under one of its two readings.
    if two in _STACKS:
        return _energy(_STACKS[two])
    return _energy(_STACKS[str(dna(two).reverse_complement())])


def _dna(strand):
    """The strand, if it is DNA; RNA pairs with other energies, which are not these."""
    if not isinstance(strand, Sequence) or strand.kind != "DNA":
        raise ChemError(
            f"these parameters were measured for DNA, so the strand is written dna(...), not "
            f"{strand!r}"
        )
    return strand


def pairs_with_itself(strand):
    """Whether a strand is its own partner, as GCATGC is."""
    strand = _dna(strand)
    return strand == strand.reverse_complement()


def enthalpy_and_entropy(strand):
    """The H and S of a strand winding with its partner, summed over its nearest neighbours."""
    letters = str(_dna(strand))
    if len(letters) < 2:
        raise ChemError("a double strand needs at least two pairs to stack")
    enthalpy, entropy = quantity("0 kcal/mol"), quantity("0 cal/K/mol")

    # Each two bases in a row stack on each other: n pairs make n - 1 stacks.
    for i in range(len(letters) - 1):
        h, s = _stack(letters[i : i + 2])
        enthalpy, entropy = enthalpy + h, entropy + s

    # Each end costs a start, which depends on whether its pair is G-C or A-T.
    for end in (letters[0], letters[-1]):
        h, s = _energy(_START_AT_GC if end in "GC" else _START_AT_AT)
        enthalpy, entropy = enthalpy + h, entropy + s
    if pairs_with_itself(strand):
        entropy = entropy + _energy(_SYMMETRY)[1]
    return enthalpy, entropy


def melting_temperature(strand, total):
    """Where half of the strands are apart, for `total` strands in all, of one or two kinds.

    A strand that pairs with itself uses the whole of `total`; two strands in equal amounts use a
    quarter of it, as the paper says.
    """
    enthalpy, entropy = enthalpy_and_entropy(strand)

    divisor = 1 if pairs_with_itself(strand) else 4
    return _melting_point(enthalpy, entropy, total, divisor)


def _melting_denominator(entropy, total, divisor):
    """The entropy plus the concentration correction for the chosen pairing."""
    return entropy + _R * log(total / one_molar / divisor)


def _melting_point(enthalpy, entropy, total, divisor):
    """Evaluate the nearest-neighbour formula from the model's summed energies."""
    # On the positive-temperature branch the denominator is negative. Writing its
    # positive magnitude lets the proof establish the sign of the reciprocal directly.
    return -enthalpy / -_melting_denominator(entropy, total, divisor)


def _in_molar_salt(strand, total, salt, measured_melting, gap):
    """The salt is 1 M NaCl, for which the parameters were measured."""
    return salt == one_molar


_FITTED_DATA = (
    "the melting of 108 oligonucleotide duplexes in 1 M NaCl, fitted as the unified "
    "nearest-neighbour parameters of SantaLucia 1998, PNAS 95:1460, "
    "doi:10.1073/pnas.95.4.1460, Table 2"
)


@law(when=_in_molar_salt, fitted_on=_FITTED_DATA)
def melts_within(strand, total, salt, measured_melting, gap):
    """The model puts the melting temperature within `gap` of the measured one.

    The paper gives no error for Tm at 1 M, so each case says how close it comes, and the gap is
    the finding, not a margin chosen to pass.
    """
    return abs(melting_temperature(strand, total) - measured_melting) < gap


# The concentration of strands at which the table gives each Tm, 0.1 mM, and one
# kelvin, the gap that the theorems ask for.
_tenth_millimolar = quantity("0.0001 mol/L")
_kelvin = quantity("1 K")


def _measured(celsius):
    """A melting temperature that the table gives to a tenth of a degree, in kelvin."""
    # (5) in the last place is +- 0.05 K: half of the tenth of a degree the
    # table rounds to.
    return measured(f"{celsius}(5) K", "bommarito-peyret-santalucia-2000")


# Tm in the table, as Celsius plus 273.15.
_new = {"TTAGCTAA": _measured("308.65"), "ACAGCTGT": _measured("324.95")}
_older = {
    "TGAGCTCA": _measured("323.55"),
    "CGATATCG": _measured("317.25"),
    "GTAGCTAC": _measured("318.75"),
}


@theorem
def within_a_kelvin_of_both_duplexes_measured_after_the_fit():
    """TTAGCTAA and ACAGCTGT, first measured in 2000, melt within 1 K of it: 0.6 and 0.1 K off."""
    return all(
        melts_within(dna(text), _tenth_millimolar, one_molar, tm, _kelvin)
        for text, tm in _new.items()
    )


@theorem
def within_a_kelvin_of_two_older_ones_and_not_of_the_third():
    """TGAGCTCA and CGATATCG melt within 1 K of it; GTAGCTAC melts 3.8 K above it.

    For GTAGCTAC the measured enthalpy is -51.6 kcal/mol and the model's is -56.4, so the model is
    wrong for this duplex by more than the measurement allows. Nature disagrees, and this says so.
    """
    # GTAGCTAC misses by more than 3 K, but by less than 4 K.
    gtagctac = dna("GTAGCTAC")
    return (
        melts_within(dna("TGAGCTCA"), _tenth_millimolar, one_molar, _older["TGAGCTCA"], _kelvin)
        and melts_within(dna("CGATATCG"), _tenth_millimolar, one_molar, _older["CGATATCG"], _kelvin)
        and not melts_within(
            gtagctac, _tenth_millimolar, one_molar, _older["GTAGCTAC"], 3 * _kelvin
        )
        and melts_within(gtagctac, _tenth_millimolar, one_molar, _older["GTAGCTAC"], 4 * _kelvin)
    )


@theorem
def these_duplexes_pair_with_themselves():
    """Each of the five is its own partner, so the whole concentration counts."""
    return all(pairs_with_itself(dna(text)) for text in [*_new, *_older])


@theorem
def more_strands_melt_higher():
    """For a fixed duplex with negative enthalpy, melting temperature strictly rises.

    Both total concentrations are positive, and the melting denominator at the larger
    concentration is negative, so both temperatures lie on the positive-temperature branch.
    The proof covers both self-pairing and two distinct strands in equal amounts.
    """
    enthalpy = unknown("H", "kcal/mol", role="parameter", description="duplex enthalpy")
    margin = unknown(
        "margin", "cal/K/mol", role="parameter", description="negative of the higher denominator"
    )
    low = unknown("low", "mol/L", role="parameter", description="lower total concentration")
    high = unknown("high", "mol/L", role="parameter", description="higher total concentration")
    zero_entropy = quantity("0 cal/K/mol")
    with given(
        enthalpy < quantity("0 kcal/mol"),
        margin > zero_entropy,
        low > quantity("0 mol/L"),
        high > low,
    ):
        for divisor in (1, 4):
            # At the higher concentration, choose any negative denominator by setting
            # entropy so that the concentration correction leaves exactly -margin.
            entropy = -margin - _melting_denominator(zero_entropy, high, divisor)
            low_den = _melting_denominator(entropy, low, divisor)
            high_den = _melting_denominator(entropy, high, divisor)
            if not show(
                _melting_point(enthalpy, entropy, high, divisor)
                > _melting_point(enthalpy, entropy, low, divisor),
                using=[high_den > low_den, low_den < zero_entropy],
            ):
                return False
    return True


@theorem
def g_c_pairs_hold_a_strand_together_longer():
    """GCGCGCGC melts above ATATATAT, as its three bonds a pair and stronger stacks would say."""
    return melting_temperature(dna("GCGCGCGC"), _tenth_millimolar) > melting_temperature(
        dna("ATATATAT"), _tenth_millimolar
    ) and _nucleic_acids.bonds_between(dna("GCGCGCGC")) > _nucleic_acids.bonds_between(
        dna("ATATATAT")
    )


@theorem
def other_salt_is_outside_the_model():
    """At 0.15 M, about the salt of blood, the parameters do not apply."""
    strand = dna("ACAGCTGT")

    # The same duplex in the same amount: only the salt differs.
    return melts_within.applies(
        strand, _tenth_millimolar, one_molar, _new["ACAGCTGT"], _kelvin
    ) and not melts_within.applies(
        strand, _tenth_millimolar, quantity("0.15 mol/L"), _new["ACAGCTGT"], _kelvin
    )
