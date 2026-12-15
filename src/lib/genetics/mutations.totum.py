"""What a change of one base in a gene does to the protein it spells.

A change of one base changes one codon. By the genetic code, the codon may still stand for the
same amino acid (a synonymous change), for another one (missense), or for stop (nonsense), which
ends the protein early. This program works that out from the gene and the table alone, and writes
the result as geneticists do, in HGVS notation (https://hgvs-nomenclature.org): `c.20A>T` for base
20 of the coding sequence, A changed to T, and `p.Glu7Val` for amino acid 7, glutamate changed to
valine. Both count from the A of the first codon, ATG.

This is exact for what it says: the change of amino acid. It says nothing about what that does to
the protein or to a person. That is measured, for a few changes, in `variants`.
"""

# The table of codons, and the names of the amino acids they stand for.
_code = use("genetic_code")
_amino_acids = use("amino_acids")
_counting = use("counting")

# Purines (A, G) have two rings, and pyrimidines (C, T) have one.
_PURINES, _PYRIMIDINES = set("AG"), set("CT")


def changed(gene, place, base):
    """The gene with the base at `place` (counted from 1, as in c.20) changed to `base`."""
    if not isinstance(gene, Sequence) or gene.kind != "DNA":
        raise ChemError(f"a gene is changed as DNA, written dna(...), not {gene!r}")
    letters = str(gene)

    # A place is a whole number inside the gene; True and False are not places.
    if isinstance(place, bool) or not isinstance(place, int) or not 1 <= place <= len(letters):
        raise ChemError(f"place {place!r} is not one of the bases 1 to {len(letters)} of the gene")
    _base(base)

    # A change to the base already there is no change at all, so refuse it.
    if letters[place - 1] == base:
        raise ChemError(f"base {place} is already {base}, so nothing changes")
    return dna(letters[: place - 1] + base + letters[place:])


def _base(base):
    """Refuse anything but one base of DNA."""
    if not isinstance(base, str) or len(base) != 1 or base not in "ACGT":
        raise ChemError(f"a base of DNA is A, C, G, or T, not {base!r}")


def transition(before, after):
    """Whether a change keeps the kind of base: purine to purine, or pyrimidine to pyrimidine."""
    _base(before)
    _base(after)
    if before == after:
        raise ChemError(f"a change needs two different bases, not {before} and {after}")
    pair = {before, after}
    return pair <= _PURINES or pair <= _PYRIMIDINES


def codon_change(codon, place, base, number, table):
    """What changing base `place` (1 to 3) of a codon does to amino acid `number` of a protein.

    The kind is "synonymous", "missense", "nonsense", or "stop lost", and the name is HGVS's.
    """
    _counting.no_truth_values(number=number)
    # Read the codon before and after the change, and name both amino acids in
    # three letters.
    old = _code.amino_acid(codon, table)
    new = _code.amino_acid(changed(codon, place, base), table)
    before, after = _amino_acids.three_letters(old), _amino_acids.three_letters(new)
    if old == new:
        return "synonymous", f"p.{before}{number}="
    name = f"p.{before}{number}{after}"
    if new == "*":
        return "nonsense", name
    if old == "*":
        # HGVS writes a lost stop as an extension; where the protein now ends lies past the gene.
        return "stop lost", f"{name}extTer?"
    return "missense", name


def protein_change(gene, place, base, table):
    """What a change of one base, at `place` of the gene, does to the protein it spells.

    A change in the first codon is "start changed", written p.Met1? as HGVS writes it. The cell
    reads a gene's first codon as a start, not as an amino acid, and whether it still starts the
    protein at a changed codon, or at a later one, is not something the code can tell.
    """
    changed(gene, place, base)
    if place <= 3:
        return "start changed", "p.Met1?"

    # Bases 1 to 3 make codon 1, bases 4 to 6 codon 2, and so on.
    number = (place - 1) // 3 + 1
    codon = dna(_code.codons(gene)[number - 1])
    return codon_change(codon, (place - 1) % 3 + 1, base, number, table)


def _changes_at(position, table):
    """Every change of one base at one position of a codon for an amino acid, and its kind.

    Each codon is taken as one inside a gene, here the second, and not as its start.
    """
    kinds = []

    # Sense codons are those that stand for an amino acid rather than for stop.
    for codon in _code.sense_codons(table):
        for base in "ACGT":
            if base != codon[position]:
                kinds.append(codon_change(dna(codon), position + 1, base, 2, table)[0])
    return kinds


@theorem
def the_sickle_cell_change_makes_valine_of_glutamate():
    """HBB c.20A>T turns codon 7, GAG, into GTG: glutamate to valine, as ClinVar names it.

    ClinVar's record VCV000015333 (read on 2026-12-14) calls it NM_000518.5(HBB):c.20A>T
    (p.Glu7Val). Counted without the first methionine, which the cell cuts off, this is the Glu6Val
    of haemoglobin S.
    """
    gene = _code.haemoglobin_beta_gene
    return protein_change(gene, 20, "T", _code.standard) == ("missense", "p.Glu7Val")


@theorem
def a_change_in_codon_40_stops_the_beta_chain():
    """HBB c.118C>T turns codon 40, CAG, into TAG, a stop: ClinVar's p.Gln40Ter (VCV000015402)."""
    gene = _code.haemoglobin_beta_gene
    return protein_change(gene, 118, "T", _code.standard) == ("nonsense", "p.Gln40Ter")


@theorem
def a_change_at_the_third_base_of_a_codon_often_changes_nothing():
    """In the standard code, 126 of the 183 changes at the third base change no amino acid.

    Only 8 changes at the first base do, all in leucine and arginine, which have six codons, and
    none at the second. Each sense codon can change in 3 ways at each base, so 61 x 3 = 183.
    """
    # Count, at each of the three bases, the changes that leave the amino acid
    # as it was.
    first, second, third = (_changes_at(position, _code.standard) for position in range(3))
    return [kinds.count("synonymous") for kinds in (first, second, third)] == [8, 0, 126] and len(
        third
    ) == 183


@theorem
def a_change_in_codon_three_of_haemoglobin_can_change_nothing():
    """HBB c.9T>C turns CAT into CAC, which still stands for histidine."""
    gene = _code.haemoglobin_beta_gene
    return protein_change(gene, 9, "C", _code.standard) == ("synonymous", "p.His3=")


@theorem
def a_to_g_is_a_transition_and_a_to_t_is_not():
    """A and G are both purines, with two rings; T is a pyrimidine, with one."""
    return transition("A", "G") and transition("C", "T") and not transition("A", "T")
