"""The rule `gene_reaction`: translation of a gene, and the Boolean rule of a reaction.

Replays the translation of a gene to its protein and the rule of the reaction, using the cited
assignments as premises. It reads no library and no database.

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

import re
from collections.abc import Sequence

from .core import Json, _ask
from .names import _quoted
from .statements import Statement

_CODONS = tuple(a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG")
"""The 64 codons in the order of the NCBI tables of genetic codes: TTT, TTC, TTA, ..., GGG."""


def _check_gene_reaction(data: object) -> tuple[list[str], list[str]]:
    """Replay translation and a Boolean rule using the cited assignments as premises.

    The words name every premise: the code, letter by letter, its start codons, each coding
    sequence and protein, the organism, the reaction, and each citation."""
    fields = {"reaction", "organism", "code", "starts", "genes", "rule", "enabled"}
    _ask(isinstance(data, dict) and set(data) == fields, "write all gene reaction fields")
    assert isinstance(data, dict)
    reaction = _quoted(data["reaction"], "reaction")
    organism = _quoted(data["organism"], "organism")
    amino = set("ACDEFGHIKLMNPQRSTVWY")
    code, starts = data["code"], data["starts"]
    _ask(
        isinstance(code, dict)
        and set(code) == set(_CODONS)
        and all(isinstance(letter, str) and letter in amino | {"*"} for letter in code.values()),
        "give one amino acid or stop for each DNA codon",
    )
    _ask(
        isinstance(starts, list)
        and bool(starts)
        and len(set(starts)) == len(starts)
        and all(isinstance(c, str) and c in code and code[c] != "*" for c in starts),
        "give the start codons of the code, each once",
    )
    genes, rule, enabled = data["genes"], data["rule"], data["enabled"]
    _ask(isinstance(genes, dict), "give the named genes and their cited proteins")
    _ask(
        isinstance(rule, list)
        and bool(rule)
        and all(
            isinstance(part, list)
            and bool(part)
            and all(isinstance(gene, str) and gene.strip() and gene in genes for gene in part)
            for part in rule
        ),
        "give nonempty alternatives of genes with a cited function",
    )
    _ask(
        set(genes) == {gene for part in rule for gene in part}, "give exactly the genes in the rule"
    )
    letters = "".join(code[codon] for codon in _CODONS)
    cited, present = [], set()
    steps = [
        f"given: the genetic code {letters}, one letter per codon from TTT to GGG in NCBI order "
        f"(bases T, C, A, G), with start codons {', '.join(sorted(starts))}"
    ]
    for gene, entry in genes.items():
        name = _quoted(gene, "gene name")
        _ask(isinstance(entry, list) and len(entry) == 3, "give RNA or DNA, protein and citation")
        bases, chain, citation = entry
        _ask(isinstance(chain, str) and bool(chain) and set(chain) <= amino, "give a protein")
        source = _quoted(citation, "citation of each protein's function")
        cited.append(
            f"cited: {organism}, the {name} protein {chain} catalyses {reaction} ({source})"
        )
        if bases is None:
            steps.append(f"given: {name} is absent")
            continue
        _ask(
            isinstance(bases, str)
            and len(bases) >= 6
            and len(bases) % 3 == 0
            and (set(bases) <= set("ACGT") or set(bases) <= set("ACGU")),
            "each present gene needs a whole DNA or RNA coding sequence",
        )
        triplets = re.findall("...", bases.replace("U", "T"))
        translated = [code[codon] for codon in triplets]
        _ask(
            triplets[0] in starts and translated[-1] == "*" and "*" not in translated[:-1],
            "each coding sequence needs a start and only a final stop",
        )
        _ask("M" + "".join(translated[1:-1]) == chain, "translation differs from the cited protein")
        present.add(gene)
        steps.append(
            f"exact translation: the {name} coding sequence {bases} spells its cited protein"
        )
    _ask(
        type(enabled) is bool and enabled == any(present.issuperset(part) for part in rule),
        "the Boolean gene rule gives a different result",
    )
    formula = " or ".join("(" + " and ".join(map(repr, part)) + ")" for part in rule)
    steps.append(f"given: the reaction uses the gene rule {formula}")
    status = "enabled" if enabled else "disabled"
    steps.append(f"exact Boolean rule: {formula} makes {reaction} {status} in the model")
    return cited, steps


def _check_gene_reaction_statement(s: Statement, data: Json, _before: Sequence[Statement]) -> None:
    """Check a translation and gene rule without consulting the library or a database."""
    _ask(
        not any((s.atoms, s.given, s.start, s.throughout, s.goal, s.always, s.rates, s.fixed)),
        "a gene reaction claim uses its explicit data alone",
    )
    cited, steps = _check_gene_reaction(data["gene_reaction"])
    s.explicit_words = [*cited, *steps]
