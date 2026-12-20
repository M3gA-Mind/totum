# ADR 104. Words name every premise a rule replays

Someone who holds only a proof file trusts each theorem through the words that `certificates.check` returns.
Six rules write those words themselves from data in the file: `finite_spectrum`, `finite_states`,
`gene_reaction`, `linear_program`, `hopf`, and `network_production`. Three of them checked their data and then left it out of
their words. `network_production` named only the target, the nutrients and the medium. It did not name the
matrix, the reaction bounds or the exchange limits. `gene_reaction` said "the supplied genetic code" and
printed no code, no coding sequence and no protein. So one accepted file could say that reaction 1 carries
at most 1 mol/s and at most 0 mol/s in the same medium. A made-up code, under which every codon reads as
alanine, gave the same words as the real ADH1 gene. Gene names and citations were printed raw, so a name such
as `ADH1) or (ADH2` printed as a rule with two genes, and a line break in a citation added a line.

Each rule built its words freely, and nothing asked that they name what was checked.

## Decision

The words of a rule that writes its own words name every premise that it replays: each field that it reads,
apart from a witness that only shows how the claim holds. The checker lists these rules as `_EXPLICIT_WORDS`
and refuses a statement of another rule that writes words of its own.

- `network_production` prints the species, each reaction as its column of the matrix, and, for a bounded
  claim, the limits of each reaction and each exchange.
- `gene_reaction` prints the genetic code as 64 letters in the order of the NCBI tables, with its start
  codons, and each coding sequence and protein in full. It refuses a start codon that is listed twice.
- Free text is printed in quotes, as Python writes a string, by one helper, `_quoted`. Text that is not
  printable, such as a line break, a control character, or a mark that turns text right to left, is refused.

A test changes each premise of a valid certificate of each of these rules, one at a time, and fails if the
checker accepts the change with the same words. A second test writes certificates for several programs of
each rule and fails if two of them print the same words from different premises. A new rule in the list
needs programs in both tests.

This only adds to what is printed and to what is refused. A file that was accepted before is still accepted,
unless it has text that is not printable or a start codon listed twice. Its words are longer.

## Not chosen

- **A digest of the coding sequence and the protein.** It is shorter, but a reader cannot hold it against a
  database entry, and it is exact only in that collisions are not known. The ADH1 gene has 1,047 bases and
  its protein 348 letters. `finite_states` already prints up to 4,096 states.
- **Refusing every code but the standard one.** The library has the vertebrate mitochondrial code too, and
  such genes are real. Printing the 64 letters lets a reader compare them with NCBI table 1 or 2 at a glance,
  and keeps biological data out of `certificates.py`.
- **Escaping free text without refusing it.** `repr` would show a line break as `\n`, but a mark that turns
  text right to left can still make printed text read in another order. Names and citations need neither.

See [words that name every premise](../specs/certificates/format.md#words-that-name-every-premise).
