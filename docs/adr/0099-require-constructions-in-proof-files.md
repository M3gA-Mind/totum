# ADR 99. Require constructions in proof files

A proof file must carry one construction for each recorded comparison. In format 1 a writer could
omit the construction, and deleting it left the same claim and proof checkable. In format 2 the
reader refuses that omission and regenerating from the program is the way to update an old file.

The arithmetic trace is an ordered list of operations. Exact replay can check each result without
running a program or searching for proofs. A wave record carries a split of its angle, which the
checker verifies before applying the addition law. Supplying the split keeps the reader from having
to choose a representation or search its list of wave atoms.

A normalized polynomial marks a boundary where the rule accepts an already built value. Refusing
all such boundaries would also refuse proofs over partial or specialized rules whose formulas only
have a normalized representation. The file checker establishes the written claim from its checked
steps. The program and writer supply its connection to the intended Python statement. A hash or
second copy inside the same file cannot establish that connection independently.

See [the formats and their limits](../specs/certificates.md#arithmetic-construction-records).
