# Documentation

This directory holds documentation that does not belong in docstrings: the shape
of the system, the reasoning behind it, and the constraints a reader needs
before touching the code. API reference lives next to the code,
where it cannot drift.

## Layout

```text
docs/
├── README.md      # this index
├── learn.md       # a tour for newcomers, with programs to change and check
├── specs/         # behavior and architecture specifications
├── adr/           # architecture decision records, numbered and immutable
└── research/      # what everyone else tried, and what to learn from it
```

- **[`learn.md`](learn.md)** — the place to start. Every program in it is run by
  `tests/test_docs.py`; mark one that is meant to fail with ` ```python fails `.
- **[`specs/`](specs/README.md)** — one file per feature, module, or subsystem,
  describing its behavior, public surface, invariants, and acceptance criteria.
- **`adr/`** — a dated record per significant decision. Use
  [`adr/0001-record-architecture-decisions.md`](adr/0001-record-architecture-decisions.md)
  as the template. An accepted ADR is not edited; it is superseded by a later
  one.
- **[`research/`](research/README.md)** — a literature review of every language,
  notation, and formalism that has tried to make chemistry, physics, or biology
  executable, with what Chemlean should take from each. Its recommendations are
  proposals; only `specs/` says what the language does today.

The language itself is specified in [`specs/language.md`](specs/language.md), with the kinds of value in
[`specs/values.md`](specs/values.md) and the command in [`specs/command.md`](specs/command.md), and what its
library covers in [`specs/world.md`](specs/world.md), with the ranges it checks in
[`specs/ranges.md`](specs/ranges.md).

## Conventions

- Keep every Markdown file at 500 lines or fewer. When a topic outgrows that,
  split it into focused files and link them from the nearest `README.md`.
- Update documentation in the same commit as the behavior it describes.
- Prefer a concrete example over an abstract description.
- Link between documents rather than duplicating content; one fact lives in one
  place.
