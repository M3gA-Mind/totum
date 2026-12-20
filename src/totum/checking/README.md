# totum.checking

Running a program and saying what it shows. A `*.totum.py` program is ordinary Python. This
package executes it, gathers what each claim rests on, lets one program use another, and keeps
verdicts between runs.

A program runs with full privileges, so only check programs you trust.

## Modules

| Module | Purpose |
| --- | --- |
| `checker.py` | `check`, `check_file`, `run`, `Problem`, `Result`: runs a program, reports each false theorem or assertion, and starts its `@main`. |
| `evidence.py` | `Evidence`, `gather`, `note`, `keep_shown`, `leave_out`, `assume`, ...: what a claim rests on, collected while it is checked. |
| `library.py` | `use`, `check_once`, `forget`: build one program on another, including the library of laws in `src/lib/`. |
| `library_inputs.py` | `check_numbers`, `guard_arguments`, ...: refuse truth values for library arguments that do not take them. |
| `program_cache.py` | `ProgramCache`, `Verdict`, `read_verdict`, `write_verdict`: disk verdicts for opted-in, reproducible command checks. |

## Reading order

1. `evidence.py`: the vocabulary of what a claim relies on.
2. `library_inputs.py`, then `checker.py`: running a program.
3. `library.py`: programs that use programs.
4. `program_cache.py`: skipping a check whose sources did not change.

## How it relates to the rest

- `evidence.py` is imported by almost every module that proves something, because they call
  `keep_shown` and `note` to leave a trail. The proof writer (`totum.prover.witness`) turns what
  was kept into a book that `certificates.py` checks.
- `checker.py` imports `totum.language`, `totum.laws.reductions`, and `totum.search` to run laws,
  reductions, questions, and records.
- `cli.py` calls `check_file` and `ProgramCache`. Its options are in
  [`docs/specs/command.md`](../../../docs/specs/command.md).
- The tests run `use` on the library. Each library program is checked once per process, and the
  verdict caches are off in CI.
- Specs: [`sorry.md`](../../../docs/specs/sorry.md), [`law-standing.md`](../../../docs/specs/law-standing.md).
