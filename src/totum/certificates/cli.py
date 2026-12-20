"""The command of the checker: `python -m certificates proofs.json` prints what each theorem says.

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

import sys
from collections.abc import Sequence

from .files import check_file


def main(arguments: Sequence[str] | None = None) -> int:
    """Check files of proofs, say what each theorem shows, and return 1 if anything is wrong."""
    failed = False
    for name in sys.argv[1:] if arguments is None else arguments:
        checked = check_file(name)
        for problem in checked.problems:
            print(f"{name}: error: {problem}", file=sys.stderr)
        if not checked.problems:
            resting = f", {len(checked.resting)} resting on what is open" * bool(checked.resting)
            print(f"{name}: ok ({len(checked.theorems)} theorems{resting})")
            for theorem, shown in checked.theorems:
                print(f"\n{theorem}")
                print("\n\n".join("\n".join(f"  {line}" for line in lines) for lines in shown))
            for theorem, shown, opened in checked.resting:
                print(f"\n{theorem}, if what is open holds")
                print("\n\n".join("\n".join(f"  {line}" for line in lines) for lines in shown))
                for stating, why, lines in opened:
                    print(f"  open, in {stating or 'no theorem'}: {why}")
                    print("\n".join(f"    {line}" for line in lines))
            for law, lines in checked.law_words:
                print(f"\nlaw {law}")
                print("\n".join(f"  {line}" for line in lines))
        failed |= bool(checked.problems)
    return int(failed)
