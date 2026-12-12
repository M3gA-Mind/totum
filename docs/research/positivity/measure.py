"""Count how many `using` entries of `show` can go, with the search as it is in this checkout.

    uv run python docs/research/positivity/measure.py FILE.chem.py [more files]

Each `show(claim, using=[...])` in the programs is run again with one entry left out at a time,
from the first to the last. An entry stays out if `show` still succeeds without it. Theorems
(`Usable`) are never left out. The programs are copies, in `threebody/`, of three files of the
three-body repository, and they are not edited. Output is one line per call, then totals.
"""

import json
import os
import sys
import time
from pathlib import Path

import chemlean
import chemlean.prover as prover
from chemlean.checker import check_file
from chemlean.errors import ChemError

original = prover.show
sites: dict[tuple[str, int], dict[str, object]] = {}


def _works(claim: object, using: list[object]) -> tuple[bool, float]:
    start = time.process_time()
    try:
        original(claim, using=using)
        return True, time.process_time() - start
    except ChemError:
        return False, time.process_time() - start


def measured(claim: object, using: object = ()) -> bool:
    """Run `show` as asked, and record what it needed."""
    frame = sys._getframe(1)
    key = (Path(frame.f_code.co_filename).name, frame.f_lineno)
    entries = list(using)  # type: ignore[call-overload]
    only = os.environ.get("ONLY")
    if key in sites or not entries or (only and f"{key[0]}:{key[1]}" not in only.split(",")):
        return original(claim, using=entries)
    works, full = _works(claim, entries)
    if not works:
        return original(claim, using=entries)
    kept = list(entries)
    for entry in list(entries):
        if isinstance(entry, prover.Usable | prover.Placed):
            continue
        trial = [e for e in kept if e is not entry]
        ok, _ = _works(claim, trial)
        if ok:
            kept = trial
    _, least = _works(claim, kept)
    sites[key] = {
        "file": key[0],
        "line": key[1],
        "entries": len(entries),
        "needed": len(kept),
        "full_seconds": round(full, 3),
        "least_seconds": round(least, 3),
        "kept": [str(e) for e in kept],
    }
    return original(claim, using=entries)


def main() -> None:
    """Run each file with the measuring `show`, and print the numbers."""
    prover.show = measured  # type: ignore[assignment]
    chemlean.show = measured  # type: ignore[assignment]
    for name in sys.argv[1:]:
        result = check_file(Path(name))
        print(name, "checked", file=sys.stderr, flush=True)
        del result
    for site in sorted(sites.values(), key=lambda s: (str(s["file"]), int(str(s["line"])))):
        print(json.dumps(site))
    total = sum(int(str(s["entries"])) for s in sites.values())
    needed = sum(int(str(s["needed"])) for s in sites.values())
    print(json.dumps({"calls": len(sites), "entries": total, "needed": needed}))


if __name__ == "__main__":
    main()
