"""Run the checker on proof files: `python -m certificates proofs.json` or `python -m totum.certificates`."""

from .cli import main

raise SystemExit(main())
