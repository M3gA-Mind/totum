"""Check proof files: `python -m certificates proofs.json`, or `python -I -S certificates proofs.json`.

The second form runs the folder itself, which Python does when it holds this file. It has no
package around it then, so the folder's parent is put on the path and the folder is imported by
its own name, which is how a copy of it anywhere runs without Totum.
"""

import sys
from importlib import import_module
from pathlib import Path

if __package__:
    from .cli import main
else:
    folder = Path(__file__).resolve().parent
    sys.path.insert(0, str(folder.parent))
    main = import_module(f"{folder.name}.cli").main

raise SystemExit(main())
