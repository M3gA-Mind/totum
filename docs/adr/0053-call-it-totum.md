# 53. Call it Totum

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

The language began as Chemlean, a name for chemistry checked the way Lean checks proofs. It has
grown past both halves. The library now runs from quarks to the expansion of the universe, and on
into the chemistry of life ([ADR 51](0051-describe-the-chemistry-of-life.md)). Proofs are found and
checked by its own prover, in Python, not by Lean.

The repository was renamed twice on GitHub: first to `litmas`, and then to `totum`. The site
followed the first rename, the package and the command did not follow either. So the
package was called `chemlean` while the site was at `/litmas/` and the repository was `totum`. On
GitHub Pages the site lives under the name of the repository, so the pages built for `/litmas/`
loaded without their scripts on `/totum/`.

## Decision

- **Everything is called Totum.** The Python package is `totum`, so programs start with
  `from totum import *`. The command is `totum`, and the project on PyPI is `totum`. The site is at
  `https://tinyhumansai.github.io/totum/`, and the repository is `tinyhumansai/totum`.
- **Programs still end in `.chem.py`, and errors are still `ChemError`.** These are words of the
  language, not its name. Changing them would break every program for no gain in meaning. They
  can be decided on their own.
  [ADR 54](0054-programs-end-in-totum-py.md) later changed the suffix to `.totum.py`.
- **`chemlean` stays on PyPI at 0.2.0, the last version under that name.** A version can never be
  replaced on PyPI, so it is left as it is. New versions are published only as `totum`.

## Consequences

- A program written for Chemlean runs on Totum after one change: `from chemlean import *` becomes
  `from totum import *`. Nothing else in the language changed.
- PyPI trusts the release workflow per project. Before the first release of `totum`, someone with
  rights on PyPI must add a trusted publisher for the project `totum`: the repository
  `tinyhumansai/totum`, the workflow `release.yml`, and the environment `pypi`.
- Links to `github.com/tinyhumansai/chemlean` and `github.com/tinyhumansai/litmas` still work,
  because GitHub redirects a renamed repository. Links to the old addresses of the site do not.
