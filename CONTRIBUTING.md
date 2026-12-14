# Contributing

[`AGENTS.md`](AGENTS.md) holds the full guidelines. This is the short version.

Install [uv](https://docs.astral.sh/uv/), then run the checks CI runs:

```sh
uv sync
uv run ruff format --check .
uv run ruff check .
uv run mypy
uv run pytest -n 4 --dist loadgroup --cov=totum
```

The tests check the whole library and run every example, as
`uv run totum --no-sorry --proofs proofs.json src/lib examples` would, so CI does not run that again.

1. Branch from `main`.
2. Add or update tests with every behavior change, including the failure paths.
3. Update the docs and examples in the same commit.
4. Open a pull request, ready for review, focused on one logical change.

Good issues include a minimal `.totum.py` program, what you expected, and what
happened. Report vulnerabilities through [SECURITY.md](SECURITY.md) instead.
