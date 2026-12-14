## Summary

<!-- What changed and why? Keep it to a few sentences. -->

## Related issue

<!-- Closes #123, or "None". -->

## API or behavior changes

<!-- Note public API or behavior changes, and whether they are breaking. Write "None" if there are none. -->

## Validation

Commands actually run, with their outcome:

- [ ] `uv run ruff format --check .`
- [ ] `uv run ruff check .`
- [ ] `uv run mypy`
- [ ] `uv run pytest --cov=totum`
- [ ] `uv run totum --no-sorry --proofs proofs.json src/lib examples`

## Tests

<!-- What tests were added or updated? Note any deliberately untested edge case and why. -->

## Documentation

<!-- Link updated docs, or explain why documentation was not needed. -->

## Checklist

- [ ] The change is focused on one logical change
- [ ] No skipped tests, new ignores, or relaxed lints
- [ ] No secrets, tokens, or `.env` contents in the diff or the description
