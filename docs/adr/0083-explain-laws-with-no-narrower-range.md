# 80. Explain laws with no narrower range

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

Many library laws have no computed `when` predicate. A law may apply everywhere in its stated model, but a bare
`@law` does not record why no narrower range is needed. Replacing these declarations with made-up ranges would
misstate their scope.

## Decision

- A law with no narrower range may state a nonempty textual reason as `@law(always="...")`.
- A law cannot have both `when` and `always`; a computable range remains executable and continues to refuse cases
  outside it.
- The reason records why the author claims the law applies everywhere. It is not proof or evidence that the law is
  true.
- Bare `@law` remains accepted during migration of existing programs. It is not an option for disabling or
  weakening a computed range.

## Consequences

- Readers can distinguish laws with a stated universal scope from laws that have not yet been reviewed.
- The declaration alone cannot establish that the reason is scientifically sound; reviewers still check the model
  and the claim.
- The library migration and its complete range map can proceed by subject without inventing bounds.
