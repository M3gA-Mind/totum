---
description: Why each law of the biochemistry layer of the library has no narrower range.
---
# Laws with no narrower range: biochemistry

These laws declare with `@law(always=...)` why their claim holds throughout the model they describe. The reason is explanatory, not a proof. See [Laws with no narrower range](../laws.md#laws-with-no-narrower-range).

- `runs_downhill` (`bioenergetics`): The second law at constant temperature and pressure: a reaction goes forwards only if its Gibbs energy falls, whatever its rate or its enzymes.
- `each_step_balances` (`pathways`): Atoms and charge are conserved in every chemical step, so a pathway of balanced steps adds up to a balanced reaction.
