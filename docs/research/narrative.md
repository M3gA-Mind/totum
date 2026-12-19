# Executable science: the thesis

- **Status:** Accepted as the project's framing
- **Date:** 2026-12-10

This page states what Totum is for, in the words of the person who put the idea
most sharply, and then says which parts of it Totum can actually carry.

## The data cemetery

Lee Cronin, a chemist at Glasgow, spent years building a machine that executes chemistry
and a language to drive it. On the Lex Fridman Podcast (episode 269, 11 March 2022, in the
chapter "Universal programming language for chemistry") he gave the reason a language is
needed at all:

> if you go to the literature and you find a molecule that could potentially cure cancer,
> and let's say the molecule that could potentially cure cancer takes you three years to
> repeat, and maybe a student finishes their PhD in the time, and they never get it back.
> [...] If they just download the code and can execute it, it turns — I would say the
> electronic laboratory notebook in chemistry is a data cemetery, because no one will ever
> reproduce it.

That is the problem. A result in a paper is prose about what somebody once did. It is not
a thing you can run, check, build on, or disagree with precisely. The fix he proposes is
not a better file format but a language, and he lists what a language buys:

> reliability, interoperability, collaboration, remove ambiguity, lower cost, increase
> safety, open up discovery, molecular customization, and publication of executable
> chemical code

Quotations are from a third-party transcript of the episode
([podcastshelf](https://podcastshelf.com/en/podcasts/lex-fridman/lee-cronin/transcript),
around 170:00–190:00; the same passages appear in a separate transcript at
[exa.ai](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)). Neither is an
official transcript, so treat the wording as close but not exact. The episode outline is on
[lexfridman.com](https://lexfridman.com/lee-cronin/). The literature behind the claims, and
what has been independently reproduced, is reviewed in
[`synthesis/`](synthesis/README.md) — not here.

## Find the abstraction first

The move worth copying is not the language. It is that he looked for the smallest
abstraction that covers the whole field before writing any syntax:

> I want to make a chemical Turing machine [...] Let's think of a magic robot that can make
> any molecule. [...] So to make any molecule, you have to do a reaction. So you have to put
> reagents together, do a reaction in a flask typically. Then after the reaction, you have to
> stop the reactions. You do what's called a workup. [...] then after you do the workup, you
> separate. [...] And then the final step is purification. So reaction, workup, separate,
> purify.

Four operations. He then took it to the chemists:

> And I went to all the chemists and said, "Look, chemistry isn't that hard. Reaction,
> workup, separation, purification. Do that in cycles forever for any molecule, all the
> chemistry. Done." And they said, "Chemistry is that hard."

Both sides of that exchange are right, and the tension is the whole design problem. The
abstraction is real and it is what makes a language possible. It is also not the chemistry,
and anyone who forgets the difference ships something that only works on the examples in
the paper. Totum's version of the chemists' objection is written into
[`docs/specs/world.md`](../specs/world.md): every theory gets a range, and using it outside
that range is an error rather than a wrong answer.

## Compile to whatever hardware is there

The other idea worth taking is that the program and the machine are separate, joined by a
compiler that fails honestly when the machine cannot do the job:

> because I give all the hardware IP address, you put it on a graph. And so the graph is
> equivalent to the processor firmware [...] So when you take your ChiDL and you go to run it
> on your computer, you can run it on any compatible hardware in any configuration. It says,
> "What does your graph look like?" As long as I can solve the problem on the graph with these
> unit operations and you have the resources available, it compiles.

Which he and Fridman immediately renamed "chempiles". The serious content is that the
compiler checks the program against the resources of a specific target before anything
physical happens. That is the same shape as Totum rejecting an unbalanced reaction before
it is used, and it is the shape every future backend should have.

He also claims the language is Turing complete and therefore "formally verifiable". The
first part is a statement about the language's control flow; the second does not follow from
it, and in fact Turing completeness makes verification harder, not easier. What makes a
property checkable is a restricted fragment with a clear semantics. [`synthesis/`](synthesis/README.md)
treats the claim properly, and [`formal-science/`](formal-science/README.md) covers what can
actually be proved and with what tools.

## What Totum takes, and what it does not

Totum is not a chemputer. It has no hardware, it makes nothing, and it will not run a
synthesis. It takes four things from this framing:

1. **Executable rather than prose.** A claim about the world is a program that a checker
   either accepts or rejects, with a `file:line: error:` to point at. This already works.
2. **One abstraction, found before the syntax.** For Totum the abstraction is not
   reaction-workup-separate-purify, which is about making matter. It is: *things that exist,
   quantities with units, laws with ranges, and claims that are checked.* That is what
   [`docs/specs/language.md`](../specs/language.md) describes, and it is why the library can
   reach from particles to the cosmos with one vocabulary.
3. **The compiler refuses instead of guessing.** Unbalanced reactions, mismatched units,
   comparisons that the error bounds do not settle, and laws used outside their range are all
   errors. This is the project's own rule, "reject, do not guess", and it is the honest version
   of "it compiles".
4. **Publishable, runnable artefacts.** Every law in `src/lib/` cites where its measured
   numbers came from and tests itself against them. The twelve experiments in
   `examples/experiments/` are the results, as programs.

And it declines two things. It does not claim that a checked program is a fact about nature:
Totum takes laws as given and tests cases against them, which is why
[`docs/adr/0003`](../adr/0003-describe-the-physical-world.md) says so plainly. And it does
not claim completeness. Theorems about unknowns can be checked from written certificates by an independent checker, while ordinary Python claims cover the cases they compute. The approach and its limits are recorded in [`docs/adr/0002`](../adr/0002-embed-the-language-in-python.md) records.

## Where this leads

The owner's goal is wider than the current library: molecules as real structures, organisms
described from their DNA, and disease understood as a mechanism you can follow. Those are
not one problem and probably not one language. The folders beside this page are the evidence
for deciding which parts are formalisable now, which are research, and which belong in the
map's "what nobody knows":

- [`molecules/`](molecules/README.md) — molecules as structures, not atom lists.
- [`synthesis/`](synthesis/README.md) — making matter: XDL, the chemputer, lab protocols.
- [`reaction-networks/`](reaction-networks/README.md) — chemistry as computation.
- [`quantum-chemistry/`](quantum-chemistry/README.md) — computing chemistry from electrons.
- [`physics/`](physics/README.md) — equations, units, and ranges of validity.
- [`quantum-computing/`](quantum-computing/README.md) — states, operators, and measurement.
- [`biology/`](biology/README.md) — sequence to cell to phenotype, and its limits.
- [`formal-science/`](formal-science/README.md) — proving it, in Lean and elsewhere.
- [`compilation/`](compilation/README.md) — staying fast while staying exact.
