"""The rule `tells`: one method that tells how every exact start of a motion ends.

For each answer a method gives, this makes the statement that a `joined` would show, and asks for
the ends to be told apart by the method.

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

from .atoms import Atom, _atoms_in
from .core import _KINDS, _OPPOSITE, Claim, Json, Polynomial, _ask, _only
from .formulas import _reachable, _unknowns, _unknowns_and_wholes, _vanishes
from .points import _premise_formulas
from .polynomials import _add, _ask_unknowns, _atom, _polynomial
from .rules_motion import _check_joined
from .statement_reader import _PARTS
from .statements import Ending, Statement
from .steps import Key, Placed, Run, _formula_key, _same_atom
from .witnesses import _allow, _shows

_OTHER_WAY = {"==": "!=", "!=": "==", **_OPPOSITE}


def _not(claim: Claim) -> Claim:
    """What is true of numbers exactly where a claim is not."""
    kind, of = claim
    return _OTHER_WAY[kind], of if kind in ("==", "!=") else _add({}, of, -1)


@dataclass
class _Method:
    """A method as it is gone through: what it keeps in mind, and what is known at each step."""

    s: Statement
    before: Sequence[Statement]
    known: set[int]
    """The exact numbers of the start, and those that the method keeps."""
    keeps: list[Claim]
    starts: dict[int, Polynomial]
    count: tuple[Polynomial, Polynomial] | None = None
    """What counts down with each step, and by how much at least."""

    def about(self, steps: Json, facts: Sequence[Claim]) -> Run:
        """A proof about exact numbers. No motion is at hand, so it gives nothing a value."""
        run = Run(self.s.atoms, self.before)
        run.premises = self.s.everywhere
        run.go(steps)
        _allow(run, facts)
        self.s.bounds |= run.bounds
        return run

    def computes(self, names: set[int], *formulas: Polynomial) -> None:
        """Only what adds, subtracts, multiplies, and divides these numbers can be worked out.

        A whole number of the start is one of them: it is a fraction, and it never changes.
        """
        for atom in _reachable(self.s.atoms, *formulas):
            kind = self.s.atoms[atom].kind
            _ask(
                kind == "inverse" or (kind in ("unknown", "whole") and atom in names),
                "a method works only with sums, products, and divisions of the numbers that it has",
            )

    def have_values(self, steps: Json, facts: Sequence[Claim], *formulas: Polynomial) -> None:
        """Everything in these formulas has a value."""
        run = self.about(steps, facts)
        _ask(all(_atoms_in(one) <= run.exist for one in formulas), "a method divides by zero")

    def put_in(
        self, proof: Json, facts: Sequence[Claim], to: Mapping[int, Polynomial], of: Polynomial
    ) -> tuple[Run, Polynomial, set[int]]:
        """A proof, with a formula in which each number in `to` is what it says there.

        It gives the proof, the formula after that, and the atoms that have to have a value too.
        """
        _only(proof, ("into", "steps"), "a proof has a field that is not read")
        run = self.about(proof["steps"], facts)
        placed = Placed(run, self.s, proof["into"])
        for atom in _unknowns_and_wholes(self.s.atoms, of):
            _ask(placed.by[atom] == to.get(atom, _atom(atom)), "a step is another one")
        return run, placed.put(of), {atom for one in to.values() for atom in _atoms_in(one)}

    def keeps_all(self, proofs: Json, facts: Sequence[Claim], to: Mapping[int, Polynomial]) -> None:
        """Each claim in `keeps` is true once each number in `to` is what it says there."""
        _ask(len(proofs) == len(self.keeps), "each claim that is kept needs a proof")
        for (kind, of), proof in zip(self.keeps, proofs, strict=True):
            run, after, needed = self.put_in(proof, facts, to, of)
            _shows(run, kind, after, needed)

    def go(self, node: Json, path: list[Claim]) -> None:
        """One place in the method, and all that can follow. `path` is what was answered so far."""
        facts = [*self.s.given, *self.keeps, *path]
        _ask(isinstance(node, dict), "a step of a method is not written as its fields")
        if "ask" in node:
            _only(node, ("ask", "value", "yes", "no"), "a question has a field that is not read")
            kind, of = node["ask"]
            _ask(kind in _KINDS, "a claim is of no known kind")
            claim = (kind, _polynomial(of, len(self.s.atoms)))
            self.computes(self.known, claim[1])
            self.have_values(node["value"], facts, claim[1])
            self.go(node["yes"], [*path, claim])
            self.go(node["no"], [*path, _not(claim)])
        elif "go_on" in node:
            self._go_on(node, facts)
        elif "statement" in node:
            self._go_by(node, facts)
        else:
            self._say(node, facts)

    def _go_on(self, node: Json, facts: list[Claim]) -> None:
        """The method changes what it keeps in mind, and begins again at the top."""
        fields = ("go_on", "value", "keeps", "count", "falls")
        _only(node, fields, "a step of a method has a field that is not read")
        to = {atom: _polynomial(of, len(self.s.atoms)) for atom, of in node["go_on"]}
        _ask(len(to) == len(node["go_on"]), "a step changes a number twice")
        _ask(bool(to) and to.keys() <= self.starts.keys(), "a step changes what it may not")
        self.computes(self.known, *to.values())
        self.have_values(node["value"], facts, *to.values())
        self.keeps_all(node["keeps"], facts, to)
        _ask(self.count is not None, "nothing says that the method stops")
        assert self.count is not None
        count, least = self.count
        _shows(self.about(node["count"], facts), ">=", count, _atoms_in(count))
        run, after, needed = self.put_in(node["falls"], facts, to, count)
        _shows(run, ">=", _add(_add(count, after, -1), least, -1), needed | _atoms_in(count))

    def _go_by(self, node: Json, facts: list[Claim]) -> None:
        """The method goes by that of a statement before it, about the same motion and start.

        That one is a method for all exact numbers of which what it was given is true. So it is
        enough that this is true here. Each of its endings has to be one of those here, word for
        word, so what it answers is an answer here. Formulas are compared by the names in them, and
        a name is one unknown in each statement.
        """
        fields = ("statement", "into", "given", "bounds", "steps")
        _only(node, fields, "a step of a method has a field that is not read")
        s, number = self.s, node["statement"]
        _ask(type(number) is int and 0 <= number < len(self.before), "no such statement yet")
        other = self.before[number]
        _ask(other.rule == "tells", "only a method can go on for another")
        _ask(_moves_alike(other) == _moves_alike(s), "that method is for another motion")
        here = [_ending_key(s.atoms, ending) for ending in s.endings]
        there = [_ending_key(other.atoms, ending) for ending in other.endings]
        _ask(all(one in here for one in there), "that method gives an answer that is not one here")
        run = self.about(node["steps"], facts)
        placed = Placed(run, other, node["into"])
        # The other method runs on these same numbers: its rates, start and endings are compared
        # by name. So each unknown of what it was given, of its bounds, and of what it takes for
        # true at every point, its points too, stands for itself here, and nothing is put in for
        # it. Else a premise there would be another one here: eps put in as 2 eps would make
        # `F(y)^2 <= eps^2` there out of `F(y)^2 <= 4 eps^2` here, and a claim shown for the
        # smaller pushes would be said of the larger. (In `joined`, what is put in is what the
        # link means, as the rates and claims there are put in by it too, and a premise put in by
        # it is a premise of the motion here.)
        premised = {point for premise in other.everywhere for point in premise.at}
        premised |= _unknowns(
            other.atoms, *(of for premise in other.everywhere for of in _premise_formulas(premise))
        )
        # A whole number of the start too: `Placed` would take any whole formula for it, and the
        # other method was shown for its own number, not for another one.
        given = _unknowns_and_wholes(other.atoms, *(of for _, of in other.given))
        for atom in given | other.bounds | premised:
            value = placed.by[atom]
            _ask(
                value is not None and _same_atom(run, other, atom, value),
                "an exact number of the start stands for another one",
            )
        placed.ask_for_premises(s.everywhere)
        placed.ask_for(other.given, node["given"])
        placed.ask_for_bounds(node["bounds"])

    def _say(
        self,
        node: Json,
        facts: list[Claim],
        word: str = "say",
        throughout: Sequence[Claim] = (),
        assumed: Sequence[Ending] = (),
    ) -> None:
        """The method stops with an answer, and what that says is shown of the motion.

        "goes" shows one of its ways so, with `word` "way", and with what holds at every moment and
        what it assumes of the motion, which a `joined` of its own may take (`_check_joined`).
        """
        _only(node, (word, "some", "value", "says"), "an answer has a field that is not read")
        s, which = self.s, node[word]
        _ask(type(which) is int and 0 <= which < len(s.endings), "there is no such ending")
        ending = s.endings[which]
        chosen = {atom: _polynomial(of, len(s.atoms)) for atom, of, _ in node["some"]}
        _ask(len(chosen) == len(node["some"]), "a number of an ending is chosen twice")
        _ask(chosen.keys() == ending.some, "an ending needs a number that is not chosen")
        _ask(
            _unknowns(s.atoms, *chosen.values()) <= self.known,
            "a number of an ending is chosen from what is not known by then",
        )
        # That each is the number that was chosen for it, as the proofs below write it: it less that
        # number, perhaps as one fraction. Where both have a value they are the same formula.
        named = [("==", _polynomial(less, len(s.atoms))) for _, _, less in node["some"]]
        for (atom, of), (_, less) in zip(chosen.items(), named, strict=True):
            gap = _add(less, _add(_atom(atom), of, -1), -1)
            _ask(_vanishes(s.atoms, gap), "a number of an ending is another one in its proof")
        self.have_values(node["value"], facts, *chosen.values(), *(less for _, less in named))
        _ask(len(node["says"]) == len(ending.says), "each thing that an ending says needs a proof")
        for part, proof in zip(ending.says, node["says"], strict=True):
            _only(
                proof,
                ("at_once", "limits", "links", "proofs"),
                "a proof has a field that is not read",
            )
            for link in proof["links"]:
                _only(link, _PARTS["joined"][1], "a link has a field that is not read")
            _ask(type(proof["at_once"]) is bool, "a moment is neither the first nor a later one")
            fixed = self.known | ending.some | part.each
            limits = {atom: _polynomial(of, len(s.atoms)) for atom, of in proof["limits"]}
            _ask_unknowns(s.atoms, limits)
            _ask(len(limits) == len(proof["limits"]), "one unknown stands for two limits")
            # Nor is it a number of an assumption, which a link may put another formula in for.
            assumes = {n for one in assumed for n in one.some.union(*(p.each for p in one.says))}
            _ask(
                not limits.keys() & (fixed | s.rates.keys() | assumes), "a limit is not any number"
            )
            _ask(all(s.atoms[n].above is None for n in limits), "a limit has a bound")
            one = Statement(
                "joined",
                s.atoms,
                given=[*facts, *named],
                always=part.always,
                start=s.start,
                throughout=list(throughout),
                goal=part.goal,
                rates=s.rates,
                fixed=fixed | limits.keys(),
                at_once=proof["at_once"],
                limits=limits,
                assumed=list(assumed),
                everywhere=s.everywhere,
                examples=s.examples,
            )
            _check_joined(one, proof, self.before)
            s.bounds |= one.bounds


def _claim_keys(atoms: Sequence[Atom], claims: Iterable[Claim]) -> list[Key]:
    """Claims in a form that says whether another statement has the same ones."""
    return [(kind, _formula_key(atoms, of)) for kind, of in claims]


def _moves_alike(s: Statement) -> tuple[dict[str, Key], set[Key]]:
    """How a motion goes and where it begins, by the names of its unknowns."""
    rates = {s.atoms[atom].name: _formula_key(s.atoms, rate) for atom, rate in s.rates.items()}
    return rates, set(_claim_keys(s.atoms, s.start))


def _ending_key(atoms: Sequence[Atom], ending: Ending) -> Key:
    """What an ending says, and what it is called."""

    def names(found: Iterable[int]) -> Key:
        return tuple(sorted(atoms[atom].name for atom in found))

    says = [
        (names(part.each), *([tuple(_claim_keys(atoms, one)) for one in (part.goal, part.always)]))
        for part in ending.says
    ]
    return ending.name, names(ending.some), tuple(says)


def _check_tells(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """One method that stops for each start, and gives an ending that is then true.

    **What a method is.** It keeps some numbers in mind, which `starts` makes from the exact numbers
    of the start. Then it goes down a tree. At `ask` it asks whether a comparison is true, and takes
    one of two ways. At `go_on` it makes new numbers of those that it has, all at once, and begins
    again at the top. At `statement` it does what the method of a statement before it does, and
    gives what that one gives. At `say` it stops and gives an ending. All that it works out is a
    sum, a product, or a division of numbers that it has. So if it begins with fractions it has only
    fractions, and each of its steps can be carried out exactly. Fractions and these steps are
    enough for any computation, so "there is a method" says that a program can do it.

    **What is asked here.**

    1. `starts` has a value wherever `given` is true, and then so does each formula of the tree that
       the method gets to. So no step divides by zero.
    2. `keeps` is true of the first numbers, and of the numbers after each `go_on`, if it was true
       before. This is proof by induction, so it is true whenever the method is at the top.
    3. At each `go_on` the first formula of `count` is at least zero, and the step makes it less by
       the second one at least. That one is made of the exact numbers of the start alone, so it does
       not change, and it is above zero.
    4. At each `say`, `given`, `keeps`, and all that was answered on the way are true of the numbers
       that the method has by then. With that, all that the ending says is shown of the motion, as
       `_check_joined` asks for any theorem about it.
    5. At each `statement`, what that one was given follows from what is known of the numbers of the
       start by then. It is for the same motion from the same start, and gives no other answers.

    **Why that is enough.** Take fractions of which `given` is true. By 1 and 2 the method never has
    to stop for want of a value. By 3 it takes no more steps than `count` at first, divided by how
    much it falls, and one more. So it gets to a `say`, or to another method, which stops and is
    right. At a `say` the numbers that it has are numbers like any others, so 4 holds for them.
    That says it of every motion from the start, so also of this one. And what the ending chooses
    for `some` is made of numbers that are there before any in `each` is chosen, as nothing that is
    taken for true in 4 is about one in `each`.

    A proof about the numbers is made without a motion. The method has to stop also for a start at
    which a rate has no value, and where nothing moves then.
    """
    method, n = data["method"], len(s.atoms)
    fields = ("starts", "value", "keeps", "first", "count", "sure", "tree")
    _ask(isinstance(method, dict), "there is no method")
    _only(method, fields, "a method has a field that is not read")
    starts = {atom: _polynomial(of, n) for atom, of in method["starts"]}
    _ask_unknowns(s.atoms, starts)
    _ask(len(starts) == len(method["starts"]), "a method keeps one number twice")
    spoken = s.rates.keys() | s.fixed
    for ending in s.endings:
        spoken |= ending.some.union(*(part.each for part in ending.says))
    _ask(not starts.keys() & spoken, "a method keeps a number that stands for another")
    _ask(all(s.atoms[atom].above is None for atom in starts), "what a method keeps has a bound")
    known = s.fixed | starts.keys()
    keeps = [(kind, _polynomial(of, n)) for kind, of in method["keeps"]]
    _ask(all(kind in _KINDS for kind, _ in keeps), "a claim is of no known kind")
    _ask(_unknowns(s.atoms, *(of for _, of in keeps)) <= known, "a method keeps what it has not")
    one = _Method(s, before, known, keeps, starts)
    one.computes(s.fixed, *starts.values())
    one.have_values(method["value"], s.given, *starts.values())
    one.keeps_all(method["first"], s.given, starts)
    if method["count"] is not None:
        count, least = (_polynomial(of, n) for of in method["count"])
        _ask(_unknowns(s.atoms, count) <= known, "a count is made of what the method has not")
        _ask(_unknowns(s.atoms, least) <= s.fixed, "how much a count falls has to be fixed")
        _shows(one.about(method["sure"], s.given), ">", least)
        one.count = count, least
    else:
        _ask(not method["sure"], "a proof is about nothing")
    one.go(method["tree"], [])
    _ask(s.bounds <= s.fixed, "a bound is used of what is not fixed")
