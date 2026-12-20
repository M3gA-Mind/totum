"""What a claim can reach outside itself, and whether it changed any of it while it ran.

A theorem may pick a formula by what is given in it: `max(0, -h)` is 0 where `h > 0` is given. The
formula carries no trace of that, and what is given ends with the theorem. So if the theorem puts
the formula where another claim can find it, that claim takes it without what is given. `Outside`
looks at what the program can reach once the claim has made such a choice, and again when the
claim ends. What changed between the two is how a formula could get out.

What is looked at: the names of the program, the cells and default arguments of the claim, what
the programs that it `use`s define, and all that can be reached from those through lists, tuples,
dicts, sets, the attributes of objects and classes, functions with their cells, defaults, and
attributes, and iterators and generators that were begun. An imported module is looked at for the
names that it holds only. Objects of Totum are not looked into, as Totum changes them while it
works, but for the functions of a program that they hold, such as the test of a law.

Each place is compared by what it holds: the same object, or, for a number or text, the same value.
Nothing is compared with `==`, which on unknowns would ask a question.

A cache of `functools` and a `cached_property` are no way out that a program means: they are
forgotten, so that the next claim works them out again. What is not seen is said in
[ADR 69](../../docs/adr/0069-choices-stay-in-their-claim.md).
"""

import functools
import io
from collections import deque
from collections.abc import Iterable, Sequence
from decimal import Decimal
from fractions import Fraction
from types import (
    CellType,
    CodeType,
    CoroutineType,
    FunctionType,
    GeneratorType,
    MethodType,
    ModuleType,
)
from typing import Any, cast

_PLAIN: frozenset[type] = frozenset({int, str, bytes, bool, type(None), Fraction, Decimal})
"""What never changes, and is compared by its value: 1000 is 1000 wherever it was made."""
_FIXED: frozenset[type] = frozenset(
    {float, complex, range, slice, CodeType, type(len), type(Ellipsis), type(NotImplemented)}
)
"""What never changes, and holds nothing that does."""
_CACHE = type(functools.cache(len))
_CONTAINERS = (dict, list, tuple, deque, set, frozenset, bytearray)
_PROGRAM = "__main__"
"""What each program is named in its own names, while it is checked."""

_Token = tuple[type, object]
_Place = tuple[str, object]
"""A place in an object: an attribute ".", a key "[]", an index "#", or anything else "~"."""
_Mark = tuple[tuple[_Place, _Token], ...]
"""What an object held: each place in it, with what was there."""
_Parts = list[tuple[object, str]]
"""What an object leads to, each with how the program reaches it."""


def _token(item: object) -> _Token:
    """How a place that holds `item` is compared: by value if it is plain, else by identity."""
    kind = type(item)
    return (kind, item) if kind in _PLAIN else (kind, id(item))


class _Look:
    """All that some roots reach: each object, how the program reaches it, and what it held."""

    def __init__(self, own: dict[str, Any]) -> None:
        """Begin with nothing seen. `own` holds the names of the program that runs the claim."""
        self.own = id(own)
        self.namespaces = {id(own)}
        self.objects: dict[int, object] = {}
        """Each object, by identity. They are kept, so that no other takes their identity."""
        self.marks: dict[int, _Mark] = {}
        self.names: dict[int, str] = {}
        """How the program reaches each, as in `kept[0]`."""
        self.caches: dict[int, tuple[int, int]] = {}
        """Each cache, with how often it had worked a result out, and how many it held."""

    def reach(self, roots: Iterable[tuple[object, str]]) -> None:
        """See all that these reach, as it is now. What was seen before is not seen again."""
        waiting = list(roots)
        while waiting:
            item, name = waiting.pop()
            key = id(item)
            if key in self.objects or type(item) in _PLAIN or type(item) in _FIXED:
                continue
            found = self.parts(item, name)
            if found is None:
                continue
            mark, parts = found
            self.objects[key], self.marks[key], self.names[key] = item, mark, name
            if type(item) is _CACHE:
                info = item.cache_info()
                self.caches[key] = (info.misses, info.currsize)
            waiting.extend(parts)

    def parts(self, item: object, name: str) -> tuple[_Mark, _Parts] | None:
        """What `item` holds, to compare, and what it leads to. `None` to pass it by."""
        kind = type(item)
        if isinstance(item, ModuleType):
            if item.__name__.partition(".")[0] == "totum":
                return None
            # The names that a program would set. A module that Python brings in late, as a part
            # of a package, holds no formula.
            return _places(
                ".",
                (
                    (key, value)
                    for key, value in vars(item).items()
                    if not key.startswith("_") and not isinstance(value, ModuleType)
                ),
            ), []
        if isinstance(item, type):
            if item.__module__ != _PROGRAM:
                return None
            pairs = list(vars(item).items())
            return _places(".", pairs), [(value, _attribute(name, key)) for key, value in pairs]
        if kind.__module__.partition(".")[0] == "totum":
            own = _attributes(item) or []
            return (), [(value, name) for _, value in own if type(value) is FunctionType]
        if isinstance(item, FunctionType):
            return self._function(item, name)
        if isinstance(item, CellType):
            try:
                inside = item.cell_contents
            except ValueError:
                return (), []
            return ((("~", "cell"), _token(inside)),), [(inside, name)]
        if isinstance(item, _CACHE):
            return (), [(item.__wrapped__, name), (vars(item), name)]
        if isinstance(item, GeneratorType | CoroutineType):
            return _generator(item, name)
        return self._other(item, name)

    def _function(self, item: FunctionType, name: str) -> tuple[_Mark, _Parts] | None:
        """A function of a program, with its names, cells, defaults, and attributes."""
        names = item.__globals__
        if id(names) not in self.namespaces and names.get("__name__") != _PROGRAM:
            return None  # Python's own, or Totum's.
        if id(names) not in self.namespaces:
            self.namespaces.add(id(names))
        attributes = vars(item)
        defaults = f"the defaults of {name or item.__name__}"
        parts: _Parts = [(names, self._of(names))]
        free = item.__code__.co_freevars
        parts += list(zip(item.__closure__ or (), free, strict=True))
        parts += [(item.__defaults__, defaults), (item.__kwdefaults__, defaults)]
        parts += [(value, _attribute(name, key)) for key, value in attributes.items()]
        mark = (
            (("~", "defaults"), _token(item.__defaults__)),
            (("~", "keyword defaults"), _token(item.__kwdefaults__)),
            (("~", "code"), _token(item.__code__)),
            *_places(".", attributes.items()),
        )
        return mark, parts

    def _of(self, names: dict[str, Any]) -> str:
        """How the names of a program are named: by nothing for its own, else by the file."""
        if id(names) == self.own:
            return ""
        return f"in {str(names.get('__file__', 'another program')).rpartition('/')[2]}:"

    def _other(self, item: object, name: str) -> tuple[_Mark, _Parts] | None:
        kind = type(item)
        if isinstance(item, MethodType):
            return (), [(item.__self__, name), (item.__func__, name)]
        if isinstance(item, staticmethod | classmethod):
            return (), [(item.__func__, name)]
        if isinstance(item, property):
            return (), [(item.fget, name), (item.fset, name), (item.fdel, name)]
        if isinstance(item, functools.cached_property):
            return (), [(item.func, name)]
        if isinstance(item, functools.partial):
            held = [item.func, *item.args, *item.keywords.values()]
            return tuple((("#", n), _token(one)) for n, one in enumerate(held)), [
                (one, name) for one in held
            ]
        if isinstance(item, io.StringIO | io.BytesIO):
            return (
                (("~", "text"), _token(item.getvalue())),
                (("~", "at"), _token(item.tell())),
            ), []
        if kind.__module__ == "itertools":
            # Python gives no way to read where most of these are, but a count says it.
            return ((("~", "where"), _token(repr(item))),), []
        mark, parts = _contents(item, name)
        own = _attributes(item)
        if own is None and not isinstance(item, _CONTAINERS) and kind.__module__ == "builtins":
            return _iterator(item, name)
        if own is not None:
            mark += _places(".", own)
            parts += [(value, _attribute(name, key)) for key, value in own]
        return mark, parts


def _places(tag: str, pairs: Iterable[tuple[object, object]]) -> _Mark:
    """Each place: an attribute, tagged ".", or a key of a dict, tagged "[]"."""
    if tag == ".":
        return tuple(((tag, key), _token(value)) for key, value in pairs)
    return tuple(((tag, _token(key)), _token(value)) for key, value in pairs)


def _attribute(name: str, key: str) -> str:
    return f"{name}.{key}" if name and not name.endswith(":") else f"{name} {key}".strip()


def _entry(name: str, key: object) -> str:
    if not name or name.endswith(":"):
        return f"{name} {key}".strip()  # The names of a program.
    return f"{name}[{key!r}]" if type(key) in (str, int) else f"{name}[...]"


def _contents(item: object, name: str) -> tuple[_Mark, _Parts]:
    """What a list, tuple, dict, or set holds, also of a subclass. Nothing for anything else."""
    if isinstance(item, dict):
        pairs = list(item.items())
        parts: _Parts = [(key, name) for key, _ in pairs]
        parts += [(value, _entry(name, key)) for key, value in pairs]
        mark = _places("[]", pairs)
        factory = getattr(item, "default_factory", None) if type(item) is not dict else None
        if factory is not None:
            mark += ((("~", "default"), _token(factory)),)
            parts.append((factory, name))
        return mark, parts
    if isinstance(item, list | tuple | deque):
        values = list(item)
        mark = tuple((("#", n), _token(value)) for n, value in enumerate(values))
        return mark, [(value, f"{name}[{n}]") for n, value in enumerate(values)]
    if isinstance(item, set | frozenset):
        values = list(item)
        held = frozenset(_token(value) for value in values)
        return ((("~", "members"), (frozenset, held)),), [(value, name) for value in values]
    if isinstance(item, bytearray):
        return ((("~", "bytes"), (bytes, bytes(item))),), []
    return (), []


def _attributes(item: object) -> list[tuple[str, object]] | None:
    """The attributes that an object holds itself, in its `__dict__` and its slots."""
    found: list[tuple[str, object]] = []
    has = False
    try:
        own = object.__getattribute__(item, "__dict__")
    except AttributeError:
        own = None
    if isinstance(own, dict):
        has = True
        found += [(str(key), value) for key, value in own.items()]
    for kind in type(item).__mro__:
        slots = vars(kind).get("__slots__", ())
        for slot in (slots,) if isinstance(slots, str) else slots:
            place = vars(kind).get(slot)
            if slot in ("__dict__", "__weakref__") or place is None:
                continue
            has = True
            try:
                found.append((slot, place.__get__(item, kind)))
            except AttributeError:
                found.append((slot, _EMPTY))
    return found if has else None


_EMPTY = object()
"""What an empty slot holds, to compare."""


def _generator(
    item: GeneratorType[Any, Any, Any] | CoroutineType[Any, Any, Any], name: str
) -> tuple[_Mark, _Parts]:
    """Where a generator is, and what its names hold."""
    frame = item.gi_frame if isinstance(item, GeneratorType) else item.cr_frame
    if frame is None:
        return ((("~", "ended"), _token(True)),), []
    values = list(frame.f_locals.items())
    where = (("~", "at"), _token(frame.f_lasti))
    return (where, *_places(".", values)), [(value, name) for _, value in values]


def _iterator(item: object, name: str) -> tuple[_Mark, _Parts] | None:
    """Where an iterator of Python is: what is left of it, as Python would copy it."""
    try:
        shape = item.__reduce__()
    except TypeError:
        return None
    leaves: _Parts = []
    return ((("~", "left"), (tuple, _flat(shape, leaves, name))),), leaves


def _flat(found: object, leaves: _Parts, name: str) -> object:
    """What a copy holds, with the lists and tuples that it makes anew spelled out."""
    if isinstance(found, list | tuple):
        return (type(found), tuple(_flat(one, leaves, name) for one in found))
    leaves.append((found, name))
    return _token(found)


class Outside:
    """What a claim can reach outside itself, seen once it makes a choice, and again as it ends."""

    def __init__(
        self,
        own: dict[str, Any],
        roots: Sequence[tuple[object, str]],
        used: Sequence[tuple[object, str]],
    ) -> None:
        """Say where the program starts: its names, the claim's own roots, and what it uses."""
        self._own, self._roots, self._used = own, roots, used
        self._look: _Look | None = None

    def begin(self) -> None:
        """See what the program can reach now, if that was not seen yet."""
        if self._look is None:
            self._look = _Look(self._own)
            self._look.reach([(self._own, ""), *self._roots, *self._used])

    def include(self, more: object, name: str) -> None:
        """See, as it is now, what the claim reaches from now on, such as a program that it uses."""
        if self._look is not None:
            self._look.reach([(more, name)])

    def changed(self) -> list[str]:
        """What was changed since `begin`, named. Caches are forgotten, and not named."""
        look = self._look
        if look is None:
            return []
        changed: list[str] = []
        for key, item in look.objects.items():
            if key in look.caches:
                info = item.cache_info()  # type: ignore[attr-defined]
                if (info.misses, info.currsize) != look.caches[key]:
                    item.cache_clear()  # type: ignore[attr-defined]
                continue
            found = look.parts(item, look.names[key])
            if found is None or found[0] == look.marks[key]:
                continue
            changed += _forget_or_name(item, look.names[key], look.marks[key], found[0])
        return list(dict.fromkeys(changed))


def _forget_or_name(item: object, name: str, before: _Mark, now: _Mark) -> list[str]:
    """Name each place that changed, after forgetting what a `cached_property` remembered."""
    was, is_now = dict(before), dict(now)
    places = [place for place in {**was, **is_now} if was.get(place) != is_now.get(place)]
    cached = {
        key
        for owner in type(item).__mro__
        for key, value in vars(owner).items()
        if isinstance(value, functools.cached_property)
    }
    named: list[str] = []
    for place in places:
        tag, key = place
        if tag == "." and key in cached and place not in was:
            object.__getattribute__(item, "__dict__").pop(key, None)
        elif tag == ".":
            named.append(_attribute(name, str(key)))
        elif tag == "[]":
            kind, value = cast("_Token", key)
            named.append(_entry(name, value) if kind in (str, int) else f"{name}[...]")
        elif tag == "#":
            named.append(f"{name}[{key}]")
        elif key in ("defaults", "keyword defaults", "code"):
            named.append(f"the {key} of {name}")
        else:
            named.append(name or "a name of the program")
    return named
