"""Schemas of the model objects and features.

One dataclass declaration gives: validation of JSON (unknown key = error, missing key = default), conversion of types,
ranges, and a description (`describe`) from which the window builds a form and the MCP server a tool.

A feature is a dataclass registered with `@feature(kind, domain)`; in JSON it carries `"kind"`. Lists typed with the
base class `Feature` accept any registered feature of the allowed domain.
"""
from __future__ import annotations

import contextlib
import contextvars
import copy
import dataclasses as dc
import functools
import math
import re
import types
import typing
from typing import Any, Union, get_args, get_origin

Vec3 = tuple[float, float, float]


class SchemaError(ValueError):
    """Invalid model data: the message names the path of the bad value."""


def field(default: Any = dc.MISSING, *, unit: str = "", help: str = "", min: float | None = None, max: float | None = None,
          choices: tuple | None = None, labels: dict[str, str] | None = None, unique: bool = False, internal: bool = False,
          default_factory: Any = dc.MISSING):
    """A dataclass field with the metadata of the schema (unit, help text, range, allowed values). The `choices` of a list are
    those of its items, of a dict those of its keys (the class checks them itself, in `validate`); `unique` = each at most once.
    `labels` = names of values for the window, where the name of the same value of another field does not fit. `internal` = the
    program sets it by itself: it is saved, but no form and no tool offers it."""
    md = {"unit": unit, "help": help, "min": min, "max": max, "choices": choices, "labels": labels, "unique": unique, "internal": internal}
    if default_factory is not dc.MISSING:
        return dc.field(default_factory=default_factory, metadata=md)
    return dc.field(default=default, metadata=md)


class Feature:
    """Base class of every feature (support, load, connection, tool). Subclasses are made by `@feature`."""

    KIND = ""
    DOMAIN = ""
    TITLE = ""
    PHYSICS = ""
    ON_FACES = False           # a load that acts on faces (the setup check looks for held faces); set by a kind that wants it

    def sources(self) -> list[str]:
        """Names of the analyses whose results this feature reads (links between analyses)."""
        return []


@dc.dataclass
class InactiveFeature(Feature):
    """A feature of a project whose kind is not registered here (its optional module is not installed or switched off): the data
    as they were in the file. It is shown, saved back unchanged and can be removed; an analysis that has one is not solved."""

    data: dict[str, Any]

    def __post_init__(self):
        self.KIND = self.TITLE = self.data["kind"]


_KEEP_UNKNOWN: contextvars.ContextVar[bool] = contextvars.ContextVar("keep_unknown", default=False)


@contextlib.contextmanager
def keep_unknown_features():
    """Inside: `load` keeps a feature of an unknown kind as an `InactiveFeature` (opening a project). Outside it is an error."""
    token = _KEEP_UNKNOWN.set(True)
    try:
        yield
    finally:
        _KEEP_UNKNOWN.reset(token)


DOMAINS = ("support", "load", "connection", "tool")
PHYSICS_KINDS = ("structural", "thermal", "frame", "shell", "twod")
REGISTRY: dict[str, type] = {}


def feature(kind: str, domain: str, title: str = "", physics: str = "structural"):
    """Register a feature class under `kind`; the class becomes a dataclass. `physics` = the analyses it belongs to."""
    if domain not in DOMAINS:
        raise ValueError(f"unknown domain {domain!r}")
    if physics not in PHYSICS_KINDS:
        raise ValueError(f"unknown physics {physics!r}")

    def wrap(cls):
        cls = dc.dataclass(cls)
        cls.KIND, cls.DOMAIN, cls.TITLE, cls.PHYSICS = kind, domain, title or kind, physics
        old = REGISTRY.get(kind)
        if old is not None and old.__qualname__ != cls.__qualname__:
            raise ValueError(f"feature kind {kind!r} registered twice ({old.__module__}, {cls.__module__})")
        REGISTRY[kind] = cls
        return cls

    return wrap


def features(domain: str | None = None, physics: str | None = None) -> dict[str, type]:
    from feab import plugins
    plugins.load()
    mod = [c.__module__.rsplit(".", 1)[-1] for c in REGISTRY.values()]
    rank = {k: (m not in plugins.FIRST, plugins.FIRST.index(m) if m in plugins.FIRST else 0, m, i)   # basic modules first,
            for i, (k, m) in enumerate(zip(REGISTRY, mod))}                                        # then by module, as registered
    return {k: REGISTRY[k] for k in sorted(REGISTRY, key=rank.__getitem__)
            if (domain is None or REGISTRY[k].DOMAIN == domain) and (physics is None or REGISTRY[k].PHYSICS == physics)}


# ------------------------------------------------------------------------------------------------ conversion

@functools.lru_cache(maxsize=None)
def _hints(cls) -> dict[str, Any]:
    """Resolved annotations of a dataclass (computed once per class; the dict is read only)."""
    return typing.get_type_hints(cls)


@functools.lru_cache(maxsize=None)
def _fields(cls) -> dict[str, dc.Field]:
    return {f.name: f for f in dc.fields(cls)}


def _convert(value: Any, tp: Any, path: str, domain: str | None = None) -> Any:
    origin = get_origin(tp)
    if origin in (Union, types.UnionType):
        args = [a for a in get_args(tp) if a is not type(None)]
        if value is None:
            if type(None) in get_args(tp):
                return None
            raise SchemaError(f"{path}: a value is required")
        errors = []
        for a in args:                                    # the first alternative that accepts the value
            try:
                return _convert(value, a, path, domain)
            except SchemaError as e:
                errors.append(str(e))
        raise SchemaError(errors[0])
    if tp is Any:
        return value
    if tp is float:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise SchemaError(f"{path}: a number is required, got {value!r}")
        try:
            x = float(value)
        except OverflowError:                              # an integer beyond the range of a double
            x = math.inf
        if not math.isfinite(x):                           # NaN would also pass every min / max comparison
            raise SchemaError(f"{path}: a finite number is required, got {value!r}")
        return x
    if tp is int:
        if isinstance(value, bool) or not isinstance(value, int):
            raise SchemaError(f"{path}: an integer is required, got {value!r}")
        return value
    if tp is bool:
        if not isinstance(value, bool):
            raise SchemaError(f"{path}: true or false is required, got {value!r}")
        return value
    if tp is str:
        if not isinstance(value, str):
            raise SchemaError(f"{path}: a text is required, got {value!r}")
        return value
    if origin is tuple:
        args = get_args(tp)
        if len(args) == 2 and args[1] is Ellipsis:        # tuple[X, ...]: any length, one type
            if not isinstance(value, (list, tuple)):
                raise SchemaError(f"{path}: a list is required, got {value!r}")
            return tuple(_convert(v, args[0], f"{path}[{i}]", domain) for i, v in enumerate(value))
        if not isinstance(value, (list, tuple)) or len(value) != len(args):
            raise SchemaError(f"{path}: a list of {len(args)} values is required, got {value!r}")
        return tuple(_convert(v, a, f"{path}[{i}]") for i, (v, a) in enumerate(zip(value, args)))
    if origin is list:
        (a,) = get_args(tp)
        if not isinstance(value, (list, tuple)):
            raise SchemaError(f"{path}: a list is required, got {value!r}")
        return [_convert(v, a, f"{path}[{i}]", domain) for i, v in enumerate(value)]
    if origin is dict:
        ka, va = get_args(tp)
        if not isinstance(value, dict):
            raise SchemaError(f"{path}: an object is required, got {value!r}")
        return {_convert(k, ka, path): _convert(v, va, f"{path}.{k}") for k, v in value.items()}
    if isinstance(tp, type) and issubclass(tp, Feature):
        return load_feature(value, path, domain)
    if dc.is_dataclass(tp):
        return load(tp, value, path)
    raise SchemaError(f"{path}: unsupported type {tp!r}")


def _check_range(cls, f: dc.Field, value: Any, path: str) -> None:
    md = f.metadata
    if value is None:
        return
    if md.get("min") is not None and value < md["min"]:
        raise SchemaError(f"{path}: {value} is below the minimum {md['min']}")
    if md.get("max") is not None and value > md["max"]:
        raise SchemaError(f"{path}: {value} is above the maximum {md['max']}")
    if md.get("choices") and not isinstance(value, (list, dict)) and value not in md["choices"]:
        raise SchemaError(f"{path}: {value!r} is not one of {', '.join(map(str, md['choices']))}")


_CONTROL = re.compile(r"[\x00-\x1f\x7f-\x9f\u2028\u2029]")
MAX_NAME = 256                                     # characters of a name


def check_name(name: str, path: str) -> None:
    """SchemaError for a name with a line break, a tab or another control character, or longer than MAX_NAME: names go
    into CSV headers, solver decks, reports and window labels, where such a character starts a new line or a new field
    (and a solver reads a long line in pieces, each one a line of its own)."""
    if _CONTROL.search(name):
        raise SchemaError(f"{path}: a name must not hold a line break, tab or other control character, got {name!r}")
    if len(name) > MAX_NAME:
        raise SchemaError(f"{path}: a name has at most {MAX_NAME} characters, got {len(name)}")


def load(cls, data: Any, path: str = "") -> Any:
    """Make an object of the dataclass `cls` from JSON data; unknown keys are an error."""
    if not isinstance(data, dict):
        raise SchemaError(f"{path or cls.__name__}: an object is required, got {data!r}")
    hints = _hints(cls)
    fields = _fields(cls)
    extra = set(data) - set(fields) - {"kind"}
    if extra:
        raise SchemaError(f"{path or cls.__name__}: unknown key(s) {', '.join(sorted(extra))}")
    kw = {}
    for name, f in fields.items():
        p = f"{path}.{name}" if path else name
        if name in data:
            domain = f.metadata.get("domain") if f.metadata else None
            v = _convert(data[name], hints[name], p, domain)
            _check_range(cls, f, v, p)
            kw[name] = v
        elif f.default is dc.MISSING and f.default_factory is dc.MISSING:
            raise SchemaError(f"{p}: a value is required")
    if isinstance(kw.get("name"), str):
        check_name(kw["name"], f"{path}.name" if path else f"{cls.__name__}.name")
    obj = cls(**kw)
    check = getattr(obj, "validate", None)
    if check is not None:
        check()
    return obj


def load_feature(data: Any, path: str = "", domain: str | None = None) -> Feature:
    if not isinstance(data, dict) or "kind" not in data:
        raise SchemaError(f"{path}: a feature with a 'kind' is required")
    from feab import plugins
    plugins.load()
    cls = REGISTRY.get(data["kind"])
    if cls is None or (domain is not None and cls.DOMAIN != domain):
        if cls is None and isinstance(data["kind"], str) and data["kind"] and _KEEP_UNKNOWN.get():
            return InactiveFeature(copy.deepcopy(data))
        known = features(domain)
        where = f" in {domain}" if domain else ""
        raise SchemaError(f"{path}: unknown feature kind {data['kind']!r}{where} (known: {', '.join(sorted(known))})")
    return load(cls, data, path)


def dump(obj: Any) -> Any:
    """JSON data of an object (dataclasses, features, lists, tuples)."""
    if isinstance(obj, InactiveFeature):
        return copy.deepcopy(obj.data)
    if isinstance(obj, Feature):
        return {"kind": obj.KIND, **{f.name: dump(getattr(obj, f.name)) for f in dc.fields(obj)}}
    if dc.is_dataclass(obj) and not isinstance(obj, type):
        return {f.name: dump(getattr(obj, f.name)) for f in dc.fields(obj)}
    if isinstance(obj, (list, tuple)):
        return [dump(v) for v in obj]
    if isinstance(obj, dict):
        return {k: dump(v) for k, v in obj.items()}
    return obj


def _type_schema(tp: Any) -> dict:
    origin = get_origin(tp)
    if origin in (Union, types.UnionType):
        args = [a for a in get_args(tp) if a is not type(None)]
        nullable = {"nullable": True} if type(None) in get_args(tp) else {}
        if len(args) == 1:
            return {**_type_schema(args[0]), **nullable}
        return {"anyOf": [_type_schema(a) for a in args], **nullable}
    if tp is float:
        return {"type": "number"}
    if tp is int:
        return {"type": "integer"}
    if tp is bool:
        return {"type": "boolean"}
    if tp is str:
        return {"type": "string"}
    if origin is tuple:
        args = get_args(tp)
        if len(args) == 2 and args[1] is Ellipsis:        # tuple[X, ...]
            return {"type": "array", "items": _type_schema(args[0])}
        items = [_type_schema(a) for a in args]
        if all(i == items[0] for i in items):             # a vector (x, y, z): one schema for every item
            return {"type": "array", "items": items[0], "minItems": len(args), "maxItems": len(args)}
        return {"type": "array", "prefixItems": items, "items": False, "minItems": len(args), "maxItems": len(args)}
    if origin is list:
        return {"type": "array", "items": _type_schema(get_args(tp)[0])}
    if origin is dict:
        return {"type": "object", "additionalProperties": _type_schema(get_args(tp)[1])}
    if isinstance(tp, type) and issubclass(tp, Feature):
        return {"type": "object", "description": "a feature with 'kind'"}
    if dc.is_dataclass(tp):
        return describe(tp)
    return {}


def describe(cls) -> dict:
    """JSON schema of a dataclass with units and help texts (for forms and MCP tools)."""
    hints = _hints(cls)
    props, required = {}, []
    for f in dc.fields(cls):
        md = f.metadata or {}
        if md.get("internal"):
            continue
        s = _type_schema(hints[f.name])
        if md.get("unit"):
            s["unit"] = md["unit"]
        if md.get("help"):
            s["description"] = md["help"]
        if md.get("min") is not None:
            s["minimum"] = md["min"]
        if md.get("max") is not None:
            s["maximum"] = md["max"]
        if md.get("choices"):
            holder = s["items"] if s.get("type") == "array" else s.setdefault("propertyNames", {}) if s.get("type") == "object" else s
            holder["enum"] = list(md["choices"])
        if md.get("labels"):
            s["x-labels"] = dict(md["labels"])
        if md.get("unique"):
            s["uniqueItems"] = True
        if f.default is not dc.MISSING:
            s["default"] = dump(f.default)
        elif f.default_factory is dc.MISSING:
            required.append(f.name)
        elif (made := f.default_factory()) not in ([], {}, ()):   # a non-empty factory default (forms start from it)
            s["default"] = dump(made)
        props[f.name] = s
    out = {"type": "object", "properties": props, "additionalProperties": False}
    if required:
        out["required"] = required
    if isinstance(cls, type) and issubclass(cls, Feature):
        out["title"] = cls.TITLE
        out["x-kind"], out["x-domain"], out["x-physics"] = cls.KIND, cls.DOMAIN, cls.PHYSICS
        if cls.__doc__:
            out["description"] = " ".join(cls.__doc__.split())
    return out
