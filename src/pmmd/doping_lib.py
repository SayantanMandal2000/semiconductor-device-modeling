"""Library of named doping types, read from a YAML file (default ``decks/doping_types.yaml``,
shipped inside the package).

A doping type is a reusable device recipe: extra doping profiles plus device options. Any
device command takes one with ``--doping-type NAME``::

    pmmd extract --doping-type vt_implant
    pmmd extract --doping-type sd_extensions --dope uniform:p:5e17:surface:15nm   # + custom

Library format::

    doping_types:
      vt_implant:
        description: +5e17 p in the top 15 nm (threshold-adjust implant)
        group: vt                                   # optional: `compare --group` draws one figure per group
        dope: [uniform:p:5e17:surface:15nm]       # profiles (pmmd.doping text form)
      light_body:
        description: lightly doped body, deeper device
        options: {Na: 1e17, depth: 210nm}           # pmmd options without the dashes

Precedence: options given on the command line win over the type's options, which win over
the defaults. The type's profiles come first and ``--dope`` profiles are added to them.

The library is found in this order: ``--doping-lib FILE``, ``$PMMD_DOPING_LIB``,
``./decks/doping_types.yaml`` (your own copy: ``pmmd decks --copy decks``), then the library
shipped inside the package (``pmmd/decks/``), so it works after ``pip install`` without the
repository.
"""
from __future__ import annotations

import os
import pathlib

FILE = pathlib.Path("decks") / "doping_types.yaml"
PACKAGE_DECKS = pathlib.Path(__file__).resolve().parent / "decks"   # example decks shipped in the wheel


def deck_path(path) -> pathlib.Path:
    """A deck or library file: the path as given if it exists, else the deck of that name shipped
    in the package (``decks/doping_variants.yaml`` and ``doping_variants.yaml`` both find it), else
    the path as given (the caller reports it missing)."""
    p = pathlib.Path(path)
    if p.is_file() or p.is_absolute():
        return p
    rel = pathlib.Path(*p.parts[1:]) if p.parts and p.parts[0] == "decks" else p
    for cand in (PACKAGE_DECKS / rel, PACKAGE_DECKS / p.name):
        if cand.is_file():
            return cand
    return p


def shipped_decks() -> list[pathlib.Path]:
    """Every file shipped in the package's ``decks/`` folder (YAML decks and profile files)."""
    return sorted(f for f in PACKAGE_DECKS.rglob("*") if f.is_file() and f.name != "__init__.py"
                  and "__pycache__" not in f.parts)


def find(path=None) -> pathlib.Path:
    tried = []
    for p in (path, os.environ.get("PMMD_DOPING_LIB"), FILE, PACKAGE_DECKS / FILE.name):
        if p:
            p = pathlib.Path(p)
            tried.append(str(p))
            if p.is_file():
                return p
            if path and p == pathlib.Path(path):
                break                                   # an explicit file must exist
    raise ValueError("doping-type library not found (tried " + ", ".join(tried)
                     + "); give one with --doping-lib FILE or $PMMD_DOPING_LIB")


def load(path=None) -> dict[str, dict]:
    """{name: {"description": str, "group": str, "options": {key: text}, "dope": [spec, ...]}}"""
    import yaml
    p = find(path)
    with open(p, encoding="utf-8") as f:
        data = yaml.load(f, Loader=yaml.BaseLoader) or {}      # values stay text, as written
    types = data.get("doping_types") if isinstance(data, dict) else None
    if not isinstance(types, dict) or not types:
        raise ValueError(f"{p}: needs a 'doping_types:' mapping with at least one type")
    out = {}
    for name, t in types.items():
        t = t or {}
        if not isinstance(t, dict):
            raise ValueError(f"{p}: doping type {name!r} must be a mapping")
        unknown = set(t) - {"description", "group", "options", "dope"}
        if unknown:
            raise ValueError(f"{p}: doping type {name!r}: unknown key(s) {', '.join(sorted(unknown))} "
                             "(use description, group, options, dope)")
        dope = t.get("dope") or []
        out[str(name)] = {"description": str(t.get("description", "")),
                          "group": str(t.get("group", "")),
                          "options": dict(t.get("options") or {}),
                          "dope": [_resolve_file(str(d), p.parent)
                                   for d in (dope if isinstance(dope, list) else [dope])]}
    return out


def _resolve_file(spec: str, base) -> str:
    """A relative path in a ``file:TYPE:PATH`` profile is taken from the library's folder, so the
    library works from any working directory."""
    import pathlib
    parts = spec.split(":")
    if parts[0].strip().lower() != "file" or len(parts) < 3:
        return spec
    path = pathlib.Path(parts[2].strip())
    if path.is_absolute() or (len(parts[2].strip()) == 1 and parts[2].strip().isalpha()):   # C:\...
        return spec
    return ":".join(parts[:2] + [str((pathlib.Path(base) / path).resolve())] + parts[3:])


def flag(key: str) -> str:
    """pmmd option of a key: sd_sigma -> --sd-sigma; L, Na, Nsd keep their case."""
    return f"--{key}" if key in ("L", "Na", "Nsd") else "--" + str(key).replace("_", "-")


def _given(argv: list[str], flags: set[str]) -> bool:
    return any(tok in flags or tok.split("=", 1)[0] in flags for tok in argv)


def apply(a, argv: list[str], parser) -> None:
    """Merge the doping type named in ``a.doping_type`` into the parsed arguments ``a``."""
    name = getattr(a, "doping_type", None)
    if not name:
        return
    types = load(getattr(a, "doping_lib", None))
    if name not in types:
        raise ValueError(f"unknown doping type {name!r}; the library has: {', '.join(types)}")
    t = types[name]
    actions = {f: act for act in parser._subparsers._group_actions[0].choices[a.command]._actions
               for f in act.option_strings}
    for key, value in t["options"].items():
        act = actions.get(flag(key))
        if act is None or key in ("dope", "doping_type", "doping_lib", "out", "show", "no_plot", "log_dir"):
            raise ValueError(f"doping type {name!r}: option {key!r} is not a device option")
        if _given(argv, set(act.option_strings)):
            continue                                     # the command line wins
        if act.choices and str(value) not in act.choices:
            raise ValueError(f"doping type {name!r}: {key} = {value!r}: choose from {', '.join(act.choices)}")
        try:
            setattr(a, act.dest, act.type(str(value)) if act.type else str(value))
        except Exception as exc:                         # noqa: BLE001 - argparse type errors
            raise ValueError(f"doping type {name!r}: {key} = {value!r}: {exc}") from None
    from .doping import parse
    try:
        profiles = [parse(s) for s in t["dope"]]
    except ValueError as exc:
        raise ValueError(f"doping type {name!r}: {exc}") from None
    a.dope = profiles + list(a.dope or [])
