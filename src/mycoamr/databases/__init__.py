"""Resistance database adapters.

Each adapter normalises a differently-shaped source into
:class:`mycoamr.model.ResistanceRecord`. Databases are fetched at runtime and
transformed in memory; none is bundled with this package, because their
licences do not all permit redistribution of derived copies.
"""

from mycoamr.databases import cgd, fungamr, notation

ADAPTERS = {"fungamr": fungamr}


def load(name: str, **kwargs):
    """Load a named database.

    Args:
        name: adapter name, e.g. ``"fungamr"``.

    Returns:
        ``(records, report)`` from the adapter.
    """
    if name not in ADAPTERS:
        raise KeyError(f"unknown database {name!r}; available: {sorted(ADAPTERS)}")
    return ADAPTERS[name].load(**kwargs)


__all__ = ["ADAPTERS", "cgd", "fungamr", "load", "notation"]
