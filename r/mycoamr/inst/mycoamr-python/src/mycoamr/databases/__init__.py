"""Resistance database adapters.

Each adapter normalises a differently-shaped source into
:class:`mycoamr.model.ResistanceRecord`. Databases are fetched at runtime and
transformed in memory; none is bundled with this package, because their
licences do not all permit redistribution of derived copies.

**Scope decision (v1): FungAMR only.** The original package spec sketched
adapters for FungAMR, MARDy and CanDRes. Only the FungAMR adapter is
implemented; MARDy and CanDRes adapters are explicitly deferred, not
proxied: there is no code path that loads FungAMR records under another
database's name, and :func:`mycoamr.annotate_vcf` refuses an unknown
``database_name`` when no local file is supplied. Implementing either
adapter is future work requiring a format/licence audit of that source —
until then, users who need MARDy or CanDRes should use those resources
directly (see the README comparison table) and supply a local
FungAMR-format file here if they need mycoamr's interpretation layer.
"""

from types import ModuleType

from mycoamr.databases import cgd, fungamr, notation
from mycoamr.model import ResistanceRecord

ADAPTERS: dict[str, ModuleType] = {"fungamr": fungamr}


def load(
    name: str, **kwargs: object
) -> tuple[list[ResistanceRecord], fungamr.LoadReport]:
    """Load a named database.

    Args:
        name: adapter name, e.g. ``"fungamr"``.

    Returns:
        ``(records, report)`` from the adapter.
    """
    if name not in ADAPTERS:
        raise KeyError(f"unknown database {name!r}; available: {sorted(ADAPTERS)}")
    records, report = ADAPTERS[name].load(**kwargs)
    return records, report


__all__ = ["ADAPTERS", "cgd", "fungamr", "load", "notation"]
