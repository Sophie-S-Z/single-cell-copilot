"""Cell Ontology lookups: names, relatives and search. Works offline from the bundled file."""

from __future__ import annotations

import gzip
import json
import re
from collections import Counter
from functools import cache
from pathlib import Path

DATA = Path(__file__).parent / "data"
SPECIFIC = 200  # a term with more descendants than this (e.g. "leukocyte") is too broad to propose
ROOT = 1500  # a term with more descendants than this (e.g. "cell") says nothing about the lineage


@cache
def terms() -> dict[str, dict]:
    return json.loads(gzip.decompress((DATA / "ontology.json.gz").read_bytes()))["terms"]


@cache
def markers() -> dict:
    return json.loads(gzip.decompress((DATA / "markers.json.gz").read_bytes()))


def name(cl: str) -> str:
    return terms()[cl]["name"]


@cache
def ancestors(cl: str) -> frozenset[str]:
    out: set[str] = set()
    for p in terms()[cl]["parents"]:
        out |= {p} | ancestors(p)
    return frozenset(out)


@cache
def _descendants() -> Counter:
    return Counter(a for cl in terms() for a in ancestors(cl))


def breadth(cl: str) -> int:
    """How many more specific terms sit below this one."""
    return _descendants()[cl]


def proposable(cl: str) -> bool:
    """Terms worth proposing: people label cells with them, and they are specific enough to help."""
    return terms()[cl]["used"] and breadth(cl) <= SPECIFIC


def same_line(a: str, b: str) -> bool:
    """True when one term is the other, or a broader version of it."""
    return a == b or (a in ancestors(b) and breadth(a) <= ROOT) or (b in ancestors(a) and breadth(b) <= ROOT)


def common(cls: list[str]) -> str | None:
    """The most specific term that covers all of cls, or None when only a broad term does."""
    shared = set.intersection(*({c} | ancestors(c) for c in cls))
    shared = [c for c in shared if proposable(c)]
    return min(shared, key=lambda c: (breadth(c), c)) if shared else None


def related(a: str, b: str) -> bool:
    """True for the same line, or for two terms under one specific parent (e.g. two T cell subsets)."""
    return same_line(a, b) or common([a, b]) is not None


_GREEK = str.maketrans({"α": " alpha ", "β": " beta ", "γ": " gamma ", "δ": " delta "})


def _norm(s: str) -> str:
    s = re.sub(r"[^a-z0-9+]+", " ", s.lower().translate(_GREEK).replace("+", "+ "))
    return " ".join(w[:-1] if len(w) > 3 and w.endswith("s") and not w.endswith("ss") else w for w in s.split())


# Short names that labs use and the ontology does not list as exact synonyms.
_SHORT = {
    "b": "CL:0000236",
    "t": "CL:0000084",
    "nk": "CL:0000623",
    "cd4 t": "CL:0000624",
    "cd4+ t": "CL:0000624",
    "cd8 t": "CL:0000625",
    "cd8+ t": "CL:0000625",
    "hsc": "CL:0000037",
    "hspc": "CL:0008001",
    "treg": "CL:0000815",
    "cd14+ monocyte": "CL:0001054",
    "cd14 monocyte": "CL:0001054",
    "fcgr3a+ monocyte": "CL:0002396",
    "cd16 monocyte": "CL:0002396",
    "cd16+ monocyte": "CL:0002396",
    "dc": "CL:0000451",
    "cdc": "CL:0000990",
    "pdc": "CL:0000784",
    "opc": "CL:0002453",
    "oligo": "CL:0000128",
    "astro": "CL:0000127",
    "micro": "CL:0000129",
    "at1": "CL:0002062",
    "at2": "CL:0002063",
}

_STATES = {"early", "late", "proliferating", "cycling", "activated"}


@cache
def _index() -> dict[str, str]:
    out: dict[str, str] = {}
    for cl, t in terms().items():
        for s in t["synonyms"]:
            out.setdefault(_norm(s), cl)
    return out | {_norm(t["name"]): cl for cl, t in terms().items()} | _SHORT


def match(label: str) -> str | None:
    """The term for a free-text label or a CL id, or None. Only whole names and synonyms count."""
    if label in terms():
        return label
    index = _index()
    words = _norm(label).split()
    while words:
        key = " ".join(words)
        if found := index.get(key) or index.get(re.sub(r" cell$", "", key)) or index.get(f"{key} cell"):
            return found
        if not (words[0].endswith("+") or words[0] in _STATES):
            return None
        words = words[1:]  # "ALPL+ odontoblast" is an odontoblast
    return None


def search(query: str, limit: int = 12) -> list[dict]:
    """Terms where every word of the query starts a word of the name or a synonym, best first."""
    words = _norm(query).split()
    if not words:
        return []
    exact, hits = match(query), []
    for cl, t in terms().items():
        names = [_norm(t["name"]), *map(_norm, t["synonyms"])]
        found = [n for n in names if all(any(x.startswith(w) for x in n.split()) for w in words)]
        if found or cl == exact:
            whole = any(set(words) <= set(n.split()) for n in found)
            hits.append((cl != exact, not t["used"], not whole, names[0] not in found, len(t["name"]), cl))
    return [{"id": h[-1], "name": name(h[-1])} for h in sorted(hits)[:limit]]
