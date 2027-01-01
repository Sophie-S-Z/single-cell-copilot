"""Score cell types for each cluster, and check a label against the cells that carry it.

Everything here is arithmetic on the user's own cells and the bundled marker lists.
No model runs and nothing leaves the machine.
"""

from __future__ import annotations

import re
from collections import Counter

import numpy as np
import scipy.sparse as sp

from . import ontology as onto

MIN_GENES = 8  # a cell type needs this many marker genes in the data to get a score
TIE = 0.12  # cell types this close to the best score cannot be told apart
GAP = 0.25  # the label's line may score this much below the best cell type before the label is contested
CLOSE = 0.05  # a smaller lead than this is not worth a mention
WEAK = 0.3  # no cell type scores above this: the reference has no good match
SECOND_CELLS = 10  # and the lowest number of such cells
SECOND = 0.1  # share of cells from another lineage that makes a cluster mixed
MODULE = 10  # marker genes per cell type in the per-cell score


class Reference:
    """The marker lists for one species and tissue, matched to the genes in the data."""

    def __init__(self, genes: list[str], species: str, tissue: str | None = None):
        table = onto.markers()[species]
        index = {g: i for i, g in enumerate(genes)}
        used = Counter(g for rec in table.values() for g, _ in rec["genes"])
        self.genes = genes
        self.table = table
        self.index = index
        self.types: list[str] = []
        # Ribosomal and mitochondrial genes are high in many clusters for technical reasons.
        self.noise = np.array([bool(re.fullmatch(r"RP[SL]\d+[A-Z]?\d*|RPLP\d|RPSA|MT-.*", g.upper())) for g in genes])
        self.sets: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for cl, rec in table.items():
            found = [(index[g], w * np.log(len(table) / used[g])) for g, w in rec["genes"] if g in index]
            if len(found) < MIN_GENES:
                continue
            idx, w = map(np.array, zip(*found, strict=True))
            self.sets[cl] = idx, w / w.sum()  # genes that mark few cell types weigh more
            if (not tissue or tissue in rec["tissues"]) and onto.proposable(cl):
                self.types.append(cl)


def cluster_means(X: sp.csr_matrix, codes: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    """Mean log expression and share of cells with any count, clusters by genes."""
    n = np.maximum(np.bincount(codes, minlength=k), 1)[:, None]
    group = sp.csr_matrix((np.ones(len(codes), np.float32), (codes, np.arange(len(codes)))), (k, len(codes)))
    return (group @ X).toarray() / n, (group @ (X > 0).astype(np.float32)).toarray() / n


def scores(ref: Reference, mean: np.ndarray, types: list[str]) -> np.ndarray:
    """Clusters by types. About 1 when the markers peak in this cluster, 0 or less when they do not."""
    rel = (mean - mean.mean(0)) / (mean.max(0) + 0.3)
    return np.stack([rel[:, ref.sets[t][0]] @ ref.sets[t][1] for t in types], 1)


def candidates(ref: Reference, row: np.ndarray, types: list[str]) -> list[dict]:
    """The best cell types for one cluster, at the level of detail the markers support.

    When several types tie, the first candidate is the most specific term that covers all of them.
    At most three candidates are relatives of the first, so the list also shows the next lineage.
    """
    pos = {t: i for i, t in enumerate(types)}
    ranked = sorted(ref.types, key=lambda t: -row[pos[t]])
    top = float(row[pos[ranked[0]]])
    ties = [t for t in ranked if row[pos[t]] >= top - TIE]
    cover = onto.common(ties)
    picks = [cover] if cover else []
    for t in ranked:
        if len(picks) >= 5:
            break
        if t not in picks and (len(picks) < 3 or not onto.related(t, picks[0])):
            picks.append(t)
    return [{"id": t, "name": onto.name(t), "score": round(line_score(row, types, t)[0], 3)} for t in picks]


def line(cl: str, types) -> list[str]:
    """The terms whose score counts for the label cl: cl and its subtypes.

    A label without its own marker list falls back to its specific broader terms. A broad term such as
    "myeloid cell" fits many lineages, so it never vouches for a label.
    """
    own = [t for t in types if t == cl or cl in onto.ancestors(t)]
    if cl in types:
        return own
    return own + [t for t in types if t in onto.ancestors(cl) and onto.breadth(t) <= onto.SPECIFIC]


def line_score(row: np.ndarray, types: list[str], cl: str) -> tuple[float | None, str | None]:
    """The best score in the line of cl, and the term that gave it."""
    pos = {t: i for i, t in enumerate(types)}
    scored = [(float(row[pos[t]]), t) for t in line(cl, types)]
    return max(scored) if scored else (None, None)


def marker_rows(ref: Reference, cl: str, k: int, frac: np.ndarray, limit: int = 10) -> list[dict]:
    """The strongest marker genes of cl with their level in cluster k and in the other cells."""
    terms = sorted(line(cl, ref.sets), key=lambda t: (t != cl, -onto.breadth(t)))
    if not terms:
        return []
    idx, w = ref.sets[terms[0]]
    others = np.delete(np.arange(len(frac)), k)
    return [
        {
            "gene": ref.genes[i],
            "in": round(float(frac[k, i]), 3),
            "out": round(float(frac[others, i].max()) if len(others) else 0.0, 3),
        }
        for i in idx[np.argsort(-w)][:limit]
    ]


def top_genes(ref: Reference, k: int, mean: np.ndarray, frac: np.ndarray, limit: int = 15) -> list[dict]:
    """The genes that stand out most in cluster k: high there and low in every other cluster."""
    others = np.delete(mean, k, 0)
    lead = (mean[k] - others.max(0)) + (mean[k] - others.mean(0)) if len(others) else mean[k].copy()
    lead = np.where((frac[k] >= 0.2) & ~ref.noise, lead, -np.inf)
    best = [i for i in np.argsort(-lead)[:limit] if np.isfinite(lead[i])]
    out = np.delete(frac, k, 0)
    return [
        {"gene": ref.genes[i], "in": round(float(frac[k, i]), 3), "out": round(float(out[:, i].max()), 3)}
        for i in best
        if len(out)
    ]


def second_population(ref: Reference, X: sp.csc_matrix, codes: np.ndarray, calls: list, S: np.ndarray, types: list):
    """For each cluster: another lineage in it as separate cells, as {"id", "share", "cells"}, or None.

    A cell counts when it carries the markers of the other lineage and lacks the cluster's own.
    Cells with both sets are doublets or ambient RNA, and this check does not judge them.
    """
    level: dict[tuple[str, str], np.ndarray | None] = {}
    pos = {t: i for i, t in enumerate(types)}

    def carries(cl: str, against: str, home: int, k: int) -> np.ndarray | None:
        if (cl, against) not in level:
            level[cl, against] = _level(ref, X, cl, against)
        score = level[cl, against]
        rest = [c for c, x in enumerate(calls) if x and c != k and not onto.related(x, cl)]
        if score is None or not rest:
            return None
        # Halfway between a typical cell of the home cluster and a typical unrelated cell.
        low = float(np.median([np.median(score[codes == c]) for c in rest]))
        high = float(np.median(score[codes == home]))
        return score[codes == k] > (low + high) / 2 if high - low > 0.2 else None

    found: list[dict | None] = [None] * len(calls)
    for k, own in enumerate(calls):
        for other in dict.fromkeys(c for c in calls if own and c and not onto.related(own, c)):
            home = int(S[:, pos[other]].argmax())
            if home == k:
                continue
            mine, theirs = carries(own, other, k, k), carries(other, own, home, k)
            if mine is None or theirs is None:
                continue
            alone = theirs & ~mine
            share = float(alone.mean())
            if share >= SECOND and alone.sum() >= SECOND_CELLS and share > (found[k]["share"] if found[k] else 0):
                found[k] = {"id": other, "share": round(share, 3), "cells": np.flatnonzero(codes == k)[alone]}
    return found


def _level(ref: Reference, X: sp.csc_matrix, cl: str, against: str) -> np.ndarray | None:
    """Per cell, the mean of the top markers of cl that do not also mark `against`."""
    shared = {g for g, _ in ref.table[against]["genes"]}
    idx, w = ref.sets[cl]
    genes = [i for i in idx[np.argsort(-w)] if ref.genes[i] not in shared][:MODULE]
    return np.asarray(X[:, genes].mean(1)).ravel() if len(genes) >= 4 else None


def verdict(row: np.ndarray, ref: Reference, types: list[str], label: str | None, second: dict | None) -> dict:
    """Compare one label with the evidence. Every status except `supported` needs a person."""
    cand = candidates(ref, row, types)
    pos = {t: i for i, t in enumerate(types)}
    best = max(ref.types, key=lambda t: row[pos[t]])
    top = float(row[pos[best]])
    own, source = line_score(row, types, label) if label else (None, None)
    if second:
        n, share = len(second["cells"]), second["share"]
        status = "mixed"
        why = f"{n:,} cells ({share:.0%}) carry {onto.name(second['id'])} markers and lack the markers of the rest."
    elif top < WEAK:
        status, why = "weak", "No cell type in the reference fits well. The best marker score is low."
    elif label is None:
        status, why = "unmatched", "No Cell Ontology term matches this label, so nothing checks it yet."
    elif own is None:
        status, why = "unknown", f"The reference holds no markers for {onto.name(label)}, so nothing checks this label."
    elif top - own > GAP:
        status = "contested"
        why = f"The markers fit {cand[0]['name']} better: {top:.2f} against {own:.2f} for {onto.name(label)}."
    else:
        status, why = "supported", f"The markers of {onto.name(label)} fit this cluster."
        if label not in ref.sets:
            why = f"The reference has no list for {onto.name(label)}. The markers of {onto.name(source)} fit."
        if top - own > CLOSE and not onto.related(best, label):
            why += f" {onto.name(best)} scores a little higher ({top:.2f} against {own:.2f})."
    return {"status": status, "why": why, "score": own, "best": round(top, 3), "candidates": cand}
