"""One dataset under review: the evidence for each cluster and the decisions of the reviewer."""

from __future__ import annotations

import threading

import numpy as np

from . import evidence as ev
from . import ontology as onto
from .load import Dataset


class Session:
    def __init__(self, data: Dataset):
        self.data = data
        self.ref = ev.Reference(data.genes, data.species, data.tissue)
        if not self.ref.types:
            raise ValueError("Too few marker genes are in this file to score any cell type.")
        self.types = list(self.ref.sets)
        self.codes = data.codes.copy()
        self.clusters = list(data.clusters)
        self.parent: dict[str, str] = {}  # a cluster made by a split, and the cluster it came from
        self.decisions: dict[str, dict] = {}
        self.review: dict | None = None
        self.lock = threading.Lock()
        self._score()
        for name, text in zip(self.clusters, data.labels, strict=True):
            self.decisions[name] = self._start(name, text)
        self.first = {name: dict(d) for name, d in self.decisions.items()}
        self._judge()

    def _start(self, name: str, text: str | None) -> dict:
        """The label a cluster starts with: the one in the file, or the best proposal."""
        if text is not None:
            return {"id": onto.match(text), "name": text, "source": "file", "reviewed": False, "note": ""}
        row = self.S[self.clusters.index(name)]
        best = ev.candidates(self.ref, row, self.types)[0]
        if best["score"] < ev.WEAK:
            return {"id": None, "name": "", "source": "proposal", "reviewed": False, "note": ""}
        return {"id": best["id"], "name": best["name"], "source": "proposal", "reviewed": False, "note": ""}

    def refresh(self) -> None:
        self._score()
        self._judge()

    def _score(self) -> None:
        """Everything that depends on which cell is in which cluster."""
        self.mean, self.frac = ev.cluster_means(self.data.X, self.codes, len(self.clusters))
        self.S = ev.scores(self.ref, self.mean, self.types)
        pos = [self.types.index(t) for t in self.ref.types]
        best = self.S[:, pos].argmax(1)
        calls = [self.ref.types[b] if self.S[k, pos[b]] >= ev.WEAK else None for k, b in enumerate(best)]
        self.second = ev.second_population(self.ref, self.data.X, self.codes, calls, self.S, self.types)

    def _judge(self) -> None:
        self.verdicts = [
            ev.verdict(self.S[k], self.ref, self.types, self.decisions[c]["id"], self.second[k])
            for k, c in enumerate(self.clusters)
        ]

    def label(self, cluster: str, cl: str | None, name: str, note: str = "", reviewed: bool = True) -> None:
        if cluster not in self.decisions:
            raise ValueError(f"no cluster named {cluster}")
        if cl is not None and cl not in onto.terms():
            raise ValueError(f"{cl} is not a Cell Ontology term")
        name = name.strip() or (onto.name(cl) if cl else "")
        if reviewed and not name:
            raise ValueError("give the cluster a name first")
        d = self.decisions[cluster]
        same = (d["id"], d["name"]) == (cl, name)
        source = d["source"] if same else "reviewer"
        self.decisions[cluster] = {"id": cl, "name": name, "source": source, "reviewed": reviewed, "note": note.strip()}
        self._judge()

    def set_tissue(self, tissue: str | None) -> None:
        """Change which cell types are proposed. Labels from the file and from the reviewer stay."""
        ref = ev.Reference(self.data.genes, self.data.species, tissue)
        if not ref.types:
            raise ValueError(f"no marker lists for {tissue}")
        self.ref, self.data.tissue = ref, tissue
        self._score()
        for c, d in self.decisions.items():
            if d["source"] == "proposal" and not d["reviewed"]:
                self.decisions[c] = self._start(c, None)
                self.first[c] = dict(self.decisions[c])
        self._judge()

    def accept_supported(self) -> None:
        for c, v in zip(self.clusters, self.verdicts, strict=True):
            if v["status"] == "supported":
                self.decisions[c]["reviewed"] = True

    def split(self, cluster: str) -> None:
        """Move the cells of the second population into their own cluster."""
        k = self.clusters.index(cluster)
        found = self.second[k]
        if not found:
            raise ValueError("this cluster has no second population to split off")
        n = 1
        while (new := f"{cluster}.{n}") in self.clusters:
            n += 1
        self.codes[found["cells"]] = len(self.clusters)
        self.clusters.append(new)
        self.parent[new] = cluster
        self._score()
        self.decisions[new] = self._start(new, None)
        self.first[new] = dict(self.decisions[new])
        self.decisions[cluster]["reviewed"] = False
        self._judge()

    def join(self, cluster: str) -> None:
        """Undo a split."""
        if cluster not in self.parent or cluster in self.parent.values():
            raise ValueError("only the last split of a cluster can be undone")
        k, home = self.clusters.index(cluster), self.clusters.index(self.parent.pop(cluster))
        self.codes[self.codes == k] = home
        self.codes[self.codes > k] -= 1
        self.clusters.pop(k)
        del self.decisions[cluster], self.first[cluster]
        self.refresh()

    def cluster_info(self, k: int) -> dict:
        name, cells = self.clusters[k], self.codes == k
        second = self.second[k]
        return {
            "name": name,
            "cells": int(cells.sum()),
            "genes": int(np.median(self.data.n_genes[cells])),
            "mito": round(float(np.median(self.data.mito[cells])), 4),
            "parent": self.parent.get(name),
            "decision": self.decisions[name],
            "start": self.first[name],
            "term": onto.name(self.decisions[name]["id"]) if self.decisions[name]["id"] else None,
            "second": {"id": second["id"], "name": onto.name(second["id"]), "cells": len(second["cells"])}
            if second
            else None,
            "top_genes": ev.top_genes(self.ref, k, self.mean, self.frac),
            **self.verdicts[k],
        }

    def state(self) -> dict:
        d = self.data
        return {
            "file": d.path.name,
            "cells": len(self.codes),
            "species": d.species,
            "tissue": d.tissue,
            "settings": d.settings,
            "clusters": [self.cluster_info(k) for k in range(len(self.clusters))],
            "review": self.review,
        }

    def summary(self) -> dict:
        """The text that a second opinion sees. It holds no cells."""
        return {
            "species": self.data.species,
            "tissue": self.data.tissue,
            "clusters": [
                {
                    "cluster": c["name"],
                    "cells": c["cells"],
                    "label": c["decision"]["name"],
                    "check": c["status"],
                    "reason": c["why"],
                    "candidates": [{"name": x["name"], "score": x["score"]} for x in c["candidates"]],
                    "genes": [f"{g['gene']} {g['in']:.0%} vs {g['out']:.0%}" for g in c["top_genes"]],
                }
                for c in map(self.cluster_info, range(len(self.clusters)))
            ],
        }

    def markers(self, cluster: str, cl: str) -> list[dict]:
        return ev.marker_rows(self.ref, cl, self.clusters.index(cluster), self.frac)

    def gene(self, symbol: str) -> np.ndarray:
        if symbol not in self.ref.index:
            raise ValueError(f"no gene named {symbol}")
        return self.data.X[:, self.ref.index[symbol]].toarray().ravel()
