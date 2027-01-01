"""Write the reviewed labels: an annotated .h5ad, a cell table, a log that replays, and a report."""

from __future__ import annotations

import base64
import io
import json
from datetime import datetime, timezone
from html import escape
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from . import evidence as ev
from . import ontology as onto
from .load import load, sha256
from .session import Session

COLUMN = "copilot_cell_type"
STATUS = {
    "supported": "Supported",
    "contested": "Contested",
    "mixed": "Mixed",
    "weak": "Weak match",
    "unknown": "Not checked",
    "unmatched": "No matching term",
}


def _stem(path: Path) -> str:
    return path.stem if path.is_file() else path.name


def cell_table(s: Session) -> pd.DataFrame:
    """One row per cell, in file order. Seurat reads it with AddMetaData."""
    labels = [s.decisions[c] for c in s.clusters]
    pick = lambda values: np.array(values, dtype=object)[s.codes]  # noqa: E731
    return pd.DataFrame(
        {
            "cluster": pick(s.clusters),
            "cell_type": pick([d["name"] or "unlabelled" for d in labels]),
            "cell_type_ontology_term_id": pick([d["id"] or "" for d in labels]),
            "check": pick([v["status"] for v in s.verdicts]),
            "reviewed": pick([d["reviewed"] for d in labels]),
        },
        index=pd.Index(s.data.adata.obs_names, name="barcode"),
    )


def annotate(s: Session):
    """The input object with new obs columns. Names follow the Cell Annotation Platform schema."""
    a = s.data.adata.copy()
    columns: dict[str, list] = {}
    for k, c in enumerate(s.clusters):
        d, v = s.decisions[c], s.verdicts[k]
        used = s.markers(c, d["id"]) if d["id"] else []
        row = {
            "": d["name"] or "unlabelled",
            "--cell_fullname": d["name"] or "unlabelled",
            "--cell_ontology_exists": bool(d["id"]),
            "--cell_ontology_term_id": d["id"] or "",
            "--cell_ontology_term": onto.name(d["id"]) if d["id"] else "",
            "--rationale": " ".join(x for x in (v["why"], d["note"]) if x),
            "--marker_gene_evidence": ", ".join(m["gene"] for m in used if m["in"] >= 0.25),
        }
        for key, value in row.items():
            columns.setdefault(COLUMN + key, []).append(value)
    for key, values in columns.items():
        a.obs[key] = pd.Categorical(np.array(values, dtype=object)[s.codes])
    a.obs[f"{COLUMN}--cell_ontology_exists"] = a.obs[f"{COLUMN}--cell_ontology_exists"].astype(bool)
    a.obs["copilot_cluster"] = pd.Categorical(np.array(s.clusters, dtype=object)[s.codes])
    a.uns[COLUMN] = {
        "description": "Labels checked against marker genes in single-cell-copilot and reviewed by a person.",
        "annotation_method": "both",
        "algorithm_name": "single-cell-copilot",
        "algorithm_version": __version__,
        "algorithm_repo_url": "https://github.com/Sophie-S-Z/single-cell-copilot",
    }
    return a


def methods(s: Session) -> str:
    """A paragraph for the methods section, from what happened in this review."""
    d, n = s.data, len(s.clusters)
    status = [v["status"] for v in s.verdicts]
    reviewed = sum(x["reviewed"] for x in s.decisions.values())
    changed = sum(x["source"] == "reviewer" and x["name"] != s.first[c]["name"] for c, x in s.decisions.items())
    grouped = (
        f"Cells were clustered with the Leiden algorithm ({d.settings['clusters'].removeprefix('Leiden, ')}) on "
        "30 principal components of 2,000 variable genes in Scanpy."
        if d.settings["clusters"].startswith("Leiden")
        else f"Cells were grouped by {d.settings['clusters']} of the input file."
    )
    where = f"{d.species} {d.tissue}" if d.tissue else d.species
    text = (
        f"{grouped} Expression values are {d.settings['matrix']}. Cell type labels were checked with "
        f"single-cell-copilot {__version__} against the CellGuide marker genes of CZ CELLxGENE ({where}). A label was "
        f"contested when another cell type scored more than {ev.GAP} higher. The final annotation has {n} clusters, "
        f"and the markers support the label in {status.count('supported')} of them. "
        f"A reviewer confirmed {reviewed} of {n} labels and changed {changed}."
    )
    if s.parent:
        text += f" {len(s.parent)} mixed cluster{'s were' if len(s.parent) > 1 else ' was'} split by marker expression."
    mapped = sum(bool(x["id"]) for x in s.decisions.values())
    return text + f" {mapped} of {n} labels map to Cell Ontology terms."


def log(s: Session, table: Path) -> dict:
    d = s.data
    return {
        "tool": "single-cell-copilot",
        "version": __version__,
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "input": {"file": d.path.name, "sha256": d.sha256, "cells": len(s.codes), "genes": len(d.genes)},
        "cell_table": {"file": table.name, "sha256": sha256(table)},
        "species": d.species,
        "tissue": d.tissue,
        "settings": d.settings,
        "reference": onto.markers()["source"],
        "limits": {
            k: getattr(ev, k) for k in ("GAP", "WEAK", "TIE", "CLOSE", "SECOND", "SECOND_CELLS", "MIN_GENES", "MODULE")
        }
        | {k: getattr(onto, k) for k in ("SPECIFIC", "ROOT")},
        "packages": {p: version(p) for p in ("scanpy", "anndata", "numpy", "scipy")},
        "splits": s.parent,
        "clusters": [
            {key: c[key] for key in ("name", "cells", "decision", "start", "status", "why", "score", "best")}
            | {"candidates": c["candidates"]}
            for c in s.state()["clusters"]
        ],
        "methods": methods(s),
    }


def _figure(s: Session) -> str:
    from matplotlib.figure import Figure

    names = [s.decisions[c]["name"] or "unlabelled" for c in s.clusters]
    kinds = sorted(set(names))
    fig = Figure(figsize=(7.2, 5.4), dpi=160)
    ax = fig.add_subplot()
    cell_name = np.array(names, dtype=object)[s.codes]
    palette = colors(len(kinds))
    size = float(np.clip(30_000 / len(s.codes), 0.5, 10))
    high = np.ptp(s.data.xy[:, 1]) / 28
    names_at: list[tuple[float, float]] = []
    for kind, color in zip(kinds, palette, strict=True):
        m = cell_name == kind
        ax.scatter(*s.data.xy[m].T, s=size, c=color, linewidths=0, rasterized=True)
        x, y = np.median(s.data.xy[m], 0)
        while any(abs(y - b) < high and abs(x - a) < 7 * high for a, b in names_at):
            y -= high  # move a name down until it covers no other name
        names_at.append((x, y))
        box = {"fc": "white", "ec": "none", "alpha": 0.75, "pad": 1}
        ax.annotate(kind, (x, y), ha="center", va="center", fontsize=7, bbox=box)
    ax.set_axis_off()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", bbox_inches="tight", facecolor="white")
    return base64.b64encode(buf.getvalue()).decode()


def colors(n: int) -> list[str]:
    """Muted colors with evenly spaced hues, light and dark in turn so that neighbors differ."""
    from colorsys import hls_to_rgb

    out = []
    for i in range(n):
        r, g, b = hls_to_rgb((i * 0.618034 + 0.58) % 1, (0.46, 0.62)[i % 2], 0.42)
        out.append(f"#{round(r * 255):02x}{round(g * 255):02x}{round(b * 255):02x}")
    return out


def report(s: Session, record: dict) -> str:
    rows = []
    for c in record["clusters"]:
        d, start = c["decision"], c["start"]
        changed = (
            f"<br><small>was {escape(start['name'])}</small>" if start["name"] and start["name"] != d["name"] else ""
        )
        genes = [m["gene"] for m in s.markers(c["name"], d["id"]) if m["in"] >= 0.25][:6] if d["id"] else []
        note = f"<br><em>{escape(d['note'])}</em>" if d["note"] else ""
        rows.append(
            f"<tr><td>{escape(c['name'])}</td><td>{c['cells']:,}</td><td><b>{escape(d['name'] or 'unlabelled')}</b>"
            f"{changed}</td><td>{escape(d['id'] or '')}</td><td>{STATUS[c['status']]}</td>"
            f"<td>{'yes' if d['reviewed'] else 'no'}</td><td>{escape(c['why'])}{note}</td>"
            f"<td>{', '.join(genes)}</td></tr>"
        )
    i = record["input"]
    return f"""<!doctype html><html lang="en"><meta charset="utf-8"><title>{escape(i["file"])} labels</title>
<style>body{{font:15px/1.5 system-ui,sans-serif;color:#1c2230;max-width:1080px;margin:40px auto;padding:0 24px}}
h1{{font-size:22px;margin:0}}h2{{font-size:16px;margin:32px 0 8px}}p{{max-width:75ch}}img{{max-width:720px;width:100%}}
table{{border-collapse:collapse;width:100%;font-size:13px}}
th,td{{text-align:left;vertical-align:top;padding:8px 12px 8px 0;
border-bottom:1px solid #dcdfd8}}small,.meta{{color:#5a6272}}code{{font-size:12px;word-break:break-all}}</style>
<h1>{escape(i["file"])}</h1><p class="meta">{i["cells"]:,} cells, {len(rows)} clusters, {record["created"]}</p>
<img alt="Map of the cells, colored by final label" src="data:image/png;base64,{_figure(s)}">
<h2>Labels</h2><table><tr><th>Cluster<th>Cells<th>Label<th>Term<th>Check<th>Reviewed
<th>Evidence and notes<th>Markers found</tr>
{"".join(rows)}</table>
<h2>Methods text</h2><p>{escape(record["methods"])}</p>
<h2>Record</h2><p>Input SHA-256 <code>{i["sha256"]}</code><br>
Marker reference: {escape(record["reference"])}</p></html>"""


def export(s: Session, out: Path) -> dict[str, str]:
    out.mkdir(parents=True, exist_ok=True)
    stem = _stem(s.data.path)
    files = {k: out / f"{stem}_{v}" for k, v in FILES.items()}
    cell_table(s).to_csv(files["cells"])
    annotate(s).write_h5ad(files["h5ad"], compression="gzip")
    record = log(s, files["cells"])
    files["log"].write_text(json.dumps(record, indent=1), encoding="utf-8")
    files["report"].write_text(report(s, record), encoding="utf-8")
    return {k: str(v) for k, v in files.items()}


FILES = {"h5ad": "labelled.h5ad", "cells": "cells.csv", "report": "report.html", "log": "log.json"}


def replay(path: Path, log_path: Path) -> Session:
    """Rebuild a review from its log. The input file and the cell table must be the ones in the log."""
    record = json.loads(log_path.read_text(encoding="utf-8"))
    if record.get("tool") != "single-cell-copilot":
        raise ValueError(f"{log_path.name} is not a single-cell-copilot log.")
    table = log_path.with_name(record["cell_table"]["file"])
    for file, want in ((path, record["input"]["sha256"]), (table, record["cell_table"]["sha256"])):
        if sha256(file) != want:
            raise ValueError(f"{file.name} is not the file this log was made from (SHA-256 differs).")
    cells = pd.read_csv(table, index_col="barcode", dtype=str, keep_default_na=False)
    data = load(path, tissue=record["tissue"], fixed=cells["cluster"])
    data.settings = record["settings"]
    s = Session(data)
    order = [c["name"] for c in record["clusters"]]
    s.codes = np.array([order.index(data.clusters[k]) for k in range(len(data.clusters))])[data.codes]
    s.clusters, s.parent = order, record["splits"]
    s.decisions = {c["name"]: c["decision"] for c in record["clusters"]}
    s.first = {c["name"]: c["start"] for c in record["clusters"]}
    s.refresh()
    return s
