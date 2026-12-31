"""Build the two reference files in src/sccopilot/data.

markers.json.gz  marker genes per cell type, from CZ CELLxGENE CellGuide (CC BY 4.0)
ontology.json.gz names, synonyms and parents of every Cell Ontology term (CC BY 4.0)

Run it to refresh the data: python scripts/build_reference.py
"""

from __future__ import annotations

import gzip
import json
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

GUIDE = "https://cellguide.cellxgene.cziscience.com"
ONTOLOGY = "http://purl.obolibrary.org/obo/cl/cl-basic.json"
OUT = Path(__file__).parents[1] / "src" / "sccopilot" / "data"
SPECIES = {"Homo sapiens": "human", "Mus musculus": "mouse"}
TOP = 25


def fetch(url: str) -> bytes:
    with urlopen(Request(url, headers={"User-Agent": "sc-copilot", "Accept-Encoding": "gzip"}), timeout=120) as r:
        body = r.read()
        return gzip.decompress(body) if r.headers.get("Content-Encoding") == "gzip" else body


def rows(url: str) -> list:
    """The JSON list at url. For a missing file the site sends an error or its HTML start page."""
    try:
        body = fetch(url)
    except HTTPError as e:
        if e.code in (403, 404):
            return []
        raise
    return json.loads(body) if body.startswith(b"[") else []


def cell_type(snapshot: str, cl: str) -> tuple[str, dict]:
    """Per species: the top marker genes over all tissues, and the tissues that hold this cell type."""
    out: dict = {}
    key = cl.replace(":", "_")
    for r in rows(f"{GUIDE}/{snapshot}/computational_marker_genes/{key}.json"):
        dims = r["groupby_dims"]
        species = SPECIES.get(dims.get("organism_ontology_term_label"))
        if not species:
            continue
        rec = out.setdefault(species, {"genes": [], "tissues": set()})
        if "tissue_ontology_term_label" in dims:
            rec["tissues"].add(dims["tissue_ontology_term_label"])
        elif len(dims) == 1:
            rec["genes"].append([r["symbol"].split("_ENS")[0], round(r["marker_score"], 3)])
    for rec in out.values():
        rec["genes"] = sorted(rec["genes"], key=lambda g: -g[1])[:TOP]
        rec["tissues"] = sorted(rec["tissues"])
    return cl, {s: r for s, r in out.items() if r["genes"]}


def ontology() -> dict:
    graph = json.loads(fetch(ONTOLOGY))["graphs"][0]
    curie = lambda iri: iri.rsplit("/", 1)[-1].replace("_", ":")  # noqa: E731
    terms = {}
    for n in graph["nodes"]:
        meta = n.get("meta", {})
        if re.search(r"/CL_\d+$", n["id"]) and n.get("lbl") and not meta.get("deprecated"):
            exact = [s["val"] for s in meta.get("synonyms", []) if s["pred"] == "hasExactSynonym"]
            terms[curie(n["id"])] = {"name": n["lbl"], "synonyms": sorted(set(exact)), "parents": []}
            # Terms that people use to label cells. The rest are groupings such as "anucleate cell".
            terms[curie(n["id"])]["used"] = any("cellxgene_subset" in s for s in meta.get("subsets", []))
    for e in graph["edges"]:
        a, b = curie(e["sub"]), curie(e["obj"])
        if e["pred"] == "is_a" and a in terms and b in terms:
            terms[a]["parents"].append(b)
    return terms


def save(name: str, obj: dict) -> None:
    raw = json.dumps(obj, separators=(",", ":"), sort_keys=True).encode()
    (OUT / name).write_bytes(gzip.compress(raw, 9, mtime=0))
    print(f"{name}: {(OUT / name).stat().st_size / 1e3:.0f} kB")


def main() -> None:
    snapshot = fetch(f"{GUIDE}/latest_snapshot_identifier").decode().strip()
    ids = list(json.loads(fetch(f"{GUIDE}/{snapshot}/celltype_metadata.json")))
    with ThreadPoolExecutor(12) as pool:
        found = dict(pool.map(lambda cl: cell_type(snapshot, cl), ids))
    terms = ontology()
    markers = {s: {cl: v[s] for cl, v in sorted(found.items()) if s in v and cl in terms} for s in SPECIES.values()}
    save("markers.json.gz", {"source": f"CZ CELLxGENE CellGuide, snapshot {snapshot}, CC BY 4.0", **markers})
    save("ontology.json.gz", {"source": ONTOLOGY, "terms": terms})
    print({s: len(m) for s, m in markers.items()})


if __name__ == "__main__":
    main()
