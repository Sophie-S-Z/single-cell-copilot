"""Measure the label check on public datasets with author labels.

    python scripts/benchmark.py CACHE_DIR [tune|test]

For each dataset the author labels form the clusters. The script then asks two questions:
how often the check flags an author label, and how often it flags a wrong one. The wrong labels
are every other label in the same dataset, so a B cell cluster is tested as "T cell", "monocyte"
and so on. The limits in evidence.py were chosen on the `tune` datasets only.
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np

from sccopilot import evidence as ev
from sccopilot import ontology as onto
from sccopilot.load import load
from sccopilot.session import Session

HOST = "https://datasets.cellxgene.cziscience.com"
DATASETS = {
    "tune": {
        "blood, COVID-19": "e41605bd-b746-46d5-9903-380b1e53156f",
        "liver": "9681a962-f2d0-4d53-8127-7ac87f2bd799",
        "kidney": "7230d258-d920-4b9c-82ce-792736b5cc01",
        "skin": "1a6bbe2b-4eed-477a-97c9-f7a74d4874d7",
        "newborn lung": "abc9f4b8-a573-4aab-990a-fe943c7d83d7",
        "entorhinal cortex": "55a75aef-bc7a-4ed0-b9de-80e3139caa49",
        "dental pulp": "13b0e7fd-db2e-4f59-8733-38b076c5678b",
        "amygdala": "874e8a85-7fe2-487d-9fef-8fe7f0a17872",
        "airway wash": "d459ceb2-d44f-4693-9a42-68426b685e5d",
        "salivary gland": "81c46dbb-8d83-4e5f-b61b-d9a0338490e2",
    },
    "test": {
        "duodenum": "1f896487-282d-4303-a948-3cbdd1b721b0",
        "kidney, no proximal tubule": "0ba0c399-e569-4d00-8b8a-3889a7034aa8",
        "retina": "96d8896a-905d-409a-8cb4-92e1073563ac",
        "tendon": "9fbe9e66-2649-4bc7-b729-f89e37423552",
        "ovary": "e9f382d7-074c-4e10-97ba-47cf838cdf94",
        "blood, activated": "8f0c7a69-1b26-46b9-bdff-9b1715c10565",
        "palate": "23e6da1c-c3ef-483b-b962-98b4702cbedf",
        "white matter": "8bbea7c5-c742-4c27-a597-0f1e1383bb48",
        "ureter, immune": "23486660-38ab-4732-9acf-80954b067a9f",
        "mouse pancreas": "b257ae76-c030-4d61-9a73-775b5d195a9a",
        "mouse skin": "2965d8bb-05c5-40a1-bb03-c0b568cb1919",
        "mouse intestine": "56496507-a8ca-4544-b364-a169ca71d60b",
    },
}
MIN_CELLS = 20


def one(job: tuple[str, Path]) -> dict:
    name, path = job
    # Group by the labels even when the file also has a cluster column that nests them.
    s = Session(load(path, clusters="cell_type_ontology_term_id", labels="cell_type_ontology_term_id"))
    sizes = np.bincount(s.codes)
    ks = [k for k, c in enumerate(s.clusters) if sizes[k] >= MIN_CELLS and c in onto.terms()]
    assert ks, f"{name}: no cluster is a Cell Ontology term"
    judge = lambda k, cl: ev.verdict(s.S[k], s.ref, s.types, cl, None)["status"]  # noqa: E731
    out = {"name": name, "species": s.data.species, "clusters": len(ks), "status": Counter(), "flagged": []}
    out |= {"far": 0, "far_n": 0, "near": 0, "near_n": 0, "proposal": 0, "mixed": sum(x is not None for x in s.second)}
    for k in ks:
        truth = s.clusters[k]
        status = judge(k, truth)
        out["status"][status] += 1
        best = ev.candidates(s.ref, s.S[k], s.types)[0]["id"]
        out["proposal"] += onto.related(best, truth)
        if status != "supported":
            out["flagged"].append(f"{onto.name(truth)}: {status}, markers fit {onto.name(best)}")
        for j in ks:
            wrong = s.clusters[j]
            if onto.same_line(truth, wrong):
                continue
            kind = "near" if onto.related(truth, wrong) else "far"
            out[kind + "_n"] += 1
            out[kind] += judge(k, wrong) != "supported"
    return out


def main() -> None:
    cache, group = Path(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else "test"
    cache.mkdir(parents=True, exist_ok=True)
    jobs = []
    for name, uid in DATASETS[group].items():
        path = cache / f"{uid}.h5ad"
        if not path.exists():
            urlretrieve(f"{HOST}/{uid}.h5ad", path)
        jobs.append((name, path))
    with ProcessPoolExecutor(3) as pool:
        results = list(pool.map(one, jobs))
    for r in results:
        ok = r["status"]["supported"]
        print(
            f"{r['name']:<27}{r['species']:<7} author labels supported {ok}/{r['clusters']}, "
            f"wrong lineage flagged {r['far']}/{r['far_n']}, close relative flagged {r['near']}/{r['near_n']}, "
            f"proposal in the right lineage {r['proposal']}/{r['clusters']}, mixed {r['mixed']}"
        )
        for f in r["flagged"]:
            print("    ", f)
    total = {k: sum(r[k] for r in results) for k in ("clusters", "far", "far_n", "near", "near_n", "proposal", "mixed")}
    total["supported"] = sum(r["status"]["supported"] for r in results)
    print(json.dumps(total))
    for a, b in (("supported", "clusters"), ("far", "far_n"), ("near", "near_n"), ("proposal", "clusters")):
        print(f"{a}: {total[a] / total[b]:.1%}")


if __name__ == "__main__":
    main()
