"""Tests on synthetic cells made from the bundled marker lists: B cells, T cells, monocytes and hepatocytes."""

from __future__ import annotations

import json
import threading
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from sccopilot import cli, export
from sccopilot import evidence as ev
from sccopilot import ontology as onto
from sccopilot.load import load
from sccopilot.server import serve
from sccopilot.session import Session

TYPES = {"B cell": "CL:0000236", "T cell": "CL:0000084", "monocyte": "CL:0000576", "hepatocyte": "CL:0000182"}
PER_TYPE = 80


def make(tmp_path, labels: list[str] | None = None, mix: int = 0, **obs):
    """Write a file with one cluster per type. `mix` T cells sit in the B cell cluster."""
    table = onto.markers()["human"]
    genes = sorted({g for rec in table.values() for g, _ in rec["genes"][:12]})
    rng = np.random.default_rng(0)
    rate = np.full((len(TYPES) * PER_TYPE, len(genes)), 0.05)
    cluster = np.repeat(np.arange(len(TYPES)), PER_TYPE)
    for k, cl in enumerate(TYPES.values()):
        marked = [genes.index(g) for g, _ in table[cl]["genes"] if g in genes]
        rate[np.ix_(cluster == k, marked)] = 4.0
    cluster[PER_TYPE : PER_TYPE + mix] = 0
    names = labels or list(TYPES)
    a = ad.AnnData(
        sp.csr_matrix(rng.poisson(rate).astype(np.float32)),
        obs=pd.DataFrame(
            {"leiden": cluster.astype(str), "label": [names[c] for c in cluster], **obs},
            index=[f"cell{i}" for i in range(len(cluster))],
        ),
        var=pd.DataFrame(index=genes),
    )
    a.obsm["X_umap"] = rng.normal(size=(a.n_obs, 2)) + cluster[:, None] * 5
    path = tmp_path / "blood.h5ad"
    a.write_h5ad(path)
    return path


def status(s: Session) -> dict[str, str]:
    return {c: v["status"] for c, v in zip(s.clusters, s.verdicts, strict=True)}


@pytest.mark.parametrize(
    "label, name",
    [
        ("B cells", "B cell"),
        ("CD8+ T cells", "CD8-positive, alpha-beta T cell"),
        ("Tregs", "regulatory T cell"),
        ("Cycling hepatocytes", "hepatocyte"),
        ("Megakaryocytes", "megakaryocyte"),
        ("Endothelial", "endothelial cell"),
        ("epithelial", "epithelial cell"),
        ("CL:0000236", "B cell"),
        ("cluster 7", None),
        ("", None),
    ],
)
def test_match(label, name):
    cl = onto.match(label)
    assert (onto.name(cl) if cl else None) == name


def test_ontology_relations():
    b, t, naive_b = TYPES["B cell"], TYPES["T cell"], onto.match("naive B cell")
    assert onto.same_line(b, naive_b) and onto.same_line(naive_b, b)
    assert not onto.related(b, t)
    assert onto.search("b cell")[0]["name"] == "B cell"
    assert onto.search("pericy")[0]["name"] == "pericyte"


def test_correct_labels_are_supported(tmp_path):
    s = Session(load(make(tmp_path), labels="label"))
    assert set(status(s).values()) == {"supported"}


def test_wrong_label_is_contested_and_the_right_one_is_offered(tmp_path):
    s = Session(load(make(tmp_path, ["T cell", "T cell", "monocyte", "hepatocyte"]), labels="label"))
    assert status(s) == {"0": "contested", "1": "supported", "2": "supported", "3": "supported"}
    assert onto.related(s.verdicts[0]["candidates"][0]["id"], TYPES["B cell"])
    s.label("0", TYPES["B cell"], "B cell")
    assert status(s)["0"] == "supported"


def test_proposals_without_labels(tmp_path):
    s = Session(load(make(tmp_path)))
    for c, cl in zip(s.clusters, TYPES.values(), strict=True):
        assert onto.related(s.decisions[c]["id"], cl)


def test_unmatched_label_needs_a_person(tmp_path):
    s = Session(load(make(tmp_path, ["mystery", "T cell", "monocyte", "hepatocyte"]), labels="label"))
    assert status(s)["0"] == "unmatched"


def test_split_and_undo(tmp_path):
    s = Session(load(make(tmp_path, mix=25)))
    before = s.codes.copy()
    assert status(s)["0"] == "mixed"
    s.split("0")
    moved = np.flatnonzero(s.codes == s.clusters.index("0.1"))
    assert set(moved) <= set(range(PER_TYPE, PER_TYPE + 25)) and len(moved) >= 22
    assert onto.related(s.decisions["0.1"]["id"], TYPES["T cell"])
    assert "mixed" not in status(s).values()
    s.join("0.1")
    assert (s.codes == before).all() and status(s)["0"] == "mixed"


def test_export_and_replay_give_the_same_labels(tmp_path):
    path = make(tmp_path, mix=25)
    s = Session(load(path, tissue="blood"))
    s.split("0")
    s.label("1", TYPES["T cell"], "T cells, donor 1", note="CD3 <high>")
    files = export.export(s, tmp_path / "out")

    a = ad.read_h5ad(files["h5ad"])
    assert (a.obs["copilot_cell_type"][a.obs["leiden"] == "1"] == "T cells, donor 1").all()
    assert set(a.obs["copilot_cell_type--cell_ontology_term_id"]) - {""} <= set(onto.terms())
    text = (tmp_path / "out" / "blood_report.html").read_text()
    assert "CD3 &lt;high&gt;" in text and "split by marker expression" in text

    cli.main(["replay", str(path), files["log"], "--out", str(tmp_path / "again")])
    again = {p.name: p for p in (tmp_path / "again").iterdir()}
    assert again["blood_cells.csv"].read_bytes() == (tmp_path / "out" / "blood_cells.csv").read_bytes()
    logs = [json.loads(p.read_text()) for p in (tmp_path / "out" / "blood_log.json", again["blood_log.json"])]
    assert logs[0]["clusters"] == logs[1]["clusters"] and logs[0]["methods"] == logs[1]["methods"]

    other = make(tmp_path, ["a", "b", "c", "d"])
    with pytest.raises(SystemExit, match="SHA-256 differs"):
        cli.main(["replay", str(other), files["log"]])


def test_clusters_are_computed_when_the_file_has_none(tmp_path):
    a = ad.read_h5ad(make(tmp_path))
    del a.obs["leiden"], a.obsm["X_umap"]
    a.write_h5ad(tmp_path / "plain.h5ad")
    d = load(tmp_path / "plain.h5ad")
    assert d.settings["clusters"].startswith("Leiden") and d.xy.shape == (a.n_obs, 2)
    assert pd.crosstab(d.codes, a.obs["label"].values).max(axis=1).sum() >= 0.95 * a.n_obs


def test_clear_errors(tmp_path):
    path = make(tmp_path)
    for args, message in (
        ({"labels": "nope"}, "no obs column named nope"),
        ({"tissue": "moon"}, "No tissue named moon"),
    ):
        with pytest.raises(ValueError, match=message):
            load(path, **args)
    a = ad.read_h5ad(path)
    a.X = a.X.toarray() - 3.5
    a.write_h5ad(tmp_path / "scaled.h5ad")
    with pytest.raises(ValueError, match="No counts"):
        load(tmp_path / "scaled.h5ad")
    a = ad.read_h5ad(path)
    a.var_names = [f"g{i}" for i in range(a.n_vars)]
    a.write_h5ad(tmp_path / "other.h5ad")
    with pytest.raises(ValueError, match="human nor mouse"):
        load(tmp_path / "other.h5ad")


def test_check_command(tmp_path, capsys):
    path = make(tmp_path, ["T cell", "T cell", "monocyte", "hepatocyte"])
    with pytest.raises(SystemExit) as stop:
        cli.main(["check", str(path), "--labels", "label", "--strict"])
    assert stop.value.code == 1
    assert "1 of 4 clusters need a person." in capsys.readouterr().out


def test_server(tmp_path):
    httpd = serve(Session(load(make(tmp_path, mix=25))), tmp_path / "out")
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"

    def call(path, body=None, kind="application/json", host=None):
        headers = {"Content-Type": kind} | ({"Host": host} if host else {})
        data = None if body is None else json.dumps(body).encode()
        with urlopen(Request(base + path, data, headers)) as r:
            return r.read()

    try:
        assert b"single-cell-copilot" in call("/")
        assert len(json.loads(call("/api/split", {"cluster": "0"}))["clusters"]) == 5
        assert len(json.loads(call("/api/summary"))["clusters"]) == 5
        assert json.loads(call("/api/gene?name=CD3D"))["values"]
        assert json.loads(call("/api/tissue", {"tissue": "blood"}))["tissue"] == "blood"
        assert json.loads(call("/api/accept", {}))["clusters"][0]["decision"]["reviewed"]
        assert json.loads(call("/api/export", {}))["exported"]["report"].endswith("blood_report.html")
        assert b"Methods text" in call("/report")
        for code, args in (
            (404, {"path": "/../session.py"}),
            (404, {"path": "/api/none"}),
            (400, {"path": "/api/gene?name=nope"}),
            (400, {"path": "/api/label", "body": {"cluster": "9", "reviewed": True}}),
            (400, {"path": "/api/label", "body": {"cluster": ["0"], "reviewed": True}}),
            (400, {"path": "/api/accept", "body": []}),
            (415, {"path": "/api/accept", "body": {}, "kind": "text/plain"}),
            (403, {"path": "/api/state", "host": "evil.example"}),
        ):
            with pytest.raises(HTTPError) as e:
                call(**args)
            assert e.value.code == code
    finally:
        httpd.shutdown()
        httpd.server_close()


def test_a_label_does_not_borrow_the_score_of_a_broad_term(tmp_path):
    # "myeloid cell" and "hematopoietic cell" fit monocytes, but they say nothing for megakaryocytes.
    s = Session(load(make(tmp_path, ["B cell", "T cell", "megakaryocyte", "hepatocyte"]), labels="label"))
    assert status(s)["2"] == "contested"


def test_missing_labels_get_a_proposal(tmp_path):
    path = make(tmp_path)
    a = ad.read_h5ad(path)
    a.obs["label"] = a.obs["label"].astype(object).where(a.obs["leiden"] != "0", None)
    a.write_h5ad(path)
    s = Session(load(path, labels="label"))
    assert s.decisions["0"]["source"] == "proposal" and onto.related(s.decisions["0"]["id"], TYPES["B cell"])
    assert status(s)["1"] == "supported"


def test_ribosomal_and_mitochondrial_genes_do_not_stand_out():
    ref = ev.Reference(["RPS27A", "MT-CO1", "CD3D"], "human")
    mean, frac = np.array([[3.0, 3.0, 2.0], [0.0, 0.0, 0.0]]), np.array([[1.0, 1.0, 1.0], [0.0, 0.0, 0.0]])
    assert [g["gene"] for g in ev.top_genes(ref, 0, mean, frac)] == ["CD3D"]


def test_the_screen_and_the_export_name_each_check_the_same_way():
    js = (Path(export.__file__).parent / "static" / "app.js").read_text()
    for key, name in export.STATUS.items():
        assert f'{key}: {{ name: "{name}"' in js


def test_greek_letters_in_a_label_are_kept():
    assert onto.name(onto.match("γδ T cells")) == "gamma-delta T cell"
    assert onto.name(onto.match("αβ T cell")) == "alpha-beta T cell"


def test_methods_text_counts_the_labels_with_a_term(tmp_path):
    s = Session(load(make(tmp_path, ["mystery", "T cell", "monocyte", "hepatocyte"]), labels="label"))
    assert export.methods(s).endswith("3 of 4 labels map to Cell Ontology terms.")


def test_the_log_records_every_limit(tmp_path):
    s = Session(load(make(tmp_path)))
    (tmp_path / "t.csv").write_text("x")
    limits = export.log(s, tmp_path / "t.csv")["limits"]
    for module in (ev, onto):
        assert {k for k, v in vars(module).items() if k.isupper() and isinstance(v, (int, float))} <= set(limits)


def test_a_busy_port_gives_a_plain_message(tmp_path):
    import socket

    with socket.socket() as busy:
        busy.bind(("127.0.0.1", 0))
        busy.listen()
        with pytest.raises(SystemExit, match="Could not open port"):
            cli.main(["review", str(make(tmp_path)), "--port", str(busy.getsockname()[1]), "--no-browser"])


def test_too_many_leiden_clusters_name_the_resolution(tmp_path):
    a = ad.read_h5ad(make(tmp_path))
    del a.obs["leiden"]
    a.write_h5ad(tmp_path / "plain.h5ad")
    with pytest.raises(ValueError, match="lower --resolution"):
        load(tmp_path / "plain.h5ad", resolution=1000)


def test_cluster_names_with_any_digits_sort(tmp_path):
    path = make(tmp_path)
    a = ad.read_h5ad(path)
    a.obs["leiden"] = a.obs["leiden"].map({"0": "c1²", "1": "c10", "2": "c9", "3": "x"})
    a.write_h5ad(path)
    assert load(path).clusters == ["c1²", "c9", "c10", "x"]
