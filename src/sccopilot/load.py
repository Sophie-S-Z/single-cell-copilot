"""Read a dataset into one shape: log-normalized expression, clusters, starting labels and a 2-D map."""

from __future__ import annotations

import hashlib
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from . import ontology as onto

CLUSTER_COLUMNS = ("leiden", "louvain", "seurat_clusters", "cluster", "clusters", "Cluster")
GENE_COLUMNS = ("feature_name", "gene_symbols", "gene_symbol", "gene_name", "gene_names", "symbol", "features")
SEED = 0


@dataclass
class Dataset:
    path: Path
    sha256: str
    adata: ad.AnnData
    X: sp.csc_matrix  # log1p of counts per 10,000, cells by genes
    genes: list[str]
    species: str
    tissue: str | None
    codes: np.ndarray  # cluster number of each cell
    clusters: list[str]
    labels: list[str | None]  # the starting label of each cluster, as text
    xy: np.ndarray
    settings: dict
    n_genes: np.ndarray
    mito: np.ndarray


def sha256(path: Path) -> str:
    """Of one file, or of every file in a 10x matrix folder."""
    h = hashlib.sha256()
    for f in sorted(path.iterdir()) if path.is_dir() else [path]:
        with f.open("rb") as fh:
            while chunk := fh.read(1 << 20):
                h.update(chunk)
    return h.hexdigest()


def read(path: Path) -> ad.AnnData:
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist.")
    if path.is_dir():
        return sc.read_10x_mtx(path)
    if path.suffix == ".h5ad":
        return ad.read_h5ad(path)
    if path.suffix == ".h5":
        return sc.read_10x_h5(path)
    raise ValueError("Give an .h5ad file, a 10x .h5 file, or a 10x matrix folder. In R, convert Seurat objects first.")


def _is_counts(m) -> bool:
    x = (m.data if sp.issparse(m) else np.asarray(m[:200]).ravel())[:200_000]
    return bool(len(x)) and float(x.min()) >= 0 and bool(np.all(x == np.round(x)))


def expression(a: ad.AnnData) -> tuple[sp.csr_matrix, pd.DataFrame, str]:
    """Log-normalized values from the first matrix that holds counts, or X when it is already log-normalized."""
    options = [(f"layers['{k}']", a.layers[k], a.var) for k in ("counts", "raw_counts") if k in a.layers]
    if a.raw is not None:
        options.append(("raw.X", a.raw.X, a.raw.var))
    options.append(("X", a.X, a.var))
    for source, m, var in options:
        if m is not None and _is_counts(m):
            X = sp.csr_matrix(m, dtype=np.float32, copy=True)
            total = np.asarray(X.sum(1)).ravel()
            total[total == 0] = 1
            X.data *= np.repeat((1e4 / total).astype(np.float32), np.diff(X.indptr))
            np.log1p(X.data, out=X.data)
            return X, var, f"counts from {source}, scaled to 10,000 per cell, log1p"
    for source, m, var in reversed(options):
        if m is not None and 0 <= m.min() and m.max() < 20:
            return sp.csr_matrix(m, dtype=np.float32), var, f"{source} as given (already log-normalized)"
    raise ValueError("No counts and no log-normalized matrix found. Put the raw counts in layers['counts'].")


def symbols(a: ad.AnnData, var: pd.DataFrame) -> list[str]:
    names = pd.Series(var.index.astype(str), index=var.index)
    if names.str.match(r"ENS[A-Z]*G\d+").mean() > 0.5:
        column = next((c for c in GENE_COLUMNS if c in var), None)
        table = var
        if column is None:
            column, table = next((c for c in GENE_COLUMNS if c in a.var), None), a.var
        if column is None:
            raise ValueError("The genes have Ensembl ids only. Add a var column named gene_symbols with gene names.")
        names = table[column].astype(str).reindex(var.index)
    return names.fillna("").str.replace(r"_ENS[A-Z]*G\d+$", "", regex=True).tolist()


def _species(genes: list[str]) -> str:
    known = {s: {g for rec in onto.markers()[s].values() for g, _ in rec["genes"]} for s in ("human", "mouse")}
    hits = {s: len(k.intersection(genes)) for s, k in known.items()}
    best = max(hits, key=hits.get)
    if hits[best] < 200:
        raise ValueError("The gene names match neither human nor mouse gene symbols. Other species are not supported.")
    return best


def tissues(species: str) -> list[str]:
    return sorted({t for rec in onto.markers()[species].values() for t in rec["tissues"]})


def _cluster(a: ad.AnnData, X: sp.csr_matrix, resolution: float) -> tuple[pd.Series, np.ndarray]:
    """The standard Scanpy steps: variable genes, PCA, neighbors, Leiden, UMAP."""
    w = ad.AnnData(X.copy())
    sc.pp.highly_variable_genes(w, n_top_genes=min(2000, w.n_vars))
    w = w[:, w.var.highly_variable].copy()
    sc.pp.scale(w, max_value=10)
    sc.pp.pca(w, n_comps=min(30, w.n_obs - 1, w.n_vars - 1), random_state=SEED)
    sc.pp.neighbors(w, n_neighbors=15, random_state=SEED)
    sc.tl.leiden(w, resolution=resolution, random_state=SEED, flavor="igraph", n_iterations=2, directed=False)
    sc.tl.umap(w, random_state=SEED)
    return pd.Series(w.obs["leiden"].astype(str).values, index=a.obs_names), w.obsm["X_umap"]


def _nested(clusters: pd.Series, labels: pd.Series) -> bool:
    """True when the labels were given per cluster: one label fills each cluster, and none gets lost."""
    share = pd.crosstab(clusters.astype(str), labels.astype(str), normalize="index")
    return share.max(axis=1).min() >= 0.9 and share.idxmax(axis=1).nunique() == share.shape[1]


def _map(a: ad.AnnData) -> str | None:
    keys = [k for k in a.obsm if np.ndim(a.obsm[k]) == 2 and a.obsm[k].shape[1] >= 2]
    return next((k for word in ("umap", "tsne") for k in keys if word in k.lower()), None)


def load(
    path: str | Path,
    clusters: str | None = None,
    labels: str | None = None,
    tissue: str | None = None,
    resolution: float = 1.0,
    fixed: pd.Series | None = None,
) -> Dataset:
    """Read path. `fixed` gives the cluster of every cell, for a replay."""
    path = Path(path)
    a = read(path)
    a.var_names_make_unique()
    for option, column in (("--clusters", clusters), ("--labels", labels)):
        if column and column not in a.obs:
            raise ValueError(f"{option}: no obs column named {column}. The file has: {', '.join(map(str, a.obs))}")
    X, var, source = expression(a)
    if a.n_obs > 20_000 and np.median(np.diff(X.indptr)) < 100:
        raise ValueError("Most barcodes are empty. Use the filtered matrix, not the raw one.")
    genes = symbols(a, var)
    species = _species(genes)
    if tissue and tissue not in tissues(species):
        raise ValueError(f"No tissue named {tissue}. Choose one of: {', '.join(tissues(species))}")

    key, xy, group = _map(a), None, clusters
    if fixed is not None:
        if list(fixed.index) != list(a.obs_names):
            raise ValueError("The cells in the cell table are not the cells in the file.")
        series = fixed
        settings = {}
    else:
        if group is None:
            group = next((c for c in CLUSTER_COLUMNS if c in a.obs), None)
            if labels and not (group and _nested(a.obs[group], a.obs[labels])):
                group = labels
        series = a.obs[group].astype(object).where(a.obs[group].notna(), "unassigned").astype(str) if group else None
        settings = {"clusters": f"obs['{group}']" if group else f"Leiden, resolution {resolution:g}, seed {SEED}"}
    if series is None or key is None:
        computed, xy = _cluster(a, X, resolution)
        series = computed if series is None else series
    if key is not None:
        xy = np.asarray(a.obsm[key])[:, :2]
    if not np.isfinite(xy).all():
        xy = np.nan_to_num(xy, nan=float(np.nanmedian(xy)))

    names = sorted(series.unique(), key=lambda s: [int(t) if i % 2 else t for i, t in enumerate(re.split(r"(\d+)", s))])
    codes = pd.Categorical(series, categories=names).codes.astype(np.int64)
    if len(names) < 2:
        raise ValueError("The check compares clusters, so it needs two or more.")
    if len(names) > 200 and group:
        raise ValueError(f"obs['{group}'] has {len(names)} groups. Give the cluster column with --clusters.")
    if len(names) > 200:
        raise ValueError(f"Leiden found {len(names)} clusters. Use a lower --resolution.")
    start: list[str | None] = [None] * len(names)
    if labels:
        text = np.array([None if pd.isna(x) else str(x) for x in a.obs[labels]], dtype=object)  # None: no label
        start = [Counter(text[codes == k]).most_common(1)[0][0] for k in range(len(names))]

    mt = np.array([g.upper().startswith("MT-") for g in genes])
    linear = X[:, mt].expm1().sum(1) if mt.any() else np.zeros((a.n_obs, 1))
    settings |= {"matrix": source, "map": key or "UMAP", "labels": f"obs['{labels}']" if labels else None}
    return Dataset(
        path=path,
        sha256=sha256(path),
        adata=a,
        X=X.tocsc(),
        genes=genes,
        species=species,
        tissue=tissue,
        codes=codes,
        clusters=names,
        labels=start,
        xy=np.asarray(xy, dtype=np.float32),
        settings=settings,
        n_genes=np.diff(X.indptr),
        mito=np.asarray(linear).ravel() / 1e4,
    )
