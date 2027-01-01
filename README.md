# single-cell-copilot

Check the cell type labels in a single-cell dataset against the cells themselves, settle the clusters where the two disagree, and export labels that a reviewer can trace and replay.

It takes labels from any source: your own, a collaborator's, or the output of CellTypist, CyteType, CellMaster or a chat model. It runs on a laptop CPU and needs no account, no GPU, no model download and no internet connection.

![The review screen with a published liver dataset. One cluster is mixed: 171 cells labelled gamma-delta T cell carry plasma cell markers.](docs/review.png)

## Why use it

Annotation tools give you a name for every cluster. Some of those names are wrong, and a wrong name looks the same as a right one. You then check all of them by hand, or none.

single-cell-copilot tests each name and puts the doubtful ones first.

- **A queue of the clusters that need you.** Supported labels take one click. Contested, mixed and weak clusters come first, each with the reason in one sentence.
- **Both sides of the evidence.** The markers of the current label sit beside the markers of the best alternative. Each bar shows the share of cells in the cluster, and a tick shows the highest other cluster.
- **Mixed clusters, with a split.** When 10% or more of a cluster carries another lineage's markers and lacks its own, one button moves those cells out.
- **Names no finer than the data.** When several subtypes score the same, the proposal is the term that covers them.
- **Exact replay.** The log holds every decision and the SHA-256 of the input. `sc-copilot replay` rebuilds the same labels.

### What it found in published data

In a [human liver atlas](https://doi.org/10.1038/s41467-018-06318-7) (8,444 cells), 171 cells labelled gamma-delta T cell express plasma cell genes: *JCHAIN* and *MZB1* in 98% of them, *CD3D* in 1%. In a [dental pulp dataset](https://doi.org/10.3389/fdmed.2021.806294) (6,560 cells), the cluster labelled HSC has *VWF* in 60% of its cells and *PTPRC* in 2%, which fits endothelium.

## Install

Python 3.10 or later. The install is about 700 MB, most of it Scanpy and its numerical libraries.

```bash
pip install git+https://github.com/Sophie-S-Z/single-cell-copilot
```

## Use

Review a dataset that has labels:

```bash
sc-copilot review liver.h5ad --labels cell_type --tissue liver
```

Start from clusters, or from a count matrix with nothing in it:

```bash
sc-copilot review pbmc.h5ad --clusters leiden --tissue blood
sc-copilot review filtered_gene_bc_matrices/hg19/ --tissue blood
```

Without a cluster column, it runs the standard Scanpy steps with a fixed seed. The input can be `.h5ad`, a 10x `.h5` file or a 10x matrix folder, human or mouse.

When a file has both clusters and labels, it checks one label per cluster if they line up. If they do not, it checks each label as one group. Set `--clusters` to choose.

Print the check without a browser. `--strict` exits with code 1 when a cluster needs a person, so a pipeline can stop there:

```bash
sc-copilot check liver.h5ad --labels cell_type --strict
```

Rebuild the outputs of an earlier review:

```bash
sc-copilot replay liver.h5ad liver_sc-copilot/liver_log.json
```

| File | Contents |
| --- | --- |
| `*_labelled.h5ad` | Your object with new `obs` columns. The names follow the [Cell Annotation Platform schema](https://github.com/cellannotation/cell-annotation-schema/blob/main/docs/cap_anndata_schema.md): label, Cell Ontology term, rationale, marker evidence |
| `*_cells.csv` | Barcode, cluster, label, term, check and whether a person reviewed it, for each cell |
| `*_report.html` | Map, evidence for each cluster, your notes and a methods paragraph |
| `*_log.json` | Every decision, the scores, the limits, the input fingerprint and the package versions |

See an [example report](docs/example-report.html) from the dental pulp dataset. It predates the current label rule and limits, so a new run gives slightly different checks.

In R, add the labels to a Seurat object:

```r
obj <- AddMetaData(obj, read.csv("liver_cells.csv", row.names = 1))
```

## How the check works

**Reference.** Marker genes come from [CellGuide](https://cellxgene.cziscience.com/cellguide) of CZ CELLxGENE: 1,029 human and 696 mouse cell types, up to 25 genes each. A gene that marks few cell types weighs more. The package holds the lists (240 kB), and `scripts/build_reference.py` refreshes them.

**Score.** For each cluster and cell type, the score is the weighted mean of how far each marker rises above its average over all clusters, relative to its highest cluster. A clear match scores about 0.5 to 0.7.

**Label.** The label maps to a Cell Ontology term by name or synonym. Its score is the best of the term and its subtypes. A term without its own marker list uses its specific broader terms instead. A broad term such as "myeloid cell" never counts for a label.

| Check | Meaning |
| --- | --- |
| Supported | No other cell type scores more than 0.25 higher |
| Contested | Another cell type does |
| Mixed | At least 10% of the cells, and at least 10 cells, belong to another lineage in the dataset |
| Weak match | No cell type scores above 0.3 |
| No matching term, Not checked | The label has no Cell Ontology term, or the reference has no markers for it |

The limits are in [`evidence.py`](src/sccopilot/evidence.py) and [`ontology.py`](src/sccopilot/ontology.py), and each log records them.

## How well it works

We chose the limits on 10 public datasets. Then we ran the check on 12 other datasets, 163 clusters, human and mouse. To test wrong labels, we gave each cluster the label of every other cluster in its dataset.

| On the 12 test datasets | Result |
| --- | --- |
| Wrong label from another lineage goes to the queue | 1,794 of 1,880 (95%) |
| Wrong label from a close relative goes to the queue | 328 of 462 (71%) |
| Author label passes as supported | 143 of 163 (88%) |
| First proposal is in the author's lineage | 141 of 163 (87%) |

Read these numbers with two facts in mind. The author labels are not a perfect truth. CellGuide is built from CELLxGENE data, which includes these datasets, so expect somewhat lower results on data from a new tissue. Reproduce the table with `python scripts/benchmark.py CACHE_DIR test` (about 1 GB of downloads).

## Limits

- The check separates lineages well and close subtypes poorly. Confirm "CD4 memory" against "CD4 naive" by eye.
- Scores compare clusters with each other. A dataset with one cell type, or a sorted population, gives weak scores.
- The mixed check finds a second population only when its lineage has its own cluster in the dataset. It does not find doublets. Run Scrublet or a similar tool first.
- The whole dataset stays in memory. In our test, 101,328 cells opened in 16 s and used 4.5 GB at the peak, export included.

## Second opinion (optional)

"Second opinion" sends a text summary of the clusters to Claude and shows its notes. The summary holds gene names, shares, scores and labels, and no cells. The screen shows the exact text before you send it.

```bash
pip install "single-cell-copilot[advisor] @ git+https://github.com/Sophie-S-Z/single-cell-copilot"
ant auth login   # or set ANTHROPIC_API_KEY, ant CLI: https://platform.claude.com/docs/en/cli-sdks-libraries/cli/quickstart
```

The review works the same without it.

## Develop

```bash
git clone https://github.com/Sophie-S-Z/single-cell-copilot && cd single-cell-copilot
pip install -e ".[dev,advisor]"
ruff check . && ruff format --check . && pytest
```

## Sources

- Abdulla S, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *Nucleic Acids Res*. 2025;53(D1):D886-D900. [doi:10.1093/nar/gkae1142](https://doi.org/10.1093/nar/gkae1142). CellGuide computes the marker genes from its Census data, which is [open under CC BY 4.0](https://github.com/chanzuckerberg/cellxgene-census#readme).
- [Cell Ontology](https://obofoundry.org/ontology/cl.html), CC BY 4.0.
- Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15.

## License

The code is under the [PolyForm Noncommercial License 1.0.0](LICENSE). You may use, change and share it for research, teaching and other noncommercial purposes. Commercial use needs written permission from the author. The bundled marker and ontology files keep their own CC BY 4.0 licenses, listed above.
