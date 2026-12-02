# Frozen cell splits and gene panels

Each fold predicts the expression change of one exact single-target condition relative to training controls. The four Collide-seq folds share a cell cohort. The Stat3 fold uses a separate Perturb-seq cohort. Folds are target-specific tasks, and the captures are technical strata. [Data and expression scales](../data/README.md)

| GEO | Hidden single | Cohort | Train, zero | Train, few10 | Validation | Non-target test | All hidden | Target pool | Added in few10 | Paired test |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GSE90063 | Stat3 | 7,543 | 4,435 | 4,513 | 929 | 1,005 | 1,174 | 819 | 78 | 355 |
| GSE211862 | Ascl1 | 7,929 | 5,141 | 5,181 | 1,096 | 1,117 | 575 | 403 | 40 | 172 |
| GSE211862 | Hnf1a | 7,929 | 5,191 | 5,226 | 1,107 | 1,127 | 504 | 353 | 35 | 151 |
| GSE211862 | Myod1 | 7,929 | 5,213 | 5,246 | 1,112 | 1,132 | 472 | 330 | 33 | 142 |
| GSE211862 | Pou5f1 | 7,929 | 5,096 | 5,141 | 1,087 | 1,107 | 639 | 447 | 45 | 192 |

## Reading the tables

In `splits/<fold>.tsv.gz`, each row identifies one selected cell. `dataset`, `capture` and `cell_id` retain the public accession, batch and cell identifier. `condition` is `control` or an exact alphabetically ordered set of biological targets separated by `+`. `fold` names the dataset and hidden single. The pair `dataset, cell_id` identifies a cell across folds. Each row has one role for each budget in `zero_role` and `few10_role`.

| Role | Use |
| --- | --- |
| `train` | Expression available for fitting. Training controls also define the expression reference within each capture. |
| `validation` | Non-target-single and combination/control cells reserved for model selection. Every exact hidden-single cell is excluded. |
| `paired_test` | Fixed hidden-single test cells shared by both budgets. |
| `target_pool` | Hidden-single cells reserved from training under this budget. Calculate the full eligible pool from the `zero_role` column. |
| `other_test` | Held-out cells from the remaining conditions, excluded from training, validation and hidden-single scoring. |

`cohort_row` is the zero-based cell index in the selected benchmark cohort. `source_row` identifies the zero-based column of the public GSE90063 gene-by-cell matrix or the zero-based row of the public GSE211862 cell-by-gene `raw/X` matrix. Reading a Matrix Market file through a parser gives zero-based array indexes even though the serialized coordinate entries are one-based.

In `panels/<fold>.tsv`, `panel_index` gives the zero-based order used to score gene vectors. `source_gene_index` locates the gene row of the GSE90063 public matrix or gene column of `raw/X` in GSE211862. `gene_symbol` preserves the deposited case and spelling. `gene_id` contains the Ensembl ID for GSE90063 and is empty where the H5AD identifies features by symbol.

## How budget membership was fixed

Divide cells from the remaining conditions into approximately 70% training, 15% validation and 15% other test by exact condition. Stratify GSE90063 by capture as well. At zero budget, all exact target singles are hidden. At few10, expose only the subset whose role changes from `target_pool` to `train`. In both budgets the validation cells, paired test cells and ordered feature panel are identical.

- **GSE90063.** The frozen split uses one deterministic permutation within each capture (seed derived from dataset, target and capture). The first `floor(0.7 × n)` target cells in that permutation form the pool. The remainder form the paired test. Each capture contributes the first `max(1, floor(0.1 × pool_size))` pool cells to few10. Rounding by capture gives 78 added cells out of 819 eligible.
- **GSE211862.** Rank each target’s barcodes by the SHA-256 bytes of the UTF-8 string `20261201|` followed by the full `cell_id`. The first `round(0.3 × n)` form the paired test. The rest form the pool. Its first `round(0.1 × pool_size)` cells enter few10. These formulas use Python’s nearest-even rounding with a minimum of one.

For primary comparisons, calculate the mean expression of paired test cells minus the mean of training controls in each capture. Average the capture-specific differences using each capture’s share of the paired test cells. Aggregate predicted capture-specific effects with those same weights, then score the two vectors across the ordered panel. The historical zero-budget evaluation instead uses every exact target single and recomputes capture weights. This second evaluation is valid only at zero budget because few10 includes target-pool cells in training.

## Verify the tables

Run from the repository root with Python 3.8+ and the standard library.

```sh
python -B protocol/verify_splits.py
```

The command checks table SHA-256 values, dimensions, coordinate uniqueness, one role per cell and budget, fixed validation/test membership, the training increment, capture-matched controls, and the shared Collide-seq cohort. It also checks the Collide-seq split directly from cell barcodes. To verify the compressed GEO files too, pass their containing directory. Repeat `--raw-dir` when files are in different directories.

```sh
python -B protocol/verify_splits.py --raw-dir /path/to/geo/files
```

The release manifest lists repository-relative table paths, file hashes and exact counts. `archived_sha256` records provenance digests of the frozen index archive and its preparation inputs. The `splits` and `panel` entries identify the files used by the standalone verifier. [Manifest](manifest.json) · [Raw file inventory](../data/sources.json)
