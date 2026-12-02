# Recovering single-target expression effects from combinations

Can a model estimate what a perturbation **A alone** does after observing cells treated with **A+B, A+C or A+B+C**, and their partner controls? This benchmark evaluates that question under two budgets: no measured A-only cells in training, and a small measured A-only training sample. [中文说明](README.zh-CN.md).

| Dataset | Material and intervention | Targets evaluated separately | A-only test cells |
| --- | --- | --- | --- |
| GSE90063 | Mouse bone-marrow-derived dendritic cells, LPS 0 h, genetic knockout | Stat3 | 355 |
| GSE211862 | Mouse embryonic fibroblasts, 48 h transcription-factor induction, replicate 1 | Ascl1, Hnf1a, Myod1, Pou5f1 | 172, 151, 142, 192 |

The literature catalog covers **83 candidate papers**. **40** contributed eligible scores, **37** on both datasets. **32** completed all 10 target–budget settings, five contributed few-measurement results on both datasets, and three contributed main results on GSE90063 only. There are **351** eligible screening evaluations. Follow-up evaluations revisit these splits and are reported separately.

Compare the ten follow-up methods and baselines by dataset in the [GSE90063 Stat3 results](experiments/GSE90063.md) and [GSE211862 four-target results](experiments/GSE211862.md). The [method notes](experiments/README.md) describe the adaptations. Run `python results/verify_reevaluation.py` from the repository root to recalculate the 100 follow-up records and 20 CODEX and GEARS reference records from the gene-level predictions. The [CODEX training example](examples/stat3/RERUN.md) also provides a separate path for refitting one model.

## Results from November 30 to December 2, 2026

The [November 30 experiments](weekly/nov30/README.md) report the earlier recovery tasks with their own splits and measurement budgets. The [December 2 partner analysis](weekly/partner-evidence/README.md) compares equal and stability-based weighting and reports the paired SAMS-VAE ablation on the five targets. The [Stat3 training and validation losses](weekly/figures/stat3-zero-loss.png) show the original, equally weighted and stability-weighted runs with zero Stat3-only training cells.

## Reproduce a result

From the repository root, with Python 3.9 or later:

```sh
python examples/stat3/score.py
```

The script reads the published 2,000 per-gene observations and predictions, recomputes each metric and checks it against the saved reference. It runs offline with the Python standard library. The Stat3 zero-measurement training split contains 341 double-target and 157 triple-target cells involving Stat3, plus partner conditions and controls. The reference is the 355 held-out Stat3-only cells.

| GSE90063, Stat3, zero budget | Effect Pearson | Effect RMSE | Effect R² |
| --- | ---: | ---: | ---: |
| CODEX | 0.496696 | 0.070957 | −0.641560 |
| Combination minus partner | 0.152609 | 0.074810 | −0.824649 |
| Training mean effect | 0.608518 | 0.052808 | 0.090804 |

On this target, CODEX improves on combination minus partner in both Pearson and RMSE. The training mean effect performs better than CODEX on both. A positive Pearson can coexist with a negative R² when effect magnitudes are inaccurate.

Two more checks also run offline with the Python standard library:

```sh
python protocol/verify_splits.py
python examples/stat3/partner_subtraction.py
```

The first checks the membership and gene panels of all five folds. The second rebuilds the Stat3 combination-minus-partner baseline from condition-by-capture training aggregates. [Rebuilding the Stat3 example from GEO and working with CODEX](examples/stat3/RERUN.md).

## Explore the release

| Question | Files |
| --- | --- |
| Which papers were considered and what was changed? | [Method catalog](methods/catalog.tsv) and [field guide](methods/README.md) |
| Which cells and genes belong to each fold? | [Split protocol](protocol/README.md) and [source data](data/README.md) |
| How did each method and each simple baseline perform? | [Results guide](results/README.md), [screening](results/screening.tsv), [follow-up evaluations](results/reevaluation.tsv), [baselines](results/baselines.tsv) |
| Can I recompute the worked example? | [Observed and predicted effects](examples/stat3/effects.tsv), [reference scores](examples/stat3/expected.json), [scoring script](examples/stat3/score.py) |

## How the comparison works

- Each dataset and each target are evaluated separately. Other perturbation conditions are split by cell within condition, stratified by capture where applicable. In the zero budget, **all** A-only cells are excluded from training and validation. The main test uses a fixed subset of these cells. In the few budget, about 10% of the *eligible A-only candidate pool* is added to training. Both budgets share the same validation and main test cells.
- The observed effect is the mean log-normalized expression of held-out A-only cells minus the mean of matched training controls. Capture-level effects are weighted by the number of held-out A-only cells in each capture. Each target is scored across its 2,000 evaluation genes. Within GSE211862, four-target summaries weight the four targets equally.
- An evaluation row describes one method on one target and budget. Models differ in the form of their training data (cell counts, condition means, or priors) and in the supervision they use. Some methods require A-only training cells for a treatment distribution or category. Inspect the method catalog before interpreting a few-budget result as evidence of recovery from combinations.
- Follow-up methods were selected with earlier scores from these same held-out cells available. These are fixed-split retrospective evaluations. They do not establish performance on a new biological replicate or the monetary savings of a prospective experiment.

The upstream citations and method names identify the sources of the data and algorithms. The release packages benchmark materials and points to the corresponding upstream projects. See [source data](data/README.md) and [method catalog](methods/catalog.tsv) for attribution.
