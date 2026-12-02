# Recovering single-target expression effects from combinations

Can a model estimate what a perturbation **A alone** does after observing cells treated with **A+B, A+C or A+B+C**, and their partner controls? This benchmark evaluates that question under two budgets: no measured A-only cells in training, and a small measured A-only training sample. [中文说明](README.zh-CN.md).

## SAMS-VAE on the fixed test cells

The average treatment effect (ATE) is the difference in mean expression between a target-only condition and its controls. The four scores follow SAMS-VAE. Top20 selects the 20 largest absolute observed effects per target and scores their signed values. Higher is better for each metric. [Original scoring code](https://github.com/insitro/sams-vae/blob/10d781c9595b38e434f00b5670c1deb15ffaf632/eval.py#L114-L131)

| Dataset | Target-only training budget | ATE-Pearson ↑ | ATE-R² ↑ | Top20 Pearson ↑ | Top20 R² ↑ |
| --- | --- | ---: | ---: | ---: | ---: |
| GSE90063 | Zero | 0.3621 | 0.1120 | 0.6373 | 0.1448 |
| GSE90063 | Few (10%) | 0.3312 | 0.0866 | 0.5536 | 0.0963 |
| GSE211862 | Zero | 0.7770 | 0.5294 | 0.9175 | 0.5010 |
| GSE211862 | Few (10%) | 0.7621 | 0.5060 | 0.9122 | 0.4816 |

Stat3 is scored on 2,000 genes. The four GSE211862 target folds share 1,949 genes. Their 7,796 paired effects are pooled for one score per metric (80 pairs for Top20). The benchmark retains its held-out single-target test cells, training controls and natural-log scale. The dataset pages retain RMSE and target-level averages as supplementary results. Test IWELBO was not recorded for these fixed test cells.

## ATE-Pearson for all ten methods

| Method | GSE90063 zero | GSE90063 few | GSE211862 zero | GSE211862 few |
| --- | ---: | ---: | ---: | ---: |
| **SAMS-VAE** | 0.3621 | 0.3312 | 0.7770 | 0.7621 |
| scLAMBDA | 0.6201 | 0.6670 | 0.9216 | 0.9362 |
| PerturBench LatentAdditive | 0.5955 | 0.6073 | 0.9296 | 0.9254 |
| Janossy Pooling | 0.5383 | 0.5258 | 0.8946 | 0.8737 |
| Set Transformer | 0.5120 | 0.4616 | 0.8794 | 0.8736 |
| CRADLE-VAE | 0.4972 | 0.4957 | 0.8488 | 0.8804 |
| Scouter | 0.4888 | 0.4851 | 0.6428 | 0.5998 |
| scDisInFact | 0.2745 | 0.1798 | 0.7994 | 0.8552 |
| NAM | 0.1744 | 0.2312 | 0.8663 | 0.8852 |
| CellCap | -0.0078 | 0.0271 | 0.8334 | 0.8618 |
| Baseline · Training mean effect | 0.6085 | 0.6177 | 0.4819 | 0.5438 |
| Baseline · Combination minus partner | 0.1526 | 0.1526 | 0.8619 | 0.8619 |
| Baseline · Observed few-shot mean | — | 0.3075 | — | 0.8737 |

Both dataset pages list all four ATE metrics for ten methods and the applicable baselines under both budgets. The downloadable table also includes the prior CODEX and GEARS reference runs. [Stat3 results](experiments/GSE90063.md) · [Four-target results](experiments/GSE211862.md) · [Download scores](results/sams_ate_test.tsv) · [Method notes](experiments/README.md)

## Dataset and method coverage

| Dataset | Material and intervention | Targets evaluated separately | A-only test cells |
| --- | --- | --- | --- |
| GSE90063 | Mouse bone-marrow-derived dendritic cells, LPS 0 h, genetic knockout | Stat3 | 355 |
| GSE211862 | Mouse embryonic fibroblasts, 48 h transcription-factor induction, replicate 1 | Ascl1, Hnf1a, Myod1, Pou5f1 | 172, 151, 142, 192 |

The literature catalog covers **83 candidate papers**. **40** contributed eligible scores, **37** on both datasets. **32** completed all 10 target–budget settings, five contributed few-measurement results on both datasets, and three contributed main results on GSE90063 only. There are **351** eligible screening evaluations. Follow-up evaluations revisit these splits and are reported separately.

Run `python results/score_sams_ate.py` from the repository root to reproduce the primary four-metric ATE tables. Use `python results/verify_reevaluation.py` to verify the original per-target metrics. The [CODEX training example](examples/stat3/RERUN.md) also provides a path for refitting one model.

## Results from November 30 to December 2, 2026

The [November 30 experiments](weekly/nov30/README.md) report the earlier recovery tasks with their own splits and measurement budgets. The [December 2 partner analysis](weekly/partner-evidence/README.md) compares equal and stability-based weighting and reports the paired SAMS-VAE ablation on the five targets. The [Stat3 training and validation losses](weekly/figures/stat3-zero-loss.png) show the original, equally weighted and stability-weighted runs with zero Stat3-only training cells.

## Worked example using CODEX and two baselines

From the repository root, with Python 3.9 or later:

```sh
python examples/stat3/score.py
```

The script reads the published 2,000 per-gene observations and predictions, recomputes each metric and checks it against the saved reference. It runs offline with the Python standard library. The Stat3 zero-measurement training split contains 341 double-target and 157 triple-target cells involving Stat3, plus partner conditions and controls. The reference is the 355 held-out Stat3-only cells.

| GSE90063, Stat3, zero budget | Effect Pearson | Effect RMSE | Effect R² |
| --- | ---: | ---: | ---: |
| `CODEX` (reference model) | 0.496696 | 0.070957 | −0.641560 |
| Combination minus partner | 0.152609 | 0.074810 | −0.824649 |
| Training mean effect | 0.608518 | 0.052808 | 0.090804 |

Across the 2,000 genes, the observed mean effect is −0.006123. Predicting that same number for every gene gives an RMSE of 0.055382. CODEX has an RMSE of 0.070957 and 1.64156 times the squared error of the constant, giving R² = 1 − 1.64156 = −0.64156. Its Pearson of 0.496696 captures some of the variation across genes. Its mean prediction (−0.031415) is more negative than the observed mean, and the predictions vary more across genes. On both Pearson and RMSE, CODEX outperforms combination minus partner and trails the training mean effect.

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
- The observed effect is the mean log-normalized expression of held-out A-only cells minus the mean of matched training controls. Capture-level effects are weighted by the number of held-out A-only cells in each capture. Each target is scored across its 2,000 evaluation genes. The earlier target-average tables give the four GSE211862 targets equal weight. The primary SAMS-VAE comparison pools their paired effects on common genes.
- An evaluation row describes one method on one target and budget. Models differ in the form of their training data (cell counts, condition means, or priors) and in the supervision they use. Some methods require A-only training cells for a treatment distribution or category. Inspect the method catalog before interpreting a few-budget result as evidence of recovery from combinations.
- Follow-up methods were selected with earlier scores from these same held-out cells available. These are fixed-split retrospective evaluations. They do not establish performance on a new biological replicate or the monetary savings of a prospective experiment.

The upstream citations and method names identify the sources of the data and algorithms. The release packages benchmark materials and points to the corresponding upstream projects. See [source data](data/README.md) and [method catalog](methods/catalog.tsv) for attribution.
