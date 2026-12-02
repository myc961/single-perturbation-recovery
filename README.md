# Recovering single-target expression effects from combinations

Can a model estimate what a perturbation **A alone** does after observing cells treated with **A+B, A+C or A+B+C**, and their partner controls? This benchmark evaluates that question under two budgets: no measured A-only cells in training, and a small measured A-only training sample. [中文说明](README.zh-CN.md).

## Reading the four scores

For each gene, the average treatment effect (ATE) is the mean expression in target-only cells minus the control mean. A change from 5 to 7 gives an observed effect of +2. Higher is better for all four scores. [SAMS-VAE scoring function](https://github.com/insitro/sams-vae/blob/10d781c9595b38e434f00b5670c1deb15ffaf632/eval.py#L114-L131)

| Column | Question | Interpretation |
| --- | --- | --- |
| Method or baseline | Which model or calculation made the prediction? | For example, SAMS-VAE or a combination-minus-partner estimate. |
| ATE-Pearson ↑ | Do the predicted and observed changes covary across the full panel? | A value close to 1 means strong positive linear association. The predicted magnitudes can still be inaccurate. |
| ATE-R² ↑ | How accurate are the predicted effect sizes across the panel? | 1 is exact. Predicting the mean observed effect across all scored entries gives 0. Negative values indicate greater squared error. |
| Top20 Pearson ↑ | How well do the predicted and observed changes covary among the 20 strongest observed effects per target? | Select by absolute observed effect. Score the signed changes, including increases and decreases. |
| Top20 R² ↑ | How close are the predicted effect sizes on those genes? | Compute R² on the selected effects. The observed data determine the gene list. |

## Comparing Pearson correlations across papers

Pearson uses the same formula across these studies. The inputs differ. Overall-expression Pearson compares post-treatment expression levels and can reflect baseline differences between genes. Effect Pearson first subtracts the control profile. The scLDM paper reports both mean-expression PCC and delta PCC. [scLDM](https://academic.oup.com/bioinformatics/article/42/10/btag727/8842599)

scLAMBDA scores control-subtracted changes per perturbation. SAMS-VAE pools target–gene entries before computing one correlation. In our GSE211862 zero-measurement SAMS-VAE example, averaging four correlations on their original panels gives 0.5862. Restricting to the same 1,949 shared genes gives 0.5878 when the four target correlations are averaged and 0.7770 when the predictions are pooled before calculating one correlation. FR-Perturb's Fig. 4e reports 0.80 for 5,836 significant target–gene effects from a guide-pooled screen compared with a conventional screen. The reference, choice of genes and aggregation all affect the score. [scLAMBDA](https://pmc.ncbi.nlm.nih.gov/articles/PMC11643044/) · [SAMS-VAE code](https://github.com/insitro/sams-vae/blob/10d781c9595b38e434f00b5670c1deb15ffaf632/eval.py#L114-L131) · [FR-Perturb Fig. 4](https://www.nature.com/articles/s41587-023-01964-9#Fig4)

The four tables put SAMS-VAE first and sort the other nine methods by full-panel ATE-Pearson within each setting. Baselines follow the models. The observed few-shot mean is available only when target-only training cells were measured. The constant zero-effect prediction has undefined Pearson, shown as “—”.

## Table 1 · GSE90063 · Stat3 · zero measurements

All Stat3-only cells were held out of training. Scores use 2,000 genes and 355 held-out Stat3-only test cells.

| Method or baseline | ATE-Pearson ↑ | ATE-R² ↑ | Top20 Pearson ↑ | Top20 R² ↑ |
| --- | ---: | ---: | ---: | ---: |
| **SAMS-VAE** | **0.3621** | **0.1120** | **0.6373** | **0.1448** |
| scLAMBDA | 0.6201 | 0.2656 | 0.8827 | 0.6937 |
| PerturBench LatentAdditive | 0.5955 | −0.0512 | 0.8985 | 0.7059 |
| Janossy Pooling | 0.5383 | 0.1009 | 0.8953 | 0.6250 |
| Set Transformer | 0.5120 | −1.4191 | 0.8934 | 0.6246 |
| CRADLE-VAE | 0.4972 | 0.1331 | 0.8805 | 0.6174 |
| Scouter | 0.4888 | −0.9793 | 0.9005 | 0.6549 |
| scDisInFact | 0.2745 | −0.2646 | 0.7333 | 0.4620 |
| NAM | 0.1744 | −0.3424 | 0.5772 | 0.2615 |
| CellCap | −0.0078 | −0.0157 | −0.3313 | −0.1427 |
| Baseline · Training mean effect | 0.6085 | 0.0908 | 0.8934 | 0.7350 |
| Baseline · Combination minus partner | 0.1526 | −0.8246 | 0.5738 | 0.3271 |
| Additional baseline · Triple minus pair | −0.1215 | −2.5586 | −0.4640 | −1.5730 |
| Additional baseline · Triple correction | 0.1798 | −7.5114 | 0.6240 | −1.0802 |
| Additional baseline · Zero effect | — | −0.0122 | — | −0.1348 |

## Table 2 · GSE90063 · Stat3 · few measurements (10%)

Training adds 78 Stat3-only cells from the eligible pool. The test cells and genes are the same as in Table 1.

| Method or baseline | ATE-Pearson ↑ | ATE-R² ↑ | Top20 Pearson ↑ | Top20 R² ↑ |
| --- | ---: | ---: | ---: | ---: |
| **SAMS-VAE** | **0.3312** | **0.0866** | **0.5536** | **0.0963** |
| scLAMBDA | 0.6670 | 0.4365 | 0.9362 | 0.6788 |
| PerturBench LatentAdditive | 0.6073 | 0.3350 | 0.9191 | 0.6648 |
| Janossy Pooling | 0.5258 | 0.0160 | 0.8995 | 0.7112 |
| CRADLE-VAE | 0.4957 | 0.1213 | 0.8649 | 0.6218 |
| Scouter | 0.4851 | −0.5302 | 0.8481 | 0.6865 |
| Set Transformer | 0.4616 | −0.4649 | 0.8718 | 0.7195 |
| NAM | 0.2312 | −0.1831 | 0.6313 | 0.2840 |
| scDisInFact | 0.1798 | −0.2545 | 0.6340 | 0.1954 |
| CellCap | 0.0271 | −0.0122 | 0.2726 | −0.1347 |
| Baseline · Training mean effect | 0.6177 | 0.1653 | 0.9183 | 0.7877 |
| Baseline · Combination minus partner | 0.1526 | −0.8246 | 0.5738 | 0.3271 |
| Baseline · Observed few-shot mean | 0.3075 | −1.7358 | 0.6614 | 0.2783 |
| Additional baseline · Triple minus pair | −0.1215 | −2.5586 | −0.4640 | −1.5730 |
| Additional baseline · Triple correction | 0.1798 | −7.5114 | 0.6240 | −1.0802 |
| Additional baseline · Zero effect | — | −0.0122 | — | −0.1348 |

## Table 3 · GSE211862 · four targets · zero measurements

Ascl1, Hnf1a, Myod1 and Pou5f1 were fit separately, with the corresponding target-only cells held out. The four 2,000-gene panels share 1,949 genes. The full-panel scores pool 7,796 paired effects and the Top20 scores pool 80.

| Method or baseline | ATE-Pearson ↑ | ATE-R² ↑ | Top20 Pearson ↑ | Top20 R² ↑ |
| --- | ---: | ---: | ---: | ---: |
| **SAMS-VAE** | **0.7770** | **0.5294** | **0.9175** | **0.5010** |
| PerturBench LatentAdditive | 0.9296 | 0.8605 | 0.9826 | 0.9443 |
| scLAMBDA | 0.9216 | 0.8016 | 0.9781 | 0.8428 |
| Janossy Pooling | 0.8946 | 0.7839 | 0.9813 | 0.9583 |
| Set Transformer | 0.8794 | 0.6334 | 0.9776 | 0.9051 |
| NAM | 0.8663 | 0.6978 | 0.9585 | 0.7379 |
| CRADLE-VAE | 0.8488 | 0.7191 | 0.9607 | 0.8380 |
| CellCap | 0.8334 | 0.5981 | 0.9366 | 0.5239 |
| scDisInFact | 0.7994 | 0.3390 | 0.9195 | 0.1774 |
| Scouter | 0.6428 | 0.0830 | 0.9038 | 0.7756 |
| Baseline · Training mean effect | 0.4819 | 0.0980 | 0.7787 | 0.3123 |
| Baseline · Combination minus partner | 0.8619 | 0.7194 | 0.9596 | 0.8295 |
| Additional baseline · Triple minus pair | 0.7744 | 0.5694 | 0.9323 | 0.6055 |
| Additional baseline · Triple correction | 0.8362 | 0.6458 | 0.9579 | 0.9130 |
| Additional baseline · Zero effect | — | −0.0124 | — | −0.3535 |

## Table 4 · GSE211862 · four targets · few measurements (10%)

The four training folds add 40, 35, 33 and 45 target-only cells, respectively. Their test cells and scoring panels match Table 3.

| Method or baseline | ATE-Pearson ↑ | ATE-R² ↑ | Top20 Pearson ↑ | Top20 R² ↑ |
| --- | ---: | ---: | ---: | ---: |
| **SAMS-VAE** | **0.7621** | **0.5060** | **0.9122** | **0.4816** |
| scLAMBDA | 0.9362 | 0.8530 | 0.9841 | 0.9219 |
| PerturBench LatentAdditive | 0.9254 | 0.8304 | 0.9867 | 0.9678 |
| NAM | 0.8852 | 0.7350 | 0.9679 | 0.7843 |
| CRADLE-VAE | 0.8804 | 0.7750 | 0.9712 | 0.8937 |
| Janossy Pooling | 0.8737 | 0.6723 | 0.9867 | 0.9660 |
| Set Transformer | 0.8736 | 0.6720 | 0.9867 | 0.9659 |
| CellCap | 0.8618 | 0.6816 | 0.9619 | 0.6932 |
| scDisInFact | 0.8552 | 0.6534 | 0.9560 | 0.6724 |
| Scouter | 0.5998 | −1.4001 | 0.9379 | 0.8562 |
| Baseline · Training mean effect | 0.5438 | 0.2133 | 0.8243 | 0.4106 |
| Baseline · Combination minus partner | 0.8619 | 0.7194 | 0.9596 | 0.8295 |
| Baseline · Observed few-shot mean | 0.8737 | 0.6723 | 0.9867 | 0.9659 |
| Additional baseline · Triple minus pair | 0.7744 | 0.5694 | 0.9323 | 0.6055 |
| Additional baseline · Triple correction | 0.8362 | 0.6458 | 0.9579 | 0.9130 |
| Additional baseline · Zero effect | — | −0.0124 | — | −0.3535 |

The tables use the archived predictions and held-out test cells. Triple minus pair uses ABC − BC. Triple correction uses (AB − B) + (AC − C) − (ABC − BC). The dataset pages also give target-level averages and RMSE. The full-precision download includes CODEX and GEARS as historical references. [Download scores](results/sams_ate_test.tsv) · [Stat3 results](experiments/GSE90063.md) · [Four-target results](experiments/GSE211862.md) · [Method notes](experiments/README.md)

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
