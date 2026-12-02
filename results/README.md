# Benchmark results

The main comparison follows the four ATE scores in the [SAMS-VAE evaluation code](https://github.com/insitro/sams-vae/blob/10d781c9595b38e434f00b5670c1deb15ffaf632/eval.py#L114-L131). Each row of [sams_ate_test.tsv](sams_ate_test.tsv) covers one dataset, budget and method. In the target-level tables, each row refers to a single target and budget. Both budgets share their held-out cells. `zero` withholds all target-only training cells. `few10` adds a small sample of target-only cells from the training candidate pool. See the [split protocol](../protocol/) for frozen assignments.

### SAMS-VAE test metrics

For each method and budget, the entries of the observed and predicted target-by-gene matrices are paired. `ATE_pearsonr-test` is their Pearson correlation after flattening. `ATE_r2-test` is the coefficient of determination, 1 minus squared error divided by the total centered sum of squares of the observed effects. For `ATE_pearsonr_top20-test` and `ATE_r2_top20-test`, first take the 20 genes with the largest **absolute observed** effect within each target, then flatten their **signed** effects. These test data select a scoring subset shared by all models. The subset measures fidelity on the strongest observed changes; it does not score a model's ability to nominate those genes.

Stat3 supplies one row of 2,000 genes. Each of the four GSE211862 targets has its own training-derived 2,000-gene panel. The dataset-level scores use the 1,949 source genes common to all four panels, with 7,796 entries overall and 80 entries in the Top 20 analysis. Each fold retains its original normalization and matched controls. The earlier four-target averages and per-target RMSEs can be found in [dataset_means.tsv](dataset_means.tsv) and [reevaluation.tsv](reevaluation.tsv).

This benchmark reuses frozen test predictions and the existing natural-log effect scale. Observations come from the held-out single-target cells relative to the training controls. The upstream Perturb-seq option uses log base 2, and the upstream datamodule can estimate empirical effects from all available cells before selecting the conditions present in a split. Separate, target-specific model fits in this benchmark supply the rows of the pooled matrix. A single archived prediction per fit does not provide seed-to-seed uncertainty. The upstream `test/IWELBO` requires cell-level model likelihoods and cannot be recovered from these effect vectors. [Data and normalization](../data/README.md) · [Upstream evaluation procedure](https://github.com/insitro/sams-vae/blob/10d781c9595b38e434f00b5670c1deb15ffaf632/eval.py#L65-L109)

| Table | Records | Contents |
| --- | ---: | --- |
| [sams_ate_test.tsv](sams_ate_test.tsv) | 70 | Four ATE test metrics for ten follow-up models, two reference models and six baselines across two datasets. Each dataset has 17 zero-budget and 18 few10 rows. [Scoring code](score_sams_ate.py) |
| [screening.tsv](screening.tsv) | 351 | Eligible evaluations from 40 of the 83 catalog entries. |
| [reevaluation.tsv](reevaluation.tsv) | 120 | 100 follow-up fits from ten methods and 20 previously completed CODEX and GEARS references. The reference predictions also appear in screening. |
| [baselines.tsv](baselines.tsv) | 55 | Six explicit training-data baselines. The follow-up comparison used 25 of these rows. |
| [dataset_means.tsv](dataset_means.tsv) | 214 | One row per stage, method, dataset and budget with target-level metrics averaged at equal weight. |
| [vectors/manifest.tsv](vectors/manifest.tsv) | 5 | File names, gene and prediction counts, and SHA-256 digests of the compressed gene-level tables. |

The follow-up methods were chosen after earlier results on these held-out cells were available. The ten follow-up methods each have ten evaluations. A repeated reference prediction in the two tables represents one fitted model. The source studies and benchmark use different model inputs, priors, stopping criteria and training budgets. The [method catalog](../methods/README.md) records those differences.

## Fold tables

| Columns | Meaning |
| --- | --- |
| `paper_id`, `method` | Stable catalog ID and display name. The six explicit baselines have no paper ID. |
| `dataset`, `target`, `budget` | GEO series, held-out target and training budget. |
| `category` | Screening classification. Values include `neural`, `generic_neural_adapter`, `orthology_adapted`, `equations_reimplemented`, `statistical_comparator` and `few_shot_comparator`. The six explicit baselines have category `baseline`. |
| `run_role` | `screening`, `followup_fit`, `reused_reference`, `followup_baseline` or `additional_baseline`. The last two identify which baseline rows were used in the follow-up comparison. |
| `train_cells`, `validation_cells` | Numbers of cells assigned to the training and validation partitions. Implementations may use a subset or aggregate cells by condition. |
| `target_train_cells`, `test_cells` | Target-only cells added to training and target-only cells used to score the prediction. |
| `genes`, `vector_column` | Length of the target-specific panel and prediction column in the corresponding compressed vector file. |
| `pearson` | Pearson correlation of predicted and observed effects across genes. A constant prediction has undefined correlation, represented by an empty field. This occurs in both GAMI-Net Stat3 screening rows and all ten Zero baseline rows. |
| `mse`, `rmse` | Mean squared prediction error across genes and its square root. RMSE has the same units as the effect. |
| `r2` | One minus the sum of squared prediction errors divided by the sum of squared deviations of the observed effects from their across-gene mean. Values can be negative. |
| `amplitude_ratio` | Euclidean norm of the prediction divided by the Euclidean norm of the observed effect. |

In the summary table, `stage` names the source fold table. `scored_targets` is the number of contributing targets, `expected_targets` is 1 for GSE90063 and 4 for GSE211862, and `finite_pearson` counts defined correlations. Fields beginning with `mean_` are arithmetic averages over the contributing targets. Pearson uses only defined values and is blank when none are defined. Each fold first receives its own RMSE and R² before averaging.

## Explicit baselines

| Method | Training estimate |
| --- | --- |
| `TrainMean` | Mean training effect over observed non-control conditions, weighting conditions equally. |
| `PartnerSubtraction` | Mean of the differences A+B minus B over observed partners. |
| `ObservedFewMean` | Training estimate from the measured target-only cells. Available only at the few10 budget. |
| `TripleMinusPair` | A+B+C minus B+C, averaged over available partner pairs. |
| `TripleCorrection` | For each available pair, combine the differences (A+B minus B) and (A+C minus C), then subtract (A+B+C minus B+C). |
| `Zero` | Zero predicted effect for every gene. |

The four-metric table retains the archived roles. `TrainMean`, `PartnerSubtraction` and `ObservedFewMean` carry `followup_baseline`. `TripleMinusPair`, `TripleCorrection` and `Zero` carry `additional_baseline` and give the same predictions under both budgets. Both Pearson fields are empty for `Zero` because its predictions are constant. Both R² fields are defined.

Effects use training controls matched by capture. When a capture lacks a complete subtraction path, the baseline uses estimates from training captures with a complete path.

## Reading the gene-level effects

Each gzip-compressed UTF-8 TSV represents one target. Its 2,000 rows are in the evaluation panel order for that target. `gene_index` is zero-based and `gene_symbol` is the corresponding symbol in the original prepared expression table. Panel selection uses the frozen ordered column indices into that table. Align genes by their symbols when comparing across targets. Within a target, use the row order directly.

The `observed_effect` column is the held-out target-only mean minus the training-control mean in the same capture, averaged across captures using held-out target-cell counts. Values are differences on the log1p(TP10K) scale. The remaining columns contain the predicted effects. Match `dataset` and `target` in the manifest, then use the exact `vector_column` of a score row. The five files contain all 526 published prediction columns. The SHA-256 digests cover each complete compressed file, including its gzip header.

中文读者可先查对应结果行的 `vector_column`，再按数据集与靶点打开相应压缩表。五个固定测试靶点均提供实测效应、基因名及各方法的逐基因预测。
