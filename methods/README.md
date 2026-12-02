# Methods and eligibility

The catalog covers 83 papers across eight groups. Each candidate had ten possible screening evaluations across five targets and two budgets. Forty papers contributed 351 eligible evaluations. Thirty-two papers have all ten, five have only the five few-measurement evaluations, and three have only the two Stat3 evaluations. Forty-three candidates have zero eligible records.

## Files and columns

| File | Fields | Meaning |
| --- | --- | --- |
| [catalog.tsv](catalog.tsv) | `paper_id`, `method`, `group` | Stable benchmark identifier, preferred display name and literature group. An identifier beginning with `n` or `o` preserves the original catalog numbering. |
| | `paper_title`, `venue`, `paper_url` | Publication title, recorded venue and year, and public source. |
| | `paper_summary_zh`, `implementation_zh` | Project-authored Chinese summary of the paper and description of the implementation assessed. |
| | `input_output_or_scope_zh`, `adaptation_zh` | Inputs and outputs or evaluation scope, followed by the changes made for this task or the reason a candidate was excluded. |
| | `training_validation_zh`, `limitations_zh` | Training, model selection, split usage and method-specific limits. |
| | `gse90063_zero`, `gse90063_few10`, `gse211862_zero`, `gse211862_few10` | Eligible target counts for each dataset and training budget. Denominators are 1, 1, 4 and 4. |
| | `screening_records`, `coverage_zh` | Sum of the four coverage counts and a note on accepted, exploratory or missing evaluations. |
| [screening_exclusions.tsv](screening_exclusions.tsv) | `paper_id`, `method`, `dataset`, `target`, `budget`, `disposition`, `reason` | One row for each excluded candidate setting, with its recorded disposition and eligibility criterion in Chinese. |
| [upstream.tsv](upstream.tsv) | `paper_id`, `method`, `upstream_url`, `revision` | Public repository, package page or documentation recorded during implementation or eligibility review. A revision identifies an inspected upstream commit or package version when available. |

The [screening table](../results/screening.tsv) and the 479 exclusion rows account for all 830 candidate settings. Among the exclusions, 106 settings had exploratory fits removed after eligibility review, eight had an input audit only, and two produced a supplemental measurement using construct expression. For the remaining 363, the audit found no frozen prediction for that setting. A blank score must never be substituted for these excluded settings.

Join the tables by `paper_id`. The follow-up display name `PerturBench LatentAdditive` identifies the branch tested under catalog entry `n4`. Upstream links can also refer to repositories inspected for methods that were excluded. An empty revision means the upstream link was recorded without a pinned snapshot. Every catalog entry has a paper link.

中文读者可按方法编号关联目录、排除清单和结果。目录的适配说明、实现性质、选模规则及适用边界均为中文。固定测试预测见 [results](../results/README.md)。
