# 十种方法的复评实验

| 实验 | 预测任务 | 结果页 |
| --- | --- | --- |
| GSE90063 · Perturb-seq | 从组合敲除条件恢复 Stat3 单独敲除的表达效应 | [Stat3 的两档结果和基线](GSE90063.md) |
| GSE211862 · Collide-seq | 分别恢复 Ascl1、Hnf1a、Myod1、Pou5f1 单独诱导的表达效应 | [四靶合并 ATE、基线与逐靶数据](GSE211862.md) |

每种方法有 5 个靶点 × 2 档训练预算的成绩。两个结果页展示复评表中标记为 `followup_fit` 的 100 条记录，另列同场比较使用的三种显式基线。CODEX 和 GEARS 在原表中另有 20 条历史参考记录，标记为 `reused_reference`。需要按基因复算时，从结果行的 `vector_column` 找到对应向量表的列，与该表的 `observed_effect` 比较。[复评原表](../results/reevaluation.tsv) · [评分字段](../results/README.md) · [逐基因向量索引](../results/vectors/manifest.tsv)

## 这些方法怎样接入任务

| 复评方法 | 在本实验中的实现 |
| --- | --- |
| CellCap | 用作者的 CellCapModel 拟合计数和多靶设计，再用同批训练对照的潜变量分别生成单靶与对照表达。 |
| CRADLE-VAE | 用作者模型拟合组合剂量、计数与质控标记，以相同条件和捕获中的训练细胞构建反事实参考。 |
| Janossy Pooling | 调用作者的 LSTM 分支，训练时随机排列靶点，预测时对各排列的多基因输出取均值。 |
| NAM | 将作者的 TensorFlow 结构与损失移植到 PyTorch。每个靶点对应一个二元特征子网，各子网输出相加以拟合条件均值效应。 |
| PerturBench LatentAdditive | 用 PerturBench 的 LatentAdditive 分支和本地训练、评分程序，将同捕获对照与处理细胞人工配对以拟合处理表达。 |
| SAMS-VAE | 用作者模型及原生 ELBO 拟合多靶剂量和基因计数，使用相同基底抽样分别生成单靶和对照。 |
| scDisInFact | 每个靶点作为独立二元条件，捕获批次作为协变量。调用作者双阶段训练和 `predict_counts` 计算效应。 |
| scLAMBDA | 输入对照中心化的 RNA 和靶点嵌入之和。人类 GenePT 向量经小鼠同源映射后用于预测。 |
| Scouter | 将同源映射后的人类 GenePT 向量作为固定输入，配合同批训练对照表达，通过作者的 ScouterModel 预测。 |
| Set Transformer | 用作者的自注意力和注意力池化模块编码靶点集合，将读出层扩为 2,000 基因，以训练条件的均值效应监督。 |

各方法的训练预算、输入先验与选模指标有所不同。部分设置沿用已早停权重或从已核验的检查点续训。按方法编号可查到具体设置、论文及上游版本。[中文实现和训练记录](../methods/catalog.tsv) · [上游仓库及版本](../methods/upstream.tsv)
