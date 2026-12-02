# 从训练数据重算 GSE90063 的 Stat3 零测折

以下命令均从仓库根目录执行。本折使用 GSM2396857 的小鼠骨髓来源树突状细胞，LPS 0 小时，7 个捕获批次。训练集含 4,435 个细胞，验证集含 929 个细胞，两者均有包含 Stat3 的组合扰动，Stat3 单扰动细胞数为 0。最终评分使用固定的 355 个 Stat3 单扰动细胞。这些细胞来自 1,174 个可用 Stat3 单扰动细胞中的预留子集。[GEO 原始样本](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2396857) · [固定行划分](../../protocol/splits/GSE90063_Stat3.tsv.gz) · [有序基因面板](../../protocol/panels/GSE90063_Stat3.tsv)

## 从训练均值重算搭档减法

```sh
python examples/stat3/partner_subtraction.py --output work/stat3/partner.tsv
```

此命令只需 Python 标准库，可离线运行。每个基因有 28 个 TRAIN 均值，覆盖 7 个批次与 4 个条件。每一列是该批次、该条件下细胞的平均表达。脚本在每个批次等权平均两条路径：`(Nfkb1+Stat3) − Nfkb1` 和 `(Stat1+Stat3) − Stat1`。七个批次按各自的固定测试细胞数加权。用于决定权重的是细胞数，目标单扰动的实测表达仅用于最终评分。测试真值为每个批次中实测目标单扰动均值减去同批次 TRAIN 对照均值，再按同组权重汇总。[训练均值](data/train_means.tsv.gz) · [各批次细胞数](data/capture_counts.tsv) · [评分真值](effects.tsv)

输出 TSV 含 2,000 个预测值及相应实测效应。固定折的 Pearson 为 0.152609，RMSE 为 0.074810，R² 为 −0.824649。此基线直接计算组均值差，无需迭代优化。

## 从 GEO 重新构建输入

历史实验在 Python 3.9.25、PyTorch 2.8.0+cu128 上运行。下面的依赖清单固定此适配器和所调用作者类的运行依赖；CUDA 环境可先安装 PyTorch 2.8.0 对应的 CUDA 构建。仅重建输入需要清单中的 NumPy 和 SciPy。[依赖版本](requirements-codex.txt)

```sh
python -m pip install -r examples/stat3/requirements-codex.txt
python examples/stat3/prepare_geo.py --work-dir work/stat3 --aggregates work/stat3/means
python examples/stat3/partner_subtraction.py --data work/stat3/means
```

准备脚本从 NCBI 下载 126,141,088 字节的原始压缩计数矩阵并核对 SHA-256。已有下载可在准备命令上指定 `--matrix <文件路径>`。脚本按分折表的零起始公开矩阵列号取 TRAIN/VAL 细胞，按基因面板的零起始行号取基因，使用全部 17,515 个基因的逐细胞文库大小计算 `log1p(10,000 × count / library_size)`。输出 `work/stat3/fit.npz` 含 TRAIN/VAL 表达值、条件、捕获批次、有序行号及基因标识符。可选的 `--aggregates` 输出同样的 28 列基线均值。评分直接使用随仓发布的测试效应。[GEO 原始计数矩阵](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2396nnn/GSM2396857/suppl/GSM2396857_dc_0hr.mtx.txt.gz)

## 用作者模型重新训练 CODEX

```sh
git clone https://github.com/sschrod/CODEX.git work/stat3/upstream
git -C work/stat3/upstream checkout --detach 0e5f8ff3b10d21b582cf91ea6cf5398fe8eeab99
python examples/stat3/run_codex.py --upstream work/stat3/upstream --fit-data work/stat3/fit.npz --out work/stat3/model --stage all
```

脚本直接加载固定提交的 `CODEXReconstruction` 类，并校验该类及其网络模块的源码哈希。模型源码由作者仓库提供，许可为 MIT，版权归 Stefan Schrod 所有。本仓库的适配脚本负责数据对接、训练、验证、模型选择和分批次评分。[作者代码和固定提交](https://github.com/sschrod/CODEX/tree/0e5f8ff3b10d21b582cf91ea6cf5398fe8eeab99) · [作者许可全文](https://github.com/sschrod/CODEX/blob/0e5f8ff3b10d21b582cf91ea6cf5398fe8eeab99/LICENSE) · [CODEX 论文](https://doi.org/10.1093/bioinformatics/btae261)

默认优先使用可用 CUDA 设备，可加 `--device cpu`。训练使用新输出目录。若将训练和评估分开，第一次运行使用 `--stage train`，完成后用同一输出目录运行 `--stage predict`。训练写出逐轮损失 `history.csv` 和验证最优权重 `best.pt`。评估写出逐基因 `predictions.tsv` 和 `metrics.json`。使用其他同构权重时可向预测命令传入 `--checkpoint <路径>`。权重通过本地训练产生，本仓库发布历史逐基因预测及训练记录。

模型将非对照 TRAIN 细胞分为 256 个细胞的整批次，每步重新随机抽取 256 个 TRAIN 对照。网络宽度为 512、128、64，dropout 为 0.1，关闭 batch normalization。训练损失为 GaussianNLL，Adam 学习率 0.001，权重衰减 0.000001，随机种子 1。验证只使用超过 30 个验证细胞的非对照条件，在每个条件的 TRAIN 内按相对 TRAIN 对照的绝对均值差选取前 20 个基因。对各条件的验证 Top-20 MSE 等权平均，取最小值对应的检查点。连续 50 轮无改善即停止，最多 1,000 轮。预测时向各批次 TRAIN 对照指定 Stat3，取模型均值通道减同批次 TRAIN 对照均值。该流程采用项目冻结的分折、TRAIN 内 Top-20 排名和固定的有序基因面板。

## 历史训练与复跑核验

![历史 CODEX 训练和验证损失](data/codex_loss.png)

历史单种子实验中训练负对数似然从 0.5115 降至第 110 轮的 0.1970。验证 Top-20 MSE 在第 60 轮最低（0.01758345），随后 50 轮均未刷新最低值。该检查点对固定测试集的 Pearson 为 0.496696，RMSE 为 0.070957，R² 为 −0.641560。相关系数反映跨基因效应的同向程度，负 R² 表示平方误差高于使用测试真值跨基因均值的参考预测。本折只有一个训练种子，无法估计多种子波动。[110 轮实测训练和验证损失](data/codex_history.csv)

封版时用 SHA-256 匹配的本地 GEO 压缩包重新准备输入，逐值核对了 4,435 × 2,000 个 TRAIN 值和 929 × 2,000 个验证值。两者与历史输入完全一致。重算第 60 轮检查点的验证 Top-20 MSE 为 0.017583446577191353。重新推理得到的 CODEX 效应与历史 2,000 个预测的最大绝对差小于 6 × 10⁻¹⁷；从 TRAIN 条件均值恢复的搭档减法预测差异小于 5 × 10⁻¹⁷。本次验证复用了历史环境和训练权重。全新环境安装及从随机初始化重新优化的数值一致性仍待验证。
