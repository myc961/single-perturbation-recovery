# Data sources

The two studies measured mouse cells (NCBI Taxonomy 10090). The split tables preserve the cell barcodes and technical capture names in the depositors’ files. Download the source files by their exact names in the data inventory. Each entry gives an HTTPS download URL, byte count and SHA-256 of the compressed file. [Source file inventory](sources.json)

## GSE90063 · Perturb-seq

Use the unstimulated, 0-hour mouse bone-marrow-derived dendritic cell sample **GSM2396857**. Its Matrix Market count matrix has 17,515 gene rows and 33,063 cell columns. Two accompanying CSV files give the ordered gene and cell labels. The fourth file, `GSM2396857_dc_0hr_cbc_gbc_dict.csv.gz`, contains the authors’ guide-to-cell calls. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90063) · [Sample and four input files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2396857) · [Dixit et al., Cell (2016)](https://doi.org/10.1016/j.cell.2016.11.038)

Retain cells with at least one assigned guide and with biological targets drawn entirely from `Nfkb1`, `Stat1` and `Stat3`. Collapse repeated guides against the same target. `MouseNTC` guides contribute no biological target. Cells with only such guides form the control. This retains 7,543 cells from seven captures. The suffix after the barcode’s first underscore identifies its capture. The case withholds the exact `Stat3` single condition while retaining eligible combinations containing `Stat3`.

## GSE211862 · Collide-seq

Use `GSE211862_ascl1_hnf1a_myod1_oct4_replicate1.h5ad.gz`, from the mouse embryonic fibroblast reprogramming study. This file contains 16,631 cells and 22,597 endogenous genes in `raw/X`. Use the supplied cell identifiers at `obs/index`, gene names at `raw/var/_index` and the annotations `obs/batch`, `obs/time` and `obs/inferred_category_real`. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE211862) · [Replicate 1 H5AD](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE211nnn/GSE211862/suppl/GSE211862_ascl1_hnf1a_myod1_oct4_replicate1.h5ad.gz) · [Hersbach et al., Molecular Systems Biology (2022)](https://doi.org/10.15252/msb.202211129)

Select replicate 1 at 48 hours and exclude `0) untransfected`. All 7,929 selected cells have capture `MUC13774`. Each condition lists the induced biological factors among `Ascl1`, `Hnf1a`, `Myod1` and `Pou5f1` (Oct4). The reporters AcGFP1, DsRed and EBFP2 contribute no biological factors. The 605 reporter-only cells form the control. Each of the four folds withholds one exact single-factor condition. The same cells recur across the four folds. Each fold assigns its own training roles and selects its own gene panel.

## Expression values used for scoring

For each panel gene, calculate `ln(1 + 10000 × gene_count / library_total)` for each cell before averaging cells. The definition of `library_total` depends on the dataset.

| Dataset | Panel selection from zero-budget training cells | Denominator for scored expression |
| --- | --- | --- |
| GSE90063 | Place the three biological targets first, then fill the 2,000-gene panel by decreasing variance of full-library normalized log expression. | Sum across all 17,515 source genes in the cell. |
| GSE211862 | For each fold, rank by variance of full-library normalized log expression across 22,597 endogenous genes and take the first 2,000. | Sum across exactly the 2,000 genes in that fold’s released panel. |

Use the frozen panel order for both budgets. Index the public count matrix with `source_row` and `source_gene_index` as specified in the split documentation. [Cell and gene tables](../protocol/README.md)
