# Abeta42-Osteoarthritis

This repository contains R scripts for nine analyses of amyloid-β42 (Aβ42) and osteoarthritis (OA). The figures combine experimental measurements in chondrocytes, human cartilage proteomics, and public human and mouse transcriptomic datasets.

## Getting started

Run commands from the repository root, the directory containing `code/`, `data/`, and `results/`. Each numbered analysis runs independently. Analysis 08 has six ordered steps.

The [results folder](results/) contains the nine reference PDFs. To rerun a figure, use a **separate working copy** with an empty `results/` folder. This preserves the reference PDFs, including 06, which can overwrite an existing file. Scripts with `overwrite_outputs <- FALSE` protect existing files by default.

For a first run using only base R, open a fresh RStudio session in the working copy and run the following commands.

```r
stopifnot(file.exists("data/A-vs-B.all.annot.xls"))
source("code/05_Abeta42_cartilage_radar.R", encoding = "UTF-8")
```

The script writes `results/05_Abeta42_cartilage_radar.pdf`. Analysis 04 writes fresh online results to `comparison/` to keep them separate from the archived figure.

## Figure index

Select a number to open the reference PDF or use the last column to inspect the script.

| PDF | Analysis | Main input | Script |
|:--:|---|---|---|
| [01](results/01_Abeta42_ThT_log2FC_three_groups.pdf) | Aβ42 and thioflavin T (ThT) heatmap | Measurements embedded in the script | [Heatmap](code/01_Abeta42_ThT_heatmap.R) |
| [02](results/02_GSE114007_APP_PSEN1_BACE1_boxplot.pdf) | *APP*, *PSEN1* and *BACE1* in human cartilage | [GSE114007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114007) | [Boxplots](code/02_GSE114007_boxplot.R) |
| [03](results/03_SAA4_raincloud.pdf) | SAA4 protein abundance in human cartilage | `疾病差异分析.xlsx` | [Raincloud plot](code/03_SAA4_raincloud.R) |
| [04](results/04_KEGG_default.pdf) | KEGG pathways enriched among upregulated mouse genes | Mouse differential expression table and KEGG | [Sankey and bubble plot](code/04_KEGG_default.R) |
| [05](results/05_Abeta42_cartilage_radar.pdf) | Expression changes in 33 selected mouse genes | Mouse differential expression table | [Radar plots](code/05_Abeta42_cartilage_radar.R) |
| [06](results/06_Abeta42_TF_top15.pdf) | Top 15 upregulated transcription factors | Mouse differential expression table and local TF annotations | [FC heatmap](code/06_Abeta42_TF_top15.R) |
| [07](results/07_GSE168505_boxplot.pdf) | *APP*, *PSEN1* and *BACE1* in a second human cartilage cohort | [GSE168505](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168505) | [Boxplots](code/07_GSE168505_boxplot.R) |
| [08](results/08_GSE255460_dotplot.pdf) | Single-cell expression in three human cartilage groups | [GSE255460](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE255460) | [Single-cell workflow](code/08_GSE255460/) |
| [09](results/09_GSE147529_TPM_log2FC_dotplot.pdf) | Wild-type mouse cartilage after DMM or sham surgery | [GSE147529](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147529) | [TPM and fold-change dot plot](code/09_GSE147529_TPM_log2FC_dotplot.R) |

## Data and file locations

### Study data

Keep the original filenames and column headers. The study uses two source tables under `data/`.

| File | Contents and use |
|---|---|
| `data/疾病差异分析.xlsx` | Human proteomics workbook for 03. The first sheet contains `PG.Genes` and 55 sample columns per group, named `S1_Control` through `S55_Control` and `S1_injured` through `S55_injured`. |
| `data/A-vs-B.all.annot.xls` | Full mouse RNA-seq differential expression table for 04–06. The file contains 22,186 data rows in **tab-delimited text** despite the `.xls` extension. The 212-row filtered export is unsuitable for these scripts. |

**Analysis 06 requires a separate local annotation workbook.** The study-specific QuickGO annotation snapshot, `AB42_mouse_TF_identity.xlsx`, is not distributed with this repository. Place it beside the mouse table to rerun 06. The script reads `NCBI GeneID` and `核对结果` from the sheet `TF核对明细`. The two study tables alone cannot reproduce the original candidate list. The repository includes the reference heatmap for inspection.

### Public data

Download public data from the GEO records linked in the figure index. GEO files, single-cell objects and intermediate results are kept locally.

| ID | Local path | How to obtain the input |
|:--:|---|---|
| 02 | `data/GSE114007_raw_counts.xlsx` | The script downloads the raw count workbook if missing. |
| 07 | `data/GSE168505_osteoarthritis_matrix.tsv.gz` | The script downloads the processed expression matrix if missing. Keep it compressed. |
| 08 | `data/GSE255460/00.raw_data/GSE255460_RAW.tar` | Download the archive or set `download_raw <- TRUE` in the import script. |
| 09 | `data/GSE147529/GSE147529_RAW.tar` | Download the archive manually. The script also accepts extracted files under `data/GSE147529/GSE147529_RAW/`. |

## R environment

Use R 4.5.x as a starting point. Analyses 01 and 09 require Cairo graphics support, which can be checked with `capabilities("cairo")`. Install only the packages needed for the selected analysis.

| ID | Packages beyond the standard R installation |
|:--:|---|
| 01 | ComplexHeatmap, circlize |
| 02 | readxl, ggplot2, ggh4x, edgeR, limma, statmod |
| 03 | readxl, dplyr, tidyr, ggplot2, gghalves, ggsignif |
| 04 | clusterProfiler for online enrichment, readxl for optional archived results |
| 05, 07, 09 | None |
| 06 | Base R for the original annotation file, readxl for a re-saved workbook |
| 08 | Seurat v5, SeuratObject v5, Matrix, DoubletFinder, harmony, ggplot2, patchwork, ggrepel, scattermore |

Install Bioconductor packages with `BiocManager`. The following example covers analyses 01, 02 and 04.

```r
install.packages(c("BiocManager", "circlize", "readxl", "ggplot2", "ggh4x", "statmod"))
BiocManager::install(c("ComplexHeatmap", "edgeR", "limma", "clusterProfiler"),
                     ask = FALSE, update = FALSE)
```

For 03, the study workbook was checked with ggplot2 3.5.1 and gghalves 0.1.4. To reproduce this package combination, use a separate project library to avoid changing other analyses.

```r
install.packages(c("remotes", "readxl", "dplyr", "tidyr", "ggsignif"))
remotes::install_version("ggplot2", version = "3.5.1", upgrade = "never")
remotes::install_version("gghalves", version = "0.1.4", upgrade = "never")
```

## Analysis details

### 01 · Aβ42 and ThT

The script includes three measurements per condition for Ctrl, IL-1β and TNF-α. Each heatmap cell shows log₂(measurement / control mean). The control mean is calculated separately for each assay and sample fraction (supernatant or lysate).

### 02 and 07 · Human cartilage expression

Both analyses compare OA with non-OA cartilage. Each plot reports Benjamini–Hochberg (BH) adjusted P values across the three target genes. The expression scales and statistical models differ.

- **GSE114007** includes 18 non-OA and 20 OA samples. The script filters low-expression genes, applies TMM normalization and voom, and fits a limma model with sequencing platform and disease group. The plot shows platform-adjusted log₂ CPM. The results object also contains a separate FDR across all tested genes.
- **GSE168505** includes 3 non-OA and 4 OA samples. The script scales the deposited processed matrix to one million per sample using all rows, then applies log₂(x + 1). A two-sided permutation test compares mean log expression across all 35 group assignments.

### 03 · SAA4 protein abundance

The script selects the single SAA4 entry (P35542) and plots `Control` as NL and `injured` as L. All 55 values per group are available. The figure reports a two-sided, unpaired Wilcoxon rank-sum test with continuity correction (W = 812, P ≈ 2.86 × 10⁻⁵).

The workbook's SAA4 `Pvalue` (0.002557) agrees with an equal-variance two-sample t-test. The plotted P value is computed directly from the sample columns. The workbook contains matching sample numbers but no donor key. The unpaired analysis assumes independent observations. If both tissues came from the same donors, confirm the pairing from collection records and use a paired analysis.

### 04–06 · Mouse chondrocyte RNA-seq

Group A received TNF-α and group B received TNF-α + Aβ42. Positive log₂(B/A) values indicate higher expression in group B. Analyses 04 and 06 use the gene-level FDR supplied in the full study table.

- **04 — KEGG.** The online workflow selects 77 genes with nonzero total counts, log₂(B/A) > 1 and FDR < 0.05. It runs `enrichKEGG` for mouse (`mmu`) using NCBI Gene IDs and the default KEGG background. Pathways with both raw and BH-adjusted P < 0.05 are ranked by raw P value. The plot shows up to ten pathways. Each ribbon represents one gene–pathway association. Bubble position, size and color show GeneRatio, hit count and −log₁₀(adjusted P), respectively.
- **05 — Radar plots.** The profiles show log₂(B/A) for 33 prespecified genes, with A as the zero reference. The gene panels include genes that do not meet an FDR threshold of 0.05.
- **06 — Transcription factors.** The original annotation snapshot identifies 1,303 candidates with QuickGO support. Of these, 17 meet FDR < 0.05 and log₂(B/A) > 0. The heatmap shows the 15 largest fold changes on the linear scale, FC = B/A.

**Reproducing 04.** The included reference PDF shows the original KEGG analysis (N = 11,153). The script defaults to `analysis_mode <- "online"` for a fresh analysis using the full mouse study table. The output is `comparison/04_KEGG_default_online.pdf`. Of the 77 selected genes, the original analysis used 52 effective query genes and 11,153 background genes. A later run used 53 and 11,298, respectively. The top ten pathways and their contributing genes were unchanged, but GeneRatio and adjusted P values changed. Record the run date and the denominators printed in `kegg_04$summary` when comparing runs.

The optional `"archive"` mode requires the original `results/KEGG_upregulated.xlsx` and writes `results/04_KEGG_default.pdf`. It redraws the saved pathway statistics without querying KEGG. This optional workbook is not included in the repository. It contains only significant pathways and cannot reconstruct the complete historical enrichment test.

### 08 · Single-cell RNA-seq

Run the scripts in [code/08_GSE255460](code/08_GSE255460/) in the order below. Use a fresh R session for each step. The [QC script](code/08_GSE255460/02_quality_control.R) includes the installation command for the DoubletFinder revision used by the workflow.

| Step | Script | Purpose |
|---|---|---|
| 01 | [01_read_data.R](code/08_GSE255460/01_read_data.R) | Import 19 cartilage samples from 11 donors and create a sample manifest. |
| 02 | [02_quality_control.R](code/08_GSE255460/02_quality_control.R) | Retain cells with ≥400 detected genes, ≥2,000 UMIs and ≤10% mitochondrial counts, then remove predicted doublets per sample. |
| 03 | [03_Harmony_clustering.R](code/08_GSE255460/03_Harmony_clustering.R) | Run donor-level Harmony integration using PCs 1–20 and select clustering resolution 0.5. |
| 04A | [04A_cluster_markers.R](code/08_GSE255460/04A_cluster_markers.R) | Identify cluster markers and inspect the marker panels. |
| 04B | [04B_final_annotation.R](code/08_GSE255460/04B_final_annotation.R) | Apply the reviewed cell-type labels for clusters 0–12. Recheck marker support if clustering changes. |
| 05 | [05_gene_dotplot.R](code/08_GSE255460/05_gene_dotplot.R) | Plot *APP*, *PSEN1* and *BACE1* across Control, OA-NWB and OA-WB. |

The three groups comprise 3 control samples and paired non-weight-bearing (NWB) and weight-bearing (WB) samples from 8 OA donors. The dot plot pools all retained cells within each group. Dot size represents the percentage of cells with positive expression. Color represents the within-gene z-score of log-transformed group means, clipped to [−1, 1]. The reference PDF labels the color scale `avg.exp`. The script adds `(z-score)` to clarify the transformation. Samples with more cells contribute more to the group mean. This is a descriptive cell-level summary.

Step 05 can be run separately with `data/GSE255460/04_Annotation/04_GSE255460_annotated_final.rds`. It prints nine gene–group summaries and writes `results/08_GSE255460_dotplot.pdf`.

### 09 · Mouse cartilage after surgery

The script reads wild-type mouse cartilage profiles at 2 and 4 weeks after destabilization of the medial meniscus (DMM) or sham surgery. It uses GSM4432655, GSM4432656, GSM4432659 and GSM4432660, in that order.

Dot area represents log₂(TPM + 1). Color represents log₂(DMM TPM / same-week sham TPM), with the corresponding sham column set to zero. Each condition has one pooled profile, so the figure reports descriptive changes without significance tests.
