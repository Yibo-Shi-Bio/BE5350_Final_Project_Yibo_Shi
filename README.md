# BE5350 final project RNA-seq analysis

`BE5350_Final_Project_Yibo_Shi_Human_Mouse.R` compares kidney gene expression in two datasets. It fits separate DESeq2 models for human IgA nephropathy (IgAN) versus control (GSE175759) and mouse nephritis model versus control (GSE287800). It exports one volcano plot per species and the data behind each plot.

## Input files

Place these files in `data/raw/` inside the project folder. Leave them compressed.

| File | What the script reads |
| --- | --- |
| `GSE175759_RAW.tar` | Human gene counts. The script extracts the per-sample files into `data/counts/`. |
| `GSE175759_series_matrix.txt.gz` | Human sample IDs, diagnoses, and technical-outlier flags. The script keeps IgAN and control samples marked `technical outlier: No`. |
| `GSE287800_gene_expression.txt.gz` | Mouse gene IDs, gene names, and raw counts for four model samples and four controls. The script reads the columns ending in `_count`. |

## Run the script

1. Install the R packages once if needed.

   ```r
   install.packages(c("BiocManager", "ggplot2", "ggrepel", "dplyr", "purrr", "tibble"))
   BiocManager::install(c("DESeq2", "AnnotationDbi", "org.Hs.eg.db"))
   ```

2. Open the script in RStudio. If `biomaRt` is absent, comment out the unused `library(biomaRt)` line at the top. The script gets human gene symbols from `org.Hs.eg.db` and mouse gene symbols from the expression file.

3. In section 1, set `project_dir` to the folder containing `data/` and set `output_dir <- file.path(project_dir, "results")`. Click **Source**. The script creates the output folder and displays a human library-size plot before generating the volcano plots.

## Outputs

| File in `results/` | Contents |
| --- | --- |
| `IgAN_Control_Volcano_Human.png` | Human IgAN versus control volcano plot. |
| `IgAN_Control_Volcano_Mouse.png` | Mouse nephritis model versus control volcano plot. |
| `Human_volcano_data.csv` | One row per gene plotted in the human comparison, including the gene ID, symbol, log2 fold change, adjusted p-value (`padj`), and `status`. |
| `Mouse_volcano_data.csv` | The corresponding gene-level data for the mouse comparison. |
| `Human_Mouse_Top5_Up_Down.csv` | The genes labeled on the two plots, with up to five per direction per species, ranked by adjusted p-value. |

In each plot, orange marks higher expression relative to that species’ controls (log2 fold change ≥ 1), and blue marks lower expression (log2 fold change ≤ −1). Both groups require a Benjamini–Hochberg adjusted p-value below 0.05. Other plotted genes are gray.

## Shared-gene table in the write-up

Figure 1 in `Final_Writeup_Shared_Genes.docx` presents 20 human–mouse gene pairs with higher expression in both datasets and 6 with lower expression in both. The table is assembled separately in Word.

To rebuild it, start with `Human_volcano_data.csv` and `Mouse_volcano_data.csv`. Filter the `status` column in each file and compare higher-expression genes with higher-expression genes, then lower with lower. Verify each human–mouse pair as a one-to-one ortholog using Ensembl release 115, the reference used for Figure 1. Symbols can differ even for a verified pair. For example, human `CCN1` appears as `Cyr61` in the mouse dataset. Enter the confirmed pairs in Word under their shared direction.
