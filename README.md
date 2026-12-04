# BE5350 Final Project: shared kidney gene changes in human IgAN and mouse nephritis

Author: Yibo Shi

This repository contains the R script, input data, and results for my BE5350 final project. The script compares kidney gene expression in two public RNA-seq datasets:

- human IgA nephropathy (IgAN) versus control (GSE175759)
- mouse nephritis model versus control (GSE287800)

It fits a separate DESeq2 model for each species, makes one volcano plot per species, and then matches genes that change in the same direction in both species. Figure 1 in the write-up comes from that shared-gene list.

## Repository structure

```
BE5350_Final_Project_Yibo_Shi/
├── BE5350_Final_Project_Yibo_Shi_Human_Mouse.R   # the full analysis, sections 1–15
├── README.md
├── data/
│   ├── raw/                                     # files downloaded from GEO (kept compressed)
│   │   ├── GSE175759_RAW.tar
│   │   ├── GSE175759_series_matrix.txt.gz
│   │   └── GSE287800_gene_expression.txt.gz
│   └── counts/                                  # 90 per-sample human count files extracted from GSE175759_RAW.tar
└── results/                                     # outputs written by the script
```

## Where the data came from

Both datasets are public on NCBI GEO. The downloaded files are already included in `data/raw/`, so no download is needed to run the script.

| Dataset | Source | Description | Files used |
| --- | --- | --- | --- |
| GSE175759 | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175759 | Human microdissected tubulointerstitium, 90 samples. Park et al., *J Cell Mol Med* 2022, doi.org/10.1111/jcmm.17340 | `GSE175759_RAW.tar` (raw counts per sample), `GSE175759_series_matrix.txt.gz` (sample metadata) |
| GSE287800 | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287800 | Mouse whole kidney, 4 BSA nephritis model and 4 control BALB/c mice at 24 weeks. Zhou et al., *Research* 2025, doi.org/10.34133/research.0954 | `GSE287800_gene_expression.txt.gz` (gene IDs, gene names, raw counts) |

| File | What the script reads |
| --- | --- |
| `GSE175759_RAW.tar` | Human gene counts. The script extracts the per-sample files into `data/counts/`. |
| `GSE175759_series_matrix.txt.gz` | Human sample IDs, diagnoses, and technical-outlier flags. The script keeps IgAN and control samples marked `technical outlier: No` (43 IgAN, 22 control). |
| `GSE287800_gene_expression.txt.gz` | Mouse gene IDs, gene names, and raw counts for four model samples and four controls. The script reads the columns ending in `_count`, not the FPKM columns. |

## How to run

1. Install the R packages once if needed.

   ```r
   install.packages(c("BiocManager", "ggplot2", "ggrepel", "dplyr", "purrr", "tibble"))
   BiocManager::install(c("DESeq2", "AnnotationDbi", "org.Hs.eg.db"))
   ```

2. Clone this repository.

   ```
   git clone https://github.com/Yibo-Shi-Bio/BE5350_Final_Project_Yibo_Shi.git
   ```

3. Open `BE5350_Final_Project_Yibo_Shi_Human_Mouse.R` in RStudio. In section 1, set `project_dir` to the folder where you cloned this repository, and set `output_dir <- file.path(project_dir, "results")`.

4. Click **Source** to run the whole script from top to bottom. It shows a human library-size plot and the two volcano plots, and writes all outputs to `results/`.

## What each part of the script does

| Sections | Step |
| --- | --- |
| 1–3 | Set folders, extract the human count files, read the mouse table, and build the human count matrix. |
| 4–7 | Read the human GEO metadata, remove technical outliers, and keep the IgAN and control samples. Set up the mouse sample table. |
| 8 | Plot human library sizes as a quality check. |
| 9–10.1 | Build the DESeq2 objects and fit one model per species (disease versus its own controls). |
| 11–11.1 | Add gene symbols: human symbols from `org.Hs.eg.db`, mouse symbols from the expression file. |
| 12–13.2 | Label genes as higher, lower, or below thresholds (BH-adjusted p < 0.05 and \|log2 fold change\| ≥ 1), draw the volcano plots, and list the top five labeled genes in each direction. |
| 14 | Save the plots and the volcano data tables. |
| 15 | Match human and mouse genes by symbol (case-insensitive) and keep pairs that change in the same direction in both species. |

## Outputs

| File in `results/` | Contents |
| --- | --- |
| `IgAN_Control_Volcano_Human.png` | Human IgAN versus control volcano plot. |
| `IgAN_Control_Volcano_Mouse.png` | Mouse nephritis model versus control volcano plot. |
| `Human_volcano_data.csv` | One row per human gene with an adjusted p-value: gene ID, symbol, log2 fold change, `padj`, and `status` (higher, lower, or below thresholds). |
| `Mouse_volcano_data.csv` | The same table for the mouse comparison. |
| `Human_Mouse_Top5_Up_Down.csv` | The genes labeled on the two plots, up to five per direction per species, ranked by adjusted p-value. |
| `Human_Mouse_shared_by_symbol.csv` | Genes that pass both thresholds in both species and change in the same `direction` (Up or Down), with each species' symbol, log2 fold change, `padj`, and gene ID. Contains 26 Up and 5 Down pairs. |

In each plot, orange marks higher expression relative to that species' controls and blue marks lower expression. Both colors require a Benjamini–Hochberg adjusted p-value below 0.05 and an absolute log2 fold change of at least 1. Other genes are gray.

## Figure 1 in the write-up

Figure 1 (21 pairs higher in both species, 6 pairs lower in both) is built from `Human_Mouse_shared_by_symbol.csv` with two changes made by hand:

1. Five antibody genes were removed: IGHG1/Ighg1, IGHG3/Ighg3, IGHV1-18/Ighv1-18, IGHV2-5/Ighv2-5, and IGLC3/Iglc3. They share names across species, but mouse and human antibody genes evolved separately, so they are not true counterparts. IGHM/Ighm was kept because it is a one-to-one match between human and mouse.
2. CCN1/Cyr61 was added to the lower-in-both group. Human CCN1 and mouse Cyr61 are the same gene under different names, so symbol matching cannot pair them. Its values come from `Human_volcano_data.csv` (CCN1, log2 fold change −2.58) and `Mouse_volcano_data.csv` (Cyr61, log2 fold change −1.44), and it passes both thresholds in both species.

All values in Figure 1 are the log2 fold changes in these result files.
