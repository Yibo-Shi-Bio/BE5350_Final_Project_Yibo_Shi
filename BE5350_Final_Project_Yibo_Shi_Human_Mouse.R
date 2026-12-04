## Project Name: BE5350 Final Project
## Creator: Yibo Shi
## Date of creation: 11/18/2026

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(purrr)
library(tibble)
library(AnnotationDbi)
library(org.Hs.eg.db)

## 1. Set the project directory ##
project_dir <- "D:/Yibo Main/BE5350 Final Project"
output_dir <- "D:/Yibo Main/BE5350 Final Project/results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

raw_dir <- file.path(project_dir, "data","raw")
list.files(raw_dir)

## 2. Extract the reads files to the project directory ##
counts_dir <- file.path(project_dir, "data", "counts")
dir.create(counts_dir, recursive = TRUE, showWarnings = FALSE)

untar(
  file.path(raw_dir, "GSE175759_RAW.tar"),
  exdir = counts_dir
)

sample_files <- list.files(
  counts_dir, 
  pattern = "\\.txt\\.gz$", 
  full.names = TRUE
)

length(sample_files)
head(basename(sample_files))


## 2.1 Read the mouse expression table ##
mouse_data <- read.delim(
  gzfile(file.path(raw_dir, "GSE287800_gene_expression.txt.gz")),
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

## 3. Create a table contains gene_ids with the reads. 
count_tables <- lapply(
  sample_files,
  read.delim,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

sample_ids <- sub("_.*$", "", basename(sample_files))
gene_ids <- count_tables[[1]]$id

count_matrix <- do.call(
  cbind, 
  lapply(count_tables, function(x) {
    x[[2]][match(gene_ids, x$id)]
  })
)

rownames(count_matrix) <- gene_ids
colnames(count_matrix) <- sample_ids

## 4. Read the metadata files ##
metadata <- readLines(
  gzfile(file.path(raw_dir, "GSE175759_series_matrix.txt.gz"))
)

sample <- grep(
  '^!Sample_(title|geo_accession|characteristics_ch1)\\t', 
  metadata, 
  value = TRUE
)

length(sample)
sample

## 5. Process the metadata information ##
title_line <- grep("^!Sample_title\t", metadata, value = TRUE)
id_line <- grep("^!Sample_geo_accession\t", metadata, value = TRUE)
diagnosis_line <- grep(
  '^!Sample_characteristics_ch1\t"diagnosis:',
  metadata,
  value = TRUE
)
outlier_line <- grep(
  '^!Sample_characteristics_ch1\t"technical outlier:',
  metadata, 
  value = TRUE
)

sample_titles <- strsplit(title_line, "\t")[[1]][-1]
geo_ids <- strsplit(id_line, "\t")[[1]][-1]
diagnoses <- strsplit(diagnosis_line, "\t")[[1]][-1]
outlier_labels <- strsplit(outlier_line, "\t")[[1]][-1]

sample_titles <- gsub('"', "", sample_titles)
geo_ids <- gsub('"', "", geo_ids)
diagnoses <- gsub('"', "", diagnoses)
diagnoses <- sub("^diagnosis: ", "", diagnoses)
outlier_labels <- gsub('"', "", outlier_labels)
outlier_labels <- sub("^technical outlier: ", "", outlier_labels)

lengths(list(
  sample_id = geo_ids, 
  title = sample_titles, 
  diagnosis = diagnoses,
  technical_outlier = outlier_labels)
)

## 6. Generate the table and count number of different diagnosis##
sample_info <- data.frame(
  sample_id = geo_ids, 
  title = sample_titles, 
  diagnosis = diagnoses,
  technical_outlier = outlier_labels, 
  stringsAsFactors = FALSE
) %>% 
  dplyr::arrange(match(sample_id, colnames(count_matrix)))

rownames(sample_info) <- sample_info$sample_id

diagnosis_count <- sample_info %>% dplyr::count(diagnosis, name = "number of diagnosis")


## 6.1 Prepare the mouse sample information ##
mouse_sample_info <- data.frame(
  sample_id = c(paste0("Control-", 1:4), paste0("Model-", 1:4)),
  geo_accession = paste0("GSM", 8751559:8751566),
  diagnosis = factor(
    c(rep("Control", 4), rep("Model", 4)),
    levels = c("Control", "Model")
  )
)
rownames(mouse_sample_info) <- mouse_sample_info$sample_id

## 7. Pick up IgAN and Control for future analysis ## 
igan_control <- sample_info %>%
  dplyr::filter(
    diagnosis %in% c("IgAN", "Control"),
    technical_outlier == "No"
  )

igan_control_counts <- count_matrix[, igan_control$sample_id, drop = FALSE]

## 8. QC the library ##
plot_data <- igan_control
plot_data$total_counts <- colSums(
  igan_control_counts[, plot_data$sample_id, drop = FALSE]
) 
detected_genes = colSums(igan_control_counts > 0)

IgAN_Control_Library_Plot <- ggplot(
  plot_data,
  aes(x = diagnosis, y = total_counts / 1e6)
) +
  geom_boxplot(
    width = 0.45,
    coef = 1.5,
    outlier.shape = NA,
    color = "black",
    fill = "white",
    linewidth = 0.45
  ) +
  geom_point(
    aes(color = diagnosis),
    position = position_jitter(width = 0.10, height = 0),
    size = 2,
    alpha = 0.85
  ) +
  scale_color_manual(
    values = c("Control" = "black", "IgAN" = "orange")
  ) + 
  labs(
    x = "Sample Group",
    y = "Gene-assigned counts (millions)",
    title = "Library size for IgAN and Control", 
    color = "Diagnosis"
  ) + 
  theme_classic()

print(IgAN_Control_Library_Plot)


## 9. Prepare the DESeq2 inputs ## 
rownames(igan_control) <- igan_control$sample_id

igan_control$diagnosis <- factor(
  igan_control$diagnosis, 
  levels = c("Control", "IgAN")
)

table(igan_control$diagnosis)

## 9.1 Prepare the mouse count matrix ##
# Select raw count columns, not the FPKM columns.
mouse_counts <- as.matrix(mouse_data[, paste0(mouse_sample_info$sample_id, "_count")])
rownames(mouse_counts) <- mouse_data$gene_id
colnames(mouse_counts) <- mouse_sample_info$sample_id

## 10. Create the DESeq2 object ##
dds <- DESeqDataSetFromMatrix(
  countData = igan_control_counts, 
  colData = igan_control, 
  design= ~diagnosis
)

dds <- DESeq(dds)

dds

## 10.1 Fit DESeq2 for the mouse model versus control ##
dds_mouse <- DESeqDataSetFromMatrix(
  countData = mouse_counts,
  colData = mouse_sample_info,
  design = ~ diagnosis
)

dds_mouse <- DESeq(dds_mouse)

## 11. Match the gene_ids with gene names ##
gene_annotation <- data.frame(
  gene_id = rownames(count_matrix),
  stringsAsFactors = FALSE
)

annotation_ids <- sub("\\.[0-9]+$", "", gene_annotation$gene_id)

symbol_map <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = unique(annotation_ids),
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "asNA"
)

gene_annotation$gene_symbol <- unname(symbol_map[annotation_ids])

head(gene_annotation)

## 11.1 Match mouse gene IDs with gene names ##
mouse_annotation <- mouse_data %>%
  dplyr::select(gene_id, gene_symbol = gene_name)

## 12. Prepare the Volvano plot data ##
res <- results(
  dds,
  contrast = c("diagnosis", "IgAN", "Control"),
  alpha = 0.05
)

volcano_data <- as.data.frame(res) %>%
  tibble::rownames_to_column("gene_id") %>%
  dplyr::filter(
    !is.na(padj),
    is.finite(log2FoldChange)
  ) %>%
  dplyr::mutate(
    # Prevent infinite values if an adjusted p-value is zero
    neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
    status = dplyr::case_when(
      padj < 0.05 & log2FoldChange >= 1  ~ "Higher in IgAN",
      padj < 0.05 & log2FoldChange <= -1 ~ "Lower in IgAN",
      TRUE ~ "Below thresholds"
    )
  )

volcano_data <- volcano_data %>%
  dplyr::select(-dplyr::any_of(c("gene_symbol", "gene_label"))) %>%
  dplyr::left_join(gene_annotation, by = "gene_id") %>%
  dplyr::mutate(
    gene_label = dplyr::coalesce(gene_symbol, gene_id)
  )

## 12.1 Prepare the mouse volcano plot data ##
res_mouse <- results(
  dds_mouse,
  contrast = c("diagnosis", "Model", "Control"),
  alpha = 0.05
)

mouse_results <- as.data.frame(res_mouse) %>%
  tibble::rownames_to_column("gene_id") %>%
  dplyr::left_join(mouse_annotation, by = "gene_id")

mouse_volcano_data <- mouse_results %>%
  dplyr::filter(!is.na(padj), is.finite(log2FoldChange)) %>%
  dplyr::mutate(
    neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
    status = dplyr::case_when(
      padj < 0.05 & log2FoldChange >= 1 ~ "Higher in model",
      padj < 0.05 & log2FoldChange <= -1 ~ "Lower in model",
      TRUE ~ "Below thresholds"
    ),
    gene_label = dplyr::coalesce(dplyr::na_if(gene_symbol, ""), gene_id)
  )

## 13. Generate volcano plot ##
IgAN_Control_Volcano <- ggplot(
  volcano_data,
  aes(x = log2FoldChange, y = neg_log10_padj)
) +
  geom_point(aes(color = status), size = 1.5, alpha = 0.6) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey50"
  ) +
  scale_color_manual(
    values = c(
      "Higher in IgAN" = "orange",
      "Lower in IgAN" = "blue",
      "Below thresholds" = "grey75"
    )
  ) +
  labs(
    title = "IgAN versus Control",
    x = "Log2 fold change (IgAN / Control)",
    y = "-Log10 adjusted p-value",
    color = NULL
  ) +
  theme_classic()

top_genes <- volcano_data %>%
  dplyr::filter(status %in% c("Higher in IgAN", "Lower in IgAN")) %>%
  dplyr::group_by(status) %>%
  dplyr::slice_min(order_by = padj, n = 5, with_ties = FALSE) %>%
  dplyr::ungroup()

IgAN_Control_Volcano <- IgAN_Control_Volcano +
  ggrepel::geom_text_repel(
    data = top_genes,
    aes(label = gene_label),
    size = 3,
    box.padding = 0.5,
    point.padding = 0.3,
    max.overlaps = Inf,
    seed = 5350
  )

print(IgAN_Control_Volcano)

## 13.1 Generate the annotated mouse volcano plot ##
mouse_top_genes <- mouse_volcano_data %>%
  dplyr::filter(status != "Below thresholds") %>%
  dplyr::group_by(status) %>%
  dplyr::slice_min(order_by = padj, n = 5, with_ties = FALSE) %>%
  dplyr::ungroup()

Mouse_Control_Volcano <- ggplot(
  mouse_volcano_data,
  aes(x = log2FoldChange, y = neg_log10_padj)
) +
  geom_point(aes(color = status), size = 1.5, alpha = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c(
    "Higher in model" = "orange", "Lower in model" = "blue",
    "Below thresholds" = "grey75"
  )) +
  ggrepel::geom_text_repel(
    data = mouse_top_genes, aes(label = gene_label), size = 3,
    box.padding = 0.5, point.padding = 0.3, max.overlaps = Inf, seed = 5350
  ) +
  labs(
    title = "Mouse model versus Control",
    x = "Log2 fold change (Model / Control)",
    y = "-Log10 adjusted p-value", color = NULL
  ) +
  theme_classic()

print(Mouse_Control_Volcano)

## 13.2 List the five labeled genes in each direction for human and mouse ##
labeled_genes <- dplyr::bind_rows(
  Human = top_genes,
  Mouse = mouse_top_genes,
  .id = "species"
) %>%
  dplyr::select(
    species, direction = status, gene_id, gene_symbol, log2FoldChange, padj
  ) %>%
  dplyr::arrange(species, direction, padj)

print(tibble::as_tibble(labeled_genes), n = Inf, width = Inf)

## 14. Export the plot to output_dir ##
ggsave(
  filename = file.path(output_dir, "IgAN_Control_Volcano_Human.png"),
  plot = IgAN_Control_Volcano,
  width = 8,
  height = 6,
  dpi = 1000
)

ggsave(
  filename = file.path(output_dir, "IgAN_Control_Volcano_Mouse.png"),
  plot = Mouse_Control_Volcano,
  width = 8,
  height = 6,
  dpi = 1000
)

write.csv(
  labeled_genes,
  file = file.path(output_dir, "Human_Mouse_Top5_Up_Down.csv"),
  row.names = FALSE
)

write.csv(volcano_data, file.path(output_dir, "Human_volcano_data.csv"), row.names = FALSE)
write.csv(mouse_volcano_data, file.path(output_dir, "Mouse_volcano_data.csv"), row.names = FALSE)

## 15. Match human and mouse genes by symbol and export shared changes ##
read_volcano_hits <- function(filename) {
  x <- read.csv(file.path(output_dir, filename), stringsAsFactors = FALSE)
  x$gene_symbol <- trimws(x$gene_symbol)
  
  # Apply the same thresholds used in the volcano plots.
  x <- subset(
    x,
    !is.na(gene_symbol) & nzchar(gene_symbol) &
      is.finite(padj) & padj < 0.05 &
      is.finite(log2FoldChange) & abs(log2FoldChange) >= 1
  )
  
  # Use uppercase for matching and preserve the original symbols for display.
  x$symbol_key <- toupper(x$gene_symbol)
  x$direction <- ifelse(x$log2FoldChange > 0, "Up", "Down")
  
  x[c("symbol_key", "direction", "gene_symbol", "gene_id", "log2FoldChange", "padj")]
}

human_hits <- read_volcano_hits("Human_volcano_data.csv")
mouse_hits <- read_volcano_hits("Mouse_volcano_data.csv")

# A row is retained only when both the symbol and the direction match.
shared_genes <- merge(
  human_hits,
  mouse_hits,
  by = c("symbol_key", "direction"),
  suffixes = c("_human", "_mouse")
)

# List shared increases first, then shared decreases, alphabetically within each.
shared_genes <- shared_genes[
  order(shared_genes$direction != "Up", shared_genes$symbol_key),
  c("direction", "gene_symbol_human", "gene_symbol_mouse",
    "log2FoldChange_human", "log2FoldChange_mouse",
    "padj_human", "padj_mouse", "gene_id_human", "gene_id_mouse")
]

print(table(shared_genes$direction))

write.csv(
  shared_genes,
  file.path(output_dir, "Human_Mouse_shared_by_symbol.csv"),
  row.names = FALSE
)