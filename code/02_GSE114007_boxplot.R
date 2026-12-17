# ============================================================
# GSE114007: APP, PSEN1 and BACE1 expression in human cartilage
# Raw counts -> filterByExpr -> TMM -> voom -> limma
# Model: ~ Platform + Group (OA vs Normal)
# Plot: platform-adjusted log2 CPM; BH q across 3 target genes
# Run from the repository root: Rscript code/02_GSE114007_boxplot.R
# ============================================================

# Run from the project root or code/. Keep the archived figure unless explicitly replaced.
overwrite_outputs <- FALSE
root <- getwd()
if (tolower(basename(root)) == "code") root <- dirname(root)
output_dir <- file.path(root, "results")
output_file <- file.path(output_dir, "02_GSE114007_APP_PSEN1_BACE1_boxplot.pdf")
if (file.exists(output_file) && !isTRUE(overwrite_outputs))
  stop("PDF exists. Set overwrite_outputs to TRUE to replace it: ", output_file)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(output_dir)) stop("Cannot create directory: ", output_dir)

data_dir <- file.path(root, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(data_dir)) stop("Cannot create directory: ", data_dir)

# statmod is used by limma::eBayes(robust = TRUE).
# CRAN: install.packages(c("readxl", "ggplot2", "ggh4x", "statmod"))
# Bioconductor: BiocManager::install(c("edgeR", "limma"))
packages <- c("readxl", "ggplot2", "ggh4x", "edgeR", "limma", "statmod")
missing_packages <- packages[!vapply(packages, requireNamespace,
                                    logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install the required packages: ", paste(missing_packages, collapse = ", "))
}

genes <- c("APP", "PSEN1", "BACE1")
group_colors <- c("Non-OA" = "#6B9FD2", "OA" = "#E58B8E")
strip_colors <- c("APP" = "#EA6A61", "PSEN1" = "#6696C5", "BACE1" = "#0AAA78")

# 2. Obtain and read the original GEO count matrix ------------
file_114 <- file.path(data_dir, "GSE114007_raw_counts.xlsx")
geo_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",
                  "GSE114nnn/GSE114007/suppl/GSE114007_raw_counts.xlsx")
download_counts <- function() {
  old <- options(timeout = max(600, getOption("timeout", 60)))
  on.exit(options(old), add = TRUE)
  tmp <- tempfile(tmpdir = data_dir, fileext = ".xlsx")
  on.exit(unlink(tmp), add = TRUE)
  status <- utils::download.file(geo_url, tmp, mode = "wb", method = "libcurl")
  if (status != 0L || !isTRUE(file.size(tmp) > 1000) ||
      !identical(readBin(tmp, "raw", 2L), charToRaw("PK")) ||
      !file.rename(tmp, file_114)) stop("Could not save the GEO workbook.")
}
if (!file.exists(file_114)) download_counts()
if (unname(tools::md5sum(file_114)) != "922d8efddd1955a1a40ef509d2bf23e4")
  warning("The workbook differs from the one used for the checked analysis. Verify its origin.")

prepare_count_sheet <- function(dat, dataset_label) {
  gene_index <- match("symbol", tolower(names(dat)))
  if (is.na(gene_index)) stop(dataset_label, ": missing symbol column.")
  names(dat)[gene_index] <- "symbol"
  sample_cols <- setdiff(names(dat), "symbol")
  if (!length(sample_cols) || anyDuplicated(names(dat))) {
    stop(dataset_label, ": missing or duplicate column names.")
  }
  gene_symbols <- trimws(as.character(dat$symbol))
  valid_gene <- !is.na(gene_symbols) & nzchar(gene_symbols)
  numeric_columns <- lapply(dat[, sample_cols, drop = FALSE], function(x) {
    suppressWarnings(as.numeric(x))
  })
  count_matrix <- as.matrix(as.data.frame(numeric_columns, check.names = FALSE))
  colnames(count_matrix) <- sample_cols
  if (any(!is.finite(count_matrix)) || any(count_matrix < 0)) {
    stop(dataset_label, ": missing, non-finite or negative counts.")
  }
  if (any(abs(count_matrix - round(count_matrix)) > 1e-6)) {
    stop(dataset_label, ": counts must be integers.")
  }
  # Sum raw counts for repeated gene symbols, as in the original analysis.
  count_matrix <- rowsum(round(count_matrix[valid_gene, , drop = FALSE]),
                          group = gene_symbols[valid_gene], reorder = FALSE)
  storage.mode(count_matrix) <- "double"
  count_matrix
}

normal114_raw <- as.data.frame(readxl::read_excel(file_114, sheet = "Normal", .name_repair = "minimal"))
oa114_raw <- as.data.frame(readxl::read_excel(file_114, sheet = "OA", .name_repair = "minimal"))
normal114_mat <- prepare_count_sheet(normal114_raw, "GSE114007 Normal")
oa114_mat <- prepare_count_sheet(oa114_raw, "GSE114007 OA")
if (ncol(normal114_mat) != 18L || ncol(oa114_mat) != 20L) {
  stop("Expected 18 Normal and 20 OA samples.")
}
common_genes <- intersect(rownames(normal114_mat), rownames(oa114_mat))
if (length(common_genes) < 1000L) stop("Too few common genes in the workbook.")
if (!setequal(rownames(normal114_mat), rownames(oa114_mat))) {
  warning("Gene sets differ; retaining only common genes.")
}
normal114_mat <- normal114_mat[common_genes, , drop = FALSE]
oa114_mat <- oa114_mat[common_genes, , drop = FALSE]
counts114 <- cbind(normal114_mat, oa114_mat)
if (anyDuplicated(colnames(counts114))) stop("Duplicate sample names.")
if (!all(genes %in% rownames(counts114))) stop("Missing target genes.")

# 3. Define sample groups and sequencing platforms ------------
# GPL11154 (HiSeq2000): Normal 8, OA 10
# GPL18573 (NextSeq500): Normal 10, OA 10
# Sample names are matched explicitly, not inferred from column order.
infer_platform <- function(sample_names, group_name) {
  is_hiseq <- grepl("_Cart_", sample_names, ignore.case = TRUE)
  is_nextseq <- grepl("^(normal|OA)_[0-9]+$", sample_names, ignore.case = TRUE)
  if (any(!(is_hiseq | is_nextseq)) || any(is_hiseq & is_nextseq)) {
    stop(group_name, ": ambiguous or unrecognized sample names.")
  }
  expected_hiseq <- if (group_name == "Normal") 8L else 10L
  if (sum(is_hiseq) != expected_hiseq || sum(is_nextseq) != 10L) {
    stop(group_name, ": unexpected platform sample counts.")
  }
  ifelse(is_hiseq, "HiSeq2000", "NextSeq500")
}

normal_names <- colnames(normal114_mat)
oa_names <- colnames(oa114_mat)
metadata114 <- data.frame(
  Sample = c(normal_names, oa_names),
  Group = factor(c(rep("Normal", length(normal_names)), rep("OA", length(oa_names))),
                 levels = c("Normal", "OA")),
  Platform = factor(c(infer_platform(normal_names, "Normal"), infer_platform(oa_names, "OA")),
                    levels = c("HiSeq2000", "NextSeq500"))
)
rownames(metadata114) <- metadata114$Sample
metadata114 <- metadata114[colnames(counts114), , drop = FALSE]
stopifnot(identical(rownames(metadata114), colnames(counts114)))
observed_table <- table(metadata114$Group, metadata114$Platform)
print(observed_table)
stopifnot(observed_table["Normal", "HiSeq2000"] == 8L,
          observed_table["Normal", "NextSeq500"] == 10L,
          observed_table["OA", "HiSeq2000"] == 10L,
          observed_table["OA", "NextSeq500"] == 10L)

# 4. Differential expression with platform adjustment ---------
# Use all retained genes for normalization and limma variance moderation.
design114 <- stats::model.matrix(~ Platform + Group, data = metadata114)
stopifnot("GroupOA" %in% colnames(design114), qr(design114)$rank == ncol(design114))
dge114 <- edgeR::DGEList(counts = counts114, samples = metadata114)
keep114 <- edgeR::filterByExpr(dge114, design = design114)
cat("Genes retained:", sum(keep114), "/", length(keep114), "\n")
if (!all(genes %in% rownames(dge114)[keep114])) stop("A target gene failed expression filtering.")
dge114 <- dge114[keep114, , keep.lib.sizes = FALSE]
dge114 <- edgeR::calcNormFactors(dge114, method = "TMM")
voom114 <- limma::voom(dge114, design = design114, plot = FALSE)
fit114 <- limma::lmFit(voom114, design114)
fit114 <- limma::eBayes(fit114, robust = TRUE)
all_stats114 <- limma::topTable(fit114, coef = "GroupOA", number = Inf,
                                sort.by = "none", adjust.method = "BH")

# 5. Batch-adjusted expression for visualization only ---------
group_design114 <- stats::model.matrix(~ Group, data = metadata114)
expr114_adjusted <- limma::removeBatchEffect(voom114$E,
                                             batch = metadata114$Platform,
                                             design = group_design114)
# P values and logFC are from the original platform-adjusted limma model,
# not from a second test on the batch-adjusted plotting matrix.
result114 <- data.frame(
  Gene = genes,
  logFC_platform_adjusted = all_stats114[genes, "logFC"],
  P_platform_adjusted = all_stats114[genes, "P.Value"],
  FDR_all_genes = all_stats114[genes, "adj.P.Val"],
  row.names = NULL
)
# The manuscript figure reports BH correction across the three target genes.
result114$Q_BH_3genes <- p.adjust(result114$P_platform_adjusted, method = "BH")
print(result114, row.names = FALSE, digits = 6)

# 6. Prepare expression and annotation data -------------------
normal_n <- sum(metadata114$Group == "Normal")
oa_n <- sum(metadata114$Group == "OA")
facet_levels <- paste("GSE114007", genes, sep = "_")
facet_labels <- stats::setNames(paste("GSE114007 \u00b7", genes), facet_levels)
plot_data <- do.call(rbind, lapply(genes, function(g) {
  data.frame(
    Gene = g,
    facet_id = paste("GSE114007", g, sep = "_"),
    Group = ifelse(metadata114$Group == "Normal", "Non-OA", "OA"),
    Group_label = ifelse(metadata114$Group == "Normal", paste0("Non-OA\nn=", normal_n),
                         paste0("OA\nn=", oa_n)),
    Expression = as.numeric(expr114_adjusted[g, rownames(metadata114)]),
    Sample = rownames(metadata114)
  )
}))
plot_data$facet_id <- factor(plot_data$facet_id, levels = facet_levels)
plot_data$Group <- factor(plot_data$Group, levels = c("Non-OA", "OA"))
plot_data$Group_label <- factor(plot_data$Group_label,
                                levels = c(paste0("Non-OA\nn=", normal_n), paste0("OA\nn=", oa_n)))

q_to_symbol <- function(q) {
  if (!is.finite(q)) return("")
  if (q < 0.0001) return("****")
  if (q < 0.001) return("***")
  if (q < 0.01) return("**")
  if (q < 0.05) return("*")
  "NS"
}
format_q <- function(q) {
  if (!is.finite(q)) return("NA")
  format.pval(q, digits = 2, eps = 0.001)
}
stat_data <- do.call(rbind, lapply(seq_along(genes), function(i) {
  panel_range <- range(plot_data$Expression[plot_data$Gene == genes[i]], finite = TRUE)
  panel_span <- max(diff(panel_range), 0.25)
  q <- result114$Q_BH_3genes[i]
  data.frame(facet_id = facet_levels[i], x = 1.5,
             y_star = panel_range[2] + 0.22 * panel_span,
             y_stat = panel_range[2] + 0.11 * panel_span,
             signif = q_to_symbol(q),
             stat_label = sprintf("Delta=%+.2f; q=%s", result114$logFC_platform_adjusted[i], format_q(q)))
}))
stat_data$facet_id <- factor(stat_data$facet_id, levels = facet_levels)
strip_backgrounds <- lapply(genes, function(g) {
  ggplot2::element_rect(fill = unname(strip_colors[g]), colour = NA)
})

# 7. Draw the manuscript boxplots -----------------------------
set.seed(2026)
p114_main <- ggplot2::ggplot(plot_data, ggplot2::aes(x = Group_label, y = Expression)) +
  ggplot2::geom_boxplot(show.legend = FALSE, outlier.shape = NA,
                        width = 0.50, staplewidth = 0.50, fill = "white",
                        colour = "#333333", linewidth = 0.50) +
  ggplot2::geom_point(ggplot2::aes(colour = Group),
                      position = ggplot2::position_jitter(width = 0.09, height = 0, seed = 2026),
                      size = 1.25, alpha = 0.48, show.legend = FALSE) +
  ggplot2::geom_text(data = stat_data, ggplot2::aes(x = x, y = y_star, label = signif),
                     inherit.aes = FALSE, family = "serif", fontface = "bold", size = 2.65) +
  ggplot2::geom_text(data = stat_data, ggplot2::aes(x = x, y = y_stat, label = stat_label),
                     inherit.aes = FALSE, family = "serif", size = 1.95) +
  ggh4x::facet_wrap2(~facet_id, scales = "free", ncol = 3,
                     labeller = ggplot2::labeller(facet_id = facet_labels),
                     strip = ggh4x::strip_themed(background_x = strip_backgrounds,
                       text_x = list(ggplot2::element_text(colour = "white", face = "bold",
                                                           size = 8.0, family = "serif")))) +
  ggplot2::scale_colour_manual(values = group_colors) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.04, 0.04))) +
  ggplot2::labs(x = NULL, y = expression("Batch-adjusted " * log[2] * " CPM")) +
  ggplot2::theme_minimal(base_size = 9, base_family = "serif") +
  ggplot2::theme(
    axis.text = ggplot2::element_text(colour = "black", size = 7),
    axis.text.x = ggplot2::element_text(lineheight = 0.85, margin = ggplot2::margin(t = 1)),
    axis.ticks.y = ggplot2::element_line(colour = "black", linewidth = 0.45),
    axis.ticks.length = grid::unit(2, "pt"),
    axis.title.y = ggplot2::element_text(colour = "black", size = 8, margin = ggplot2::margin(r = 3)),
    panel.grid = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.50),
    panel.spacing.x = grid::unit(4, "pt"),
    panel.spacing.y = grid::unit(4, "pt"),
    strip.text = ggplot2::element_text(margin = ggplot2::margin(2, 1, 2, 1)),
    plot.margin = ggplot2::margin(3, 3, 3, 3)
  )

# 8. Export the single 1 x 3 PDF ------------------------------
save_pdf <- function(plot_object, filename) {
  grDevices::pdf(filename, width = 5.2, height = 2.30, family = "serif", useDingbats = FALSE)
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot_object)
}
save_pdf(p114_main, output_file)
if (!file.exists(output_file) || file.info(output_file)$size <= 0) stop("PDF export failed.")
if (interactive()) print(p114_main)
message("Saved: ", normalizePath(output_file, winslash = "/"))
