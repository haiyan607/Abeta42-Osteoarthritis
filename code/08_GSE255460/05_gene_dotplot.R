# GSE255460 | 05 | APP, PSEN1 and BACE1 in all retained cartilage cells
# RStudio: Source from the project root, or set work_dir to the GSE255460 directory.
# CLI: Rscript code/08_GSE255460/05_gene_dotplot.R [work_directory]
# Input: 04_Annotation/04_GSE255460_annotated_final.rds from step 04B.
# Output: results/08_GSE255460_dotplot.pdf. All nine values are printed in R.
# Requires SeuratObject >= 5.0, Matrix and ggplot2 >= 3.5.
#
# This descriptive plot pools all retained cells within each group (clusters 0-12).
# Samples with more cells contribute more to the mean. No donor-level test is run.
# No plot1cell or UMAP is needed.

work_dir <- NULL
overwrite_outputs <- FALSE  # Set TRUE to replace an existing PDF.

# Locate the same working directory used by steps 01 to 04B.
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || any(startsWith(args, "--"))) stop("Supply one working directory.")
if (length(args)) work_dir <- args[1L]
root <- getwd()
if (basename(root) == "08_GSE255460" && basename(dirname(root)) == "code")
  root <- dirname(dirname(root))
if (tolower(basename(root)) == "code") root <- dirname(root)
if (is.null(work_dir)) {
  work_dir <- if (dir.exists(file.path(root, "04_Annotation"))) root else
    file.path(root, "data", "GSE255460")
}

# Exact group matching keeps the paired OA regions separate.
check_groups <- function(meta) {
  required <- c("sample_id", "analysis_group", "seurat_clusters")
  missing <- setdiff(required, names(meta))
  if (length(missing)) stop("Missing metadata: ", paste(missing, collapse = ", "))
  if (anyNA(meta[, required, drop = FALSE]) || anyDuplicated(rownames(meta)))
    stop("Missing group information or duplicate cell names.")
  if (!setequal(as.character(meta$seurat_clusters), as.character(0:12)))
    stop("Expected all 13 clusters (0-12) from step 04B.")

  groups <- c("Control", "OA-NWB", "OA-WB")
  labels <- c(CONTROL = "Control", NORMAL = "Control", HEALTHY = "Control",
              NONOA = "Control", OANWB = "OA-NWB", NWB = "OA-NWB",
              OAWB = "OA-WB", WB = "OA-WB")
  keys <- gsub("[ _-]", "", toupper(trimws(as.character(meta$analysis_group))))
  group <- factor(unname(labels[keys]), levels = groups)
  if (anyNA(group)) stop("Unrecognized analysis_group: ",
                         paste(unique(meta$analysis_group[is.na(group)]), collapse = ", "))

  expected <- setNames(rep(groups, c(3, 8, 8)),
                       c(paste0("C", 1:3), paste0("OA", 1:8, "-1"), paste0("OA", 1:8, "-2")))
  sample_id <- toupper(trimws(as.character(meta$sample_id)))
  if (!setequal(sample_id, names(expected)))
    stop("Expected all 19 samples, C1-C3 and the two regions of OA1-OA8.")
  if (any(as.character(group) != expected[sample_id]))
    stop("Sample IDs disagree with analysis_group. Check the OA region labels.")
  group
}

# Read only the three target rows from each normalized RNA layer. If data
# layers are absent, use all genes for library sizes and normalize target rows.
extract_rna <- function(rna, genes, cells) {
  features <- toupper(rownames(rna))
  matches <- vapply(genes, function(g) sum(features == g), integer(1))
  if (any(matches != 1L))
    stop("Expected a unique RNA feature for: ", paste(genes[matches != 1L], collapse = ", "))
  original <- rownames(rna)[match(genes, features)]
  available <- SeuratObject::Layers(rna, search = NA)
  layers <- grep("^data($|[.])", available, value = TRUE)
  from_counts <- !length(layers)
  if (from_counts) {
    layers <- grep("^counts($|[.])", available, value = TRUE)
    if (!length(layers)) stop("Missing RNA data and counts layers.")
    message("Using RNA counts with LogNormalize, scale factor 10000.")
  }

  matrices <- lapply(layers, function(layer) {
    if (from_counts) {
      counts <- SeuratObject::LayerData(rna, layer = layer)
      if (!all(original %in% rownames(counts))) stop("Missing target gene in ", layer)
      totals <- Matrix::colSums(counts)
      if (any(!is.finite(totals)) || any(totals <= 0)) stop("Invalid RNA totals in ", layer)
      x <- as.matrix(counts[original, , drop = FALSE])
      x <- log1p(sweep(x, 2L, totals, "/") * 10000)
    } else {
      data <- SeuratObject::LayerData(rna, layer = layer, features = original)
      if (!all(original %in% rownames(data))) stop("Missing target gene in ", layer)
      x <- as.matrix(data[original, , drop = FALSE])
    }
    if (any(!is.finite(x)) || any(x < 0)) stop("Invalid RNA expression in ", layer)
    rownames(x) <- genes
    x
  })
  expr <- do.call(cbind, matrices)
  if (anyDuplicated(colnames(expr)) || !setequal(colnames(expr), cells))
    stop("RNA layers must cover each metadata cell exactly once.")
  expr[, cells, drop = FALSE]
}

# Include zero-expression cells. Average on the linear scale, then apply log1p.
# Standardize each gene across the three means and clip the colour scores to [-1, 1].
summarize_expression <- function(expr, group) {
  stopifnot(ncol(expr) == length(group), !anyNA(group), all(table(group) > 0L))
  rows <- lapply(rownames(expr), function(gene) {
    by_group <- split(expr[gene, ], group)
    avg <- vapply(by_group, function(v) log1p(mean(expm1(v))), numeric(1))
    pct <- vapply(by_group, function(v) 100 * mean(v > 0), numeric(1))
    z <- if (sd(avg) == 0) numeric(length(avg)) else as.numeric(scale(avg))
    data.frame(Gene = gene, Group = names(by_group), avg.exp = avg,
               pct.exp = pct, avg.exp.scaled = pmax(-1, pmin(1, z)), row.names = NULL)
  })
  d <- do.call(rbind, rows)
  d$Group <- factor(d$Group, levels = levels(group))
  d$Gene <- factor(d$Gene, levels = rev(rownames(expr)))
  d$Panel <- factor("GSE255460")
  d
}

draw_dotplot <- function(d) {
  ggplot(d, aes(x = Group, y = Gene, size = pct.exp, colour = avg.exp.scaled)) +
    geom_point(shape = 16) +
    facet_grid(cols = vars(Panel)) +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    scale_colour_gradient2(
      name = "avg.exp\n(z-score)", low = "#3B4CC0", mid = "#F7F7F7", high = "#B40426",
      midpoint = 0, limits = c(-1, 1), breaks = seq(-1, 1, 0.5)
    ) +
    scale_size_continuous(
      name = "pct.exp", range = c(3, 13), limits = c(0, 100), breaks = seq(0, 100, 25)
    ) +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 14) +
    theme(
      strip.background = element_rect(fill = "#F97D47", colour = NA, linewidth = 0),
      strip.text = element_text(colour = "black", face = "bold", size = 18),
      axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5,
                                 colour = "black", face = "bold", size = 15),
      axis.text.y = element_text(colour = "black", face = "italic", size = 16),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
      panel.grid = element_blank(),
      legend.position = "right", legend.box = "vertical", legend.box.just = "left",
      legend.direction = "vertical", legend.background = element_blank(),
      legend.key = element_blank(), legend.key.height = grid::unit(0.36, "cm"),
      legend.spacing.y = grid::unit(0.1, "cm"),
      legend.title.position = "top", legend.title = element_text(hjust = 0.5)
    ) +
    guides(
      colour = guide_colourbar(order = 1, theme = theme(
        legend.key.width = grid::unit(0.55, "cm"), legend.key.height = grid::unit(1.8, "cm")
      )),
      size = guide_legend(order = 2, override.aes = list(shape = 16, colour = "black"))
    )
}

run_step05 <- function(work_dir, overwrite_outputs = FALSE) {
  for (pkg in c("SeuratObject", "Matrix", "ggplot2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install package: ", pkg)
  }
  if (packageVersion("SeuratObject") < "5.0.0" || packageVersion("ggplot2") < "3.5.0")
    stop("Use SeuratObject >= 5.0 and ggplot2 >= 3.5.")
  suppressPackageStartupMessages(library(ggplot2))

  input_rds <- file.path(work_dir, "04_Annotation", "04_GSE255460_annotated_final.rds")
  output_dir <- file.path(root, "results")
  output_pdf <- file.path(output_dir, "08_GSE255460_dotplot.pdf")
  if (!file.exists(input_rds)) stop("Missing step 04B output: ", input_rds)
  if (file.exists(output_pdf) && !isTRUE(overwrite_outputs))
    stop("PDF already exists. Set overwrite_outputs to TRUE to replace it: ", output_pdf)

  obj <- readRDS(input_rds)
  if (!inherits(obj, "Seurat") || !"RNA" %in% SeuratObject::Assays(obj))
    stop("Expected the Seurat RNA object from step 04B.")
  meta <- obj[[]]
  group <- check_groups(meta)
  print(table(group))
  expr <- extract_rna(obj[["RNA"]], c("APP", "PSEN1", "BACE1"), rownames(meta))
  rm(obj, meta)
  invisible(gc())

  d <- summarize_expression(expr, group)
  print(d[, c("Gene", "Group", "avg.exp", "avg.exp.scaled", "pct.exp")],
        row.names = FALSE, digits = 6)
  p <- draw_dotplot(d)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) stop("Cannot create output directory: ", output_dir)
  device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggsave(output_pdf, p, width = 7.5, height = 4.8, units = "in", device = device)
  if (!isTRUE(file.size(output_pdf) > 0)) stop("PDF write failed: ", output_pdf)
  if (interactive()) print(p)
  message("Saved: ", normalizePath(output_pdf, winslash = "/"))
  invisible(d)
}

plot_data <- run_step05(work_dir, overwrite_outputs)
