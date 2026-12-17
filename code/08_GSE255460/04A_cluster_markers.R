# GSE255460 | 04A | Cluster marker screening for manual annotation
# Input: 03_Harmony/03_GSE255460_Harmony_integrated.rds (step 03).
# CLI: Rscript code/08_GSE255460/04A_cluster_markers.R [work_directory]
# Add --featureplot-only to redraw the major marker panels.
# RStudio: Source from the repository root, or set work_dir below.
#
# Positive markers are calculated in RNA LogNormalize data, using cluster identities.
# Cell-level marker tests support annotation; they do not test donor-level OA effects.
# The reference panels aid manual review. The final mapping is in 04B.
# Install once: install.packages(c("Seurat", "ggplot2", "patchwork", "Matrix"))

work_dir <- NULL
run_mode <- "markers"    # "featureplot" redraws only the major marker panels.
overwrite_outputs <- FALSE
cluster_column <- "seurat_clusters"
reduction_name <- "umap.harmony"
seed <- 123L

marker_min_pct <- 0.25
marker_logfc_threshold <- 0.25
marker_p_max <- 0.05     # FindAllMarkers return.thresh (nominal p-value).
max_cells_per_cluster <- 5000L
top_n_markers <- 5L

plot_raster <- TRUE
plot_raster_pixels <- 1200L
featureplot_point_size <- 0.35
featureplot_min_cutoff <- "q20"
featureplot_max_cutoff <- "q95"
featureplot_colors <- c("#D9D9D9", "#FDB863", "#E66101", "#8C2D04")

canonical_marker_panel <- list(
  "Cartilage identity" = c("COL2A1", "ACAN", "SOX9", "COMP", "MATN3"),
  "Superficial / secretory" = c("PRG4", "CLU", "CILP", "CHI3L1", "CHI3L2"),
  "Homeostatic matrix" = c("CYTL1", "CHAD", "SNORC", "EPYC", "HAPLN1"),
  "Hypertrophic / mineralizing" = c("COL10A1", "MMP13", "SPP1", "IBSP", "ALPL"),
  "Fibrocartilage / ECM remodeling" = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "COL14A1"),
  "Inflammatory / stress" = c("IL1B", "CXCL8", "CXCL2", "CCL2", "NFKBIA", "PTGS2"),
  "Cycling" = c("MKI67", "TOP2A", "CENPF", "STMN1"),
  "Myeloid / pan-immune" = c("PTPRC", "LST1", "TYROBP", "FCER1G", "CD68"),
  "T / NK" = c("CD3D", "CD3E", "NKG7", "GNLY"),
  "B / plasma" = c("MS4A1", "CD79A", "MZB1", "JCHAIN"),
  "Endothelial" = c("PECAM1", "VWF", "EMCN", "KDR"),
  "Pericyte / smooth muscle" = c("RGS5", "CSPG4", "MCAM", "ACTA2"),
  "Erythroid" = c("HBB", "HBA1", "HBA2")
)

major_featureplot_symbols <- c(
  "COL2A1", "ACAN", "PRG4", "COL10A1", "SPP1", "COL1A1",
  "DCN", "MKI67", "PTPRC", "LST1", "PECAM1", "RGS5"
)

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if ("--featureplot-only" %in% args) run_mode <- "featureplot"
args <- setdiff(args, "--featureplot-only")
if (length(args) > 1L || any(startsWith(args, "--"))) stop("Unexpected arguments.")
if (length(args)) work_dir <- args[1L]
if (is.null(work_dir)) {
  root <- getwd()
  if (basename(root) == "08_GSE255460" && basename(dirname(root)) == "code")
    root <- dirname(dirname(root))
  if (tolower(basename(root)) == "code") root <- dirname(root)
  work_dir <- if (dir.exists(file.path(root, "03_Harmony"))) root else file.path(root, "data", "GSE255460")
}
work_dir <- normalizePath(work_dir, winslash = "/", mustWork = TRUE)

natural_cluster_levels <- function(x) {
  values <- unique(as.character(x))
  numeric_values <- suppressWarnings(as.numeric(values))
  if (length(values) && all(is.finite(numeric_values))) {
    values[order(numeric_values)]
  } else {
    sort(values)
  }
}

save_single_pdf <- function(plot, path, width, height) {
  grDevices::pdf(path, width = width, height = height, useDingbats = FALSE)
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
  message("Saved ", basename(path))
}

feature_metadata <- function(obj) {
  fm <- obj[["RNA"]][[]]
  fm$feature_name <- rownames(fm)
  if (!"gene_symbol" %in% names(fm)) fm$gene_symbol <- fm$feature_name
  if (!"gene_id" %in% names(fm)) fm$gene_id <- NA_character_
  fm$gene_symbol <- as.character(fm$gene_symbol)
  fm$gene_id <- as.character(fm$gene_id)
  fm
}

resolve_symbols <- function(obj, symbols) {
  # Resolve ambiguous symbols by total UMI count for display only.
  symbols <- unique(as.character(symbols))
  fm <- feature_metadata(obj)
  candidates <- rownames(fm)[fm$gene_symbol %in% symbols]
  if (!length(candidates)) return(stats::setNames(character(0), character(0)))

  count_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts$")
  if (length(count_layers) != 1L) {
    stop("Expected joined RNA counts from step 03.")
  }
  counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = count_layers)
  totals <- Matrix::rowSums(counts[candidates, , drop = FALSE])
  names(totals) <- candidates
  rm(counts)

  chosen <- vapply(symbols, function(symbol) {
    hits <- rownames(fm)[fm$gene_symbol == symbol]
    if (!length(hits)) return(NA_character_)
    hits[which.max(totals[hits])]
  }, character(1))
  chosen <- chosen[!is.na(chosen)]
  chosen
}

validate_input_object <- function(obj) {
  if (!inherits(obj, "Seurat") || !"RNA" %in% names(obj)) {
    stop("Expected a Seurat RNA object from step 03.")
  }
  if (!cluster_column %in% names(obj[[]])) {
    stop("Missing clustering column: ", cluster_column)
  }
  if (!reduction_name %in% SeuratObject::Reductions(obj)) {
    stop("Missing reduction: ", reduction_name)
  }
  if (is.null(obj@misc$step03)) {
    stop("Missing step03 provenance.")
  }
  if (!identical(as.character(obj@misc$step03$input_doublet_version), "2.0.4")) {
    stop("Expected step 03 based on DoubletFinder 2.0.4 QC.")
  }
  if (!is.null(obj@misc$step03$active_resolution) &&
      !isTRUE(all.equal(as.numeric(obj@misc$step03$active_resolution), 0.5))) {
    stop("Expected the step 03 clustering at resolution 0.5.")
  }

  count_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts($|\\.)")
  data_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^data($|\\.)")
  if (length(count_layers) > 1L || length(data_layers) > 1L) {
    obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  }
  if (length(SeuratObject::Layers(obj[["RNA"]], search = "^counts$")) != 1L ||
      length(SeuratObject::Layers(obj[["RNA"]], search = "^data$")) != 1L) {
    stop("Expected joined RNA counts and LogNormalize data.")
  }

  cluster_values <- obj[[cluster_column, drop = TRUE]]
  if (anyNA(cluster_values)) stop("Missing cluster identities.")
  levels_used <- natural_cluster_levels(cluster_values)
  obj[[cluster_column]] <- factor(as.character(cluster_values), levels = levels_used)
  SeuratObject::Idents(obj) <- cluster_column
  if (any(table(SeuratObject::Idents(obj)) < 3L)) {
    stop("Clusters must contain at least three cells for marker testing.")
  }
  SeuratObject::DefaultAssay(obj) <- "RNA"
  obj
}

compute_cluster_markers <- function(obj) {
  message("Finding positive cluster markers.")
  set.seed(seed)
  # return.thresh filters the nominal p-value (p_val); p_val_adj is retained.
  markers <- Seurat::FindAllMarkers(
    object = obj,
    assay = "RNA",
    slot = "data",
    only.pos = TRUE,
    test.use = "wilcox",
    min.pct = marker_min_pct,
    logfc.threshold = marker_logfc_threshold,
    max.cells.per.ident = max_cells_per_cluster,
    random.seed = seed,
    return.thresh = marker_p_max,
    densify = FALSE,
    verbose = TRUE
  )
  if (!nrow(markers)) {
    stop("No markers found. Check the cluster identities and RNA data.")
  }

  fm <- feature_metadata(obj)
  idx <- match(as.character(markers$gene), rownames(fm))
  markers$feature_name <- as.character(markers$gene)
  markers$gene_symbol <- fm$gene_symbol[idx]
  markers$gene_id <- fm$gene_id[idx]
  markers$cluster <- as.character(markers$cluster)

  fc_col <- intersect(c("avg_log2FC", "avg_logFC"), names(markers))
  if (!length(fc_col)) stop("Missing average log fold change.")
  fc_col <- fc_col[1]
  cluster_levels <- levels(SeuratObject::Idents(obj))
  markers$cluster <- factor(markers$cluster, levels = cluster_levels)
  markers <- markers[order(markers$cluster, -markers[[fc_col]], -markers$pct.1), , drop = FALSE]
  markers$cluster <- as.character(markers$cluster)
  rownames(markers) <- NULL

  list(
    markers = markers,
    parameters = list(
      assay = "RNA", slot = "data", only_pos = TRUE, test = "wilcox",
      min_pct = marker_min_pct, logfc_threshold = marker_logfc_threshold,
      p_value_max = marker_p_max,
      max_cells_per_cluster = max_cells_per_cluster, seed = seed
    ),
    provenance = list(
      input_file = file.path(work_dir, "03_Harmony", "03_GSE255460_Harmony_integrated.rds"),
      step03_run_id = as.character(obj@misc$step03$run_id),
      n_cells = ncol(obj),
      cluster_column = cluster_column,
      cluster_sizes = table(SeuratObject::Idents(obj)),
      created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    )
  )
}

select_top_markers <- function(markers, cluster_levels) {
  fc_col <- intersect(c("avg_log2FC", "avg_logFC"), names(markers))[1]
  pieces <- lapply(cluster_levels, function(cl) {
    x <- markers[markers$cluster == cl & is.finite(markers[[fc_col]]), , drop = FALSE]
    x <- x[order(-x[[fc_col]], -x$pct.1), , drop = FALSE]
    utils::head(x, top_n_markers)
  })
  top <- do.call(rbind, pieces)
  rownames(top) <- NULL
  top
}

plot_top_marker_heatmap <- function(obj, marker_result, path) {
  cluster_levels <- levels(SeuratObject::Idents(obj))
  top <- select_top_markers(marker_result$markers, cluster_levels)
  features <- unique(as.character(top$feature_name))
  features <- features[features %in% rownames(obj)]
  if (!length(features)) stop("No features available for the top marker heatmap.")

  # Prefix the group names with C to protect numeric cluster labels.
  plot_group <- paste0("C", as.character(SeuratObject::Idents(obj)))
  obj$step04_plot_group <- factor(
    plot_group, levels = paste0("C", cluster_levels)
  )
  avg <- Seurat::AverageExpression(
    obj,
    assays = "RNA",
    features = features,
    group.by = "step04_plot_group",
    layer = "data",
    verbose = FALSE
  )$RNA
  expected_columns <- paste0("C", cluster_levels)
  avg <- avg[features, expected_columns, drop = FALSE]
  colnames(avg) <- cluster_levels

  z <- t(scale(t(log1p(as.matrix(avg)))))
  z[!is.finite(z)] <- 0
  z[z > 2.5] <- 2.5
  z[z < -2.5] <- -2.5
  long <- as.data.frame(as.table(z), stringsAsFactors = FALSE)
  names(long) <- c("feature_name", "cluster", "z_score")
  long$feature_name <- factor(long$feature_name, levels = rev(features))
  long$cluster <- factor(long$cluster, levels = cluster_levels)

  fm <- feature_metadata(obj)
  feature_labels <- fm$gene_symbol[match(features, rownames(fm))]
  names(feature_labels) <- features
  p <- ggplot2::ggplot(long, ggplot2::aes(cluster, feature_name, fill = z_score)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = c(-2.5, 2.5), name = "Row z-score"
    ) +
    ggplot2::scale_y_discrete(labels = feature_labels) +
    ggplot2::labs(
      title = paste0("Top ", top_n_markers, " positive markers per cluster"),
      subtitle = "Average LogNormalized expression; each gene standardized across clusters",
      x = "Cluster", y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.text.y = ggplot2::element_text(size = 7),
      panel.grid = ggplot2::element_blank()
    )
  save_single_pdf(
    p, path,
    width = max(10, 0.45 * length(cluster_levels) + 4),
    height = max(8, 0.16 * length(features) + 3)
  )
}

plot_canonical_dotplot <- function(obj, path) {
  requested <- unique(unlist(canonical_marker_panel, use.names = FALSE))
  resolved <- resolve_symbols(obj, requested)
  missing <- setdiff(requested, names(resolved))
  if (length(missing)) message("Unavailable reference markers: ", paste(missing, collapse = ", "))
  if (!length(resolved)) stop("No canonical markers found.")

  panel_features <- lapply(canonical_marker_panel, function(symbols) {
    unname(resolved[intersect(symbols, names(resolved))])
  })
  panel_features <- panel_features[lengths(panel_features) > 0L]
  flat_features <- unlist(panel_features, use.names = FALSE)
  feature_to_symbol <- stats::setNames(names(resolved), unname(resolved))
  feature_to_group <- unlist(lapply(names(panel_features), function(group) {
    stats::setNames(rep(group, length(panel_features[[group]])), panel_features[[group]])
  }))

  base_dot <- Seurat::DotPlot(
    obj,
    assay = "RNA",
    features = flat_features,
    group.by = cluster_column,
    dot.scale = 6,
    scale = TRUE
  )
  dot <- base_dot$data
  dot$feature_name <- as.character(dot$features.plot)
  dot$gene_symbol <- unname(feature_to_symbol[dot$feature_name])
  dot$marker_group <- unname(feature_to_group[dot$feature_name])
  dot$marker_group <- factor(dot$marker_group, levels = names(panel_features))
  dot$cluster <- factor(as.character(dot$id), levels = levels(SeuratObject::Idents(obj)))
  symbol_levels <- unname(feature_to_symbol[flat_features])
  dot$gene_symbol <- factor(dot$gene_symbol, levels = symbol_levels)

  p <- ggplot2::ggplot(
    dot,
    ggplot2::aes(gene_symbol, cluster, size = pct.exp, colour = avg.exp.scaled)
  ) +
    ggplot2::geom_point() +
    ggplot2::facet_grid(
      cols = ggplot2::vars(marker_group), scales = "free_x", space = "free_x",
      switch = "x"
    ) +
    ggplot2::scale_size(range = c(0, 6), limits = c(0, 100), name = "% expressed") +
    ggplot2::scale_colour_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
      name = "Scaled average\nexpression"
    ) +
    ggplot2::labs(
      title = "Canonical marker check by cluster",
      subtitle = "Reference panel for annotation; absence of one marker alone does not exclude a cell state",
      x = NULL, y = "Cluster"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, vjust = 1),
      panel.grid.major = ggplot2::element_line(linewidth = 0.2, colour = "grey90"),
      strip.placement = "outside",
      strip.background = ggplot2::element_rect(fill = "grey92")
    )
  save_single_pdf(
    p, path,
    width = max(16, 0.34 * length(flat_features) + 5),
    height = max(7, 0.32 * length(levels(SeuratObject::Idents(obj))) + 3)
  )
}

plot_major_features <- function(obj, path) {
  resolved <- resolve_symbols(obj, major_featureplot_symbols)
  if (!length(resolved)) stop("No major marker features found.")
  plots <- Seurat::FeaturePlot(
    obj,
    features = unname(resolved),
    reduction = reduction_name,
    order = TRUE,
    min.cutoff = featureplot_min_cutoff,
    max.cutoff = featureplot_max_cutoff,
    pt.size = featureplot_point_size,
    raster = plot_raster,
    raster.dpi = rep(plot_raster_pixels, 2),
    combine = FALSE,
    cols = featureplot_colors,
    keep.scale = "feature"
  )
  for (i in seq_along(plots)) {
    plots[[i]] <- plots[[i]] +
      ggplot2::labs(title = names(resolved)[i]) +
      ggplot2::theme_classic(base_size = 9) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
  }
  combined <- patchwork::wrap_plots(plots, ncol = 3) +
    patchwork::plot_annotation(title = "Major lineage/state markers on Harmony UMAP")
  save_single_pdf(
    combined, path,
    width = 12,
    height = 3.6 * ceiling(length(plots) / 3)
  )
}

# Generate evidence for the manual labels in 04B.
run_step04a <- function() {
  required <- c("Seurat", "SeuratObject", "ggplot2", "patchwork", "Matrix")
  for (pkg in required) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install package: ", pkg)
  }
  if (packageVersion("Seurat") < "5.0.0" || packageVersion("SeuratObject") < "5.0.0")
    stop("Use Seurat v5 and SeuratObject v5.")
  if (!run_mode %in% c("markers", "featureplot")) stop("Use markers or featureplot.")
  if (!is.finite(marker_min_pct) || marker_min_pct <= 0 || marker_min_pct > 1 ||
      !is.finite(marker_logfc_threshold) || marker_logfc_threshold < 0 ||
      !is.finite(marker_p_max) || marker_p_max <= 0 || marker_p_max > 1 ||
      is.na(max_cells_per_cluster) || max_cells_per_cluster < 1 ||
      !is.finite(top_n_markers) || top_n_markers < 1)
    stop("Invalid marker parameters.")

  if (requireNamespace("future", quietly = TRUE)) {
    old_plan <- future::plan("sequential")
    on.exit(future::plan(old_plan), add = TRUE)
  }
  suppressPackageStartupMessages(library(Seurat))
  suppressPackageStartupMessages(library(ggplot2))
  set.seed(seed)

  input_rds <- file.path(work_dir, "03_Harmony", "03_GSE255460_Harmony_integrated.rds")
  if (!file.exists(input_rds)) stop("Missing step 03 object: ", input_rds)
  out_dir <- file.path(work_dir, "04_Annotation")
  fig_dir <- file.path(out_dir, "figures")
  marker_rds <- file.path(out_dir, "04_GSE255460_cluster_markers.rds")
  marker_pdfs <- file.path(fig_dir, c(
    "04_01_Top_cluster_markers.pdf",
    "04_02_Canonical_marker_dotplot.pdf",
    "04_03_Major_marker_featureplots.pdf"
  ))
  outputs <- if (run_mode == "featureplot") marker_pdfs[3] else c(marker_rds, marker_pdfs)
  if (any(file.exists(outputs)) && !isTRUE(overwrite_outputs))
    stop("Outputs already exist. Set overwrite_outputs to TRUE only when replacing them.")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(fig_dir)) stop("Cannot create output directory: ", fig_dir)
  obj <- validate_input_object(readRDS(input_rds))
  print(table(SeuratObject::Idents(obj)))

  if (run_mode == "featureplot") {
    plot_major_features(obj, marker_pdfs[3])
    return(invisible(NULL))
  }

  marker_result <- compute_cluster_markers(obj)
  marker_result$provenance$package_versions <- vapply(required, function(p)
    as.character(utils::packageVersion(p)), character(1))
  # Record the original screening parameters and adjusted p-values for review.
  saveRDS(marker_result, marker_rds, compress = "gzip")
  plot_top_marker_heatmap(obj, marker_result, marker_pdfs[1])
  plot_canonical_dotplot(obj, marker_pdfs[2])
  plot_major_features(obj, marker_pdfs[3])
  message("Marker results: ", marker_rds)
  message("Review the marker panels before applying the final manual mapping in 04B.")
  invisible(NULL)
}

run_step04a()
