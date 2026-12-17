# GSE255460 | 03 | Donor-level Harmony integration and clustering
# Run after 02_quality_control.R in a fresh R session.
# Rscript code/08_GSE255460/03_Harmony_clustering.R [work_directory] [--plots-only]
# RStudio: Source from the repository root or set work_dir to the dataset directory.
# Input: 02_QC/02_singlet_manifest.rds and 19 files in 02_QC/sample_rds/.
# Output: 03_Harmony/03_GSE255460_Harmony_integrated.rds and four diagnostic
# PDFs in 03_Harmony/figures/. No intermediate merged objects are written.
#
# Tested on a subset with Seurat 5.2.1, SeuratObject 5.0.2 and harmony 1.2.3.
# Use compatible Seurat and harmony versions when reproducing the analysis.
# install.packages(c("Seurat", "harmony", "ggplot2", "patchwork", "ggrepel"))
#
# Each paired OA region shares its donor's RNA layer. Donor effects may overlap
# disease effects. Check markers and group distributions before interpretation.
# Harmony modifies the embedding. Gene expression comes from the RNA assay.

work_dir <- NULL
run_mode <- "full"          # "plots_only" reuses the saved integrated object.
overwrite_outputs <- FALSE  # Set TRUE to replace existing outputs (only PDFs in plots_only mode).
seed <- 123L

n_variable_features <- 2000L
n_pcs <- 50L                # Retain all 50 PCs for the elbow plot.
dims_use <- 1:20            # PCs entering Harmony and the baseline UMAP.
batch_variable <- "donor_id"
harmony_theta <- NULL       # Keep the Harmony default.
umap_n_neighbors <- 30L
umap_min_dist <- 0.30
neighbor_k <- 20L
cluster_resolutions <- c(0.2, 0.4, 0.5, 0.6, 0.8)
active_resolution <- 0.5    # Step 04 reads seurat_clusters.
save_scaled_data <- FALSE   # Retain raw counts and normalized data.

hvg_label_n <- 10L
plot_point_size <- 1.0
pca_point_size <- 1.5
plot_alpha <- 1
plot_raster <- TRUE
plot_raster_pixels <- 1200L

category_colours <- c(
  "#1F77B4", "#D62728", "#2CA02C", "#9467BD", "#E66101",
  "#008B8B", "#B2186B", "#8C564B", "#6B6B00", "#393B79",
  "#0072B2", "#A50F15", "#006D2C", "#6A3D9A", "#B35806",
  "#005A63", "#7A0177", "#4D4D4D", "#B8860B", "#0B3D91"
)
group_colours <- c(Control = "#0072B2", "OA-NWB" = "#D55E00", "OA-WB" = "#8E2676")

# Resolve local paths the same way as steps 01 and 02.
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if ("--plots-only" %in% args) run_mode <- "plots_only"
args <- setdiff(args, "--plots-only")
if (length(args) > 1L || any(startsWith(args, "--"))) stop("Unexpected arguments.")
if (length(args)) work_dir <- args[1L]
if (is.null(work_dir)) {
  root <- getwd()
  if (basename(root) == "08_GSE255460" && basename(dirname(root)) == "code")
    root <- dirname(dirname(root))
  if (tolower(basename(root)) == "code") root <- dirname(root)
  stage <- if (run_mode == "plots_only") "03_Harmony" else "02_QC"
  work_dir <- if (dir.exists(file.path(root, stage))) root else file.path(root, "data", "GSE255460")
}
work_dir <- normalizePath(work_dir, winslash = "/", mustWork = TRUE)

# 1. Diagnostic figures

figure_paths <- function() {
  file.path(work_dir, "03_Harmony", "figures", c(
    "03_01_Highly_variable_genes.pdf", "03_02_PCA.pdf",
    "03_03_Harmony_effect.pdf", "03_04_Clusters.pdf"
  ))
}

summarize_hvg <- function(obj) {
  # Average donor VST statistics for display. Seurat determines the consensus ranking.

  genes <- rownames(obj[["RNA"]])
  layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts($|\\.)")
  total_mean <- total_variance <- n_valid <- numeric(length(genes))
  for (layer in layers) {
    info <- SeuratObject::HVFInfo(
      obj[["RNA"]], method = "vst", layer = layer, strip = TRUE, status = TRUE
    )
    if (is.null(info) || !all(c("mean", "variance.standardized") %in% names(info))) {
      stop("Missing VST statistics for ", layer, ". Check Seurat and SeuratObject versions.")
    }
    info <- info[match(genes, rownames(info)), , drop = FALSE]
    ok <- is.finite(info$mean) & is.finite(info$variance.standardized)
    total_mean[ok] <- total_mean[ok] + info$mean[ok]
    total_variance[ok] <- total_variance[ok] + info$variance.standardized[ok]
    n_valid[ok] <- n_valid[ok] + 1
  }
  denominator <- ifelse(n_valid > 0, n_valid, NA_real_)
  rank <- match(genes, SeuratObject::VariableFeatures(obj))
  data.frame(
    feature = genes,
    mean_expression = total_mean / denominator,
    standardized_variance = total_variance / denominator,
    n_layers = n_valid,
    selected = !is.na(rank),
    consensus_rank = rank,
    stringsAsFactors = FALSE
  )
}

draw_four_pdfs <- function(obj) {
  paths <- figure_paths()
  if (any(file.exists(paths)) && !isTRUE(overwrite_outputs)) {
    stop("Diagnostic PDFs already exist. Set overwrite_outputs to TRUE to replace them.")
  }
  dir.create(dirname(paths[1]), recursive = TRUE, showWarnings = FALSE)
  required_reductions <- c("pca", "umap.unintegrated", "umap.harmony")
  if (!all(required_reductions %in% SeuratObject::Reductions(obj))) {
    stop("Missing PCA or UMAP reductions.")
  }
  record <- obj@misc$step03
  hvg <- record$hvg_plot_data
  cols <- record$cluster_columns
  if (is.null(hvg) || !length(cols) || !all(cols %in% names(obj[[]]))) {
    stop("Missing HVG statistics or clustering results. Run in full mode first.")
  }

  save_pdf <- function(p, path, width, height) {

    grDevices::pdf(path, width = width, height = height, useDingbats = FALSE)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(p)
    message("Saved ", basename(path))
  }
  plot_theme <- ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 8)
    )
  category_palette <- function(values) {
    levels_used <- if (is.factor(values)) levels(droplevels(values)) else unique(as.character(values))
    n <- length(levels_used)
    colours <- if (n <= length(category_colours)) category_colours[seq_len(n)] else
      grDevices::hcl.colors(n, "Dark 3")
    stats::setNames(colours, levels_used)
  }
  sample_colours <- category_palette(obj$sample_id)
  donor_colours <- category_palette(obj$donor_id)

  dim_panel <- function(reduction, field, colours, title, labels = FALSE) {

    p <- Seurat::DimPlot(
      obj, reduction = reduction, group.by = field, dims = c(1, 2),
      cols = colours, shuffle = TRUE, seed = record$seed,
      label = labels, repel = labels, label.size = 3,
      pt.size = if (reduction == "pca") pca_point_size else plot_point_size,
      alpha = plot_alpha, raster = plot_raster,
      raster.dpi = rep(plot_raster_pixels, 2), combine = FALSE
    )[[1]]
    p + ggplot2::labs(title = title) + plot_theme +
      ggplot2::guides(colour = ggplot2::guide_legend(
        ncol = if (length(colours) > 10) 2 else 1,
        override.aes = list(size = 2, alpha = 1)
      ))
  }

  hvg <- hvg[is.finite(hvg$mean_expression) & hvg$mean_expression > 0 &
             is.finite(hvg$standardized_variance), , drop = FALSE]
  if (!nrow(hvg)) stop("No valid HVG statistics to plot.")
  hvg$status <- factor(ifelse(hvg$selected, "Consensus HVG", "Other"),
                       levels = c("Other", "Consensus HVG"))
  hvg <- hvg[order(hvg$selected), , drop = FALSE]
  label_data <- hvg[hvg$selected, , drop = FALSE]
  label_data <- head(label_data[order(label_data$consensus_rank), , drop = FALSE], hvg_label_n)
  p_hvg <- ggplot2::ggplot(hvg, ggplot2::aes(mean_expression, standardized_variance, colour = status)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.65) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_colour_manual(values = c(Other = "grey75", "Consensus HVG" = "#C95D63")) +
    ggrepel::geom_text_repel(
      data = label_data, ggplot2::aes(label = feature), size = 3,
      colour = "black", seed = record$seed, max.overlaps = Inf, min.segment.length = 0
    ) +
    ggplot2::labs(
      title = paste0("Highly variable genes (n = ", sum(record$hvg_plot_data$selected), ")"),
      subtitle = "Donor averages of VST statistics. Colour indicates consensus selection.",
      x = "Mean UMI count per cell (log scale)", y = "Standardized variance"
    ) + plot_theme + ggplot2::theme(legend.position = "bottom")
  save_pdf(p_hvg, paths[1], 9, 6)

  p_sample <- dim_panel("pca", "sample_id", sample_colours, "PCA: sample")
  p_group <- dim_panel("pca", "analysis_group", group_colours, "PCA: biological group")
  p_elbow <- Seurat::ElbowPlot(
    obj, ndims = ncol(SeuratObject::Embeddings(obj, "pca")), reduction = "pca"
  ) + ggplot2::geom_vline(
    xintercept = max(record$dims_use), linetype = 2, colour = "#C95D63"
  ) + ggplot2::labs(
    title = "PCA elbow plot",
    subtitle = paste0("Selected for downstream analysis: PC 1-", max(record$dims_use),
                      " | HVGs: ", record$n_variable_features_used)
  ) + plot_theme
  p_pca <- patchwork::wrap_plots(p_sample, p_group, p_elbow,
                                design = "AB\nCC", heights = c(1.2, 0.8))
  save_pdf(p_pca, paths[2], 14, 10)

  fields <- c("sample_id", "donor_id", "analysis_group")
  palettes <- list(sample_colours, donor_colours, group_colours)
  labels <- c("sample", "donor", "biological group")
  comparison <- vector("list", 6)
  for (i in seq_along(fields)) {
    comparison[[2 * i - 1]] <- dim_panel(
      "umap.unintegrated", fields[i], palettes[[i]], paste("Before Harmony:", labels[i])
    ) + Seurat::NoLegend()
    comparison[[2 * i]] <- dim_panel(
      "umap.harmony", fields[i], palettes[[i]], paste("After Harmony:", labels[i])
    )
  }
  p_harmony <- patchwork::wrap_plots(comparison, ncol = 2) +
    patchwork::plot_annotation(
      title = paste("Harmony correction:", record$batch_variable),
      caption = "UMAP layouts are fitted separately. Mixing alone does not establish biological preservation."
    )
  save_pdf(p_harmony, paths[3], 14, 16)

  clustering <- vector("list", length(cols))
  for (i in seq_along(cols)) {
    field <- unname(cols[i])
    title <- paste0("Resolution ", record$cluster_resolutions[i],
                    " | ", length(unique(obj[[field, drop = TRUE]])), " clusters")
    if (record$cluster_resolutions[i] == record$active_resolution) title <- paste(title, "(active)")
    clustering[[i]] <- dim_panel("umap.harmony", field,
      category_palette(obj[[field, drop = TRUE]]), title, labels = TRUE) + Seurat::NoLegend()
  }
  p_clusters <- patchwork::wrap_plots(clustering, ncol = 2) +
    patchwork::plot_annotation(title = "Clustering in Harmony space")
  save_pdf(p_clusters, paths[4], 12, 5.3 * ceiling(length(cols) / 2))
  invisible(NULL)
}

# 2. Validate study design and singlet objects
run_harmony_integration <- function() {
  required <- c("Seurat", "SeuratObject", "harmony", "ggplot2", "Matrix",
                "patchwork", "ggrepel")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Install missing R packages: ", paste(missing, collapse = ", "))
  }
  if (utils::packageVersion("Seurat") < "5.0.0") {
    stop("Use Seurat v5 or later for layer integration.")
  }

  suppressPackageStartupMessages(library(Seurat))
  suppressPackageStartupMessages(library(ggplot2))
  old_options <- options(Seurat.object.assay.version = "v5")
  on.exit(options(old_options), add = TRUE)
  if (requireNamespace("future", quietly = TRUE)) {
    old_plan <- future::plan("sequential")
    on.exit(future::plan(old_plan), add = TRUE)
  }

  set.seed(seed)

  if (!run_mode %in% c("full", "plots_only")) stop("Use full or plots_only.")
  if (length(hvg_label_n) != 1L || !is.finite(hvg_label_n) || hvg_label_n < 0 ||
      length(plot_point_size) != 1L || !is.finite(plot_point_size) || plot_point_size <= 0 ||
      length(pca_point_size) != 1L || !is.finite(pca_point_size) || pca_point_size <= 0 ||
      length(plot_alpha) != 1L || !is.finite(plot_alpha) || plot_alpha <= 0 || plot_alpha > 1 ||
      length(plot_raster_pixels) != 1L || !is.finite(plot_raster_pixels) || plot_raster_pixels < 100) {
    stop("Check label count, point sizes, alpha and raster dimensions.")
  }
  if (isTRUE(run_mode == "plots_only")) {
    out_rds <- file.path(work_dir, "03_Harmony", "03_GSE255460_Harmony_integrated.rds")
    if (!file.exists(out_rds)) stop("Missing integrated RDS: ", out_rds)
    merged <- readRDS(out_rds)
    if (!inherits(merged, "Seurat") || is.null(merged@misc$step03$hvg_plot_data)) {
      stop("Missing step 03 plot data in the saved object.")
    }
    record <- merged@misc$step03
    message("Reusing saved results with ", record$n_variable_features_used,
            " variable features and PCs 1-", max(record$dims_use), ".")

    draw_four_pdfs(merged)
    message("Updated diagnostic plots without rerunning integration.")
    return(invisible(NULL))
  }

  if (length(n_variable_features) != 1L || !is.finite(n_variable_features) || n_variable_features < 500L ||
      length(n_pcs) != 1L || !is.finite(n_pcs) || n_pcs < 10L ||
      !is.numeric(dims_use) || !length(dims_use) || any(!is.finite(dims_use)) ||
      any(dims_use != as.integer(dims_use)) || min(dims_use) < 1L ||
      max(dims_use) > n_pcs || anyDuplicated(dims_use)) {
    stop("Invalid HVG or PC settings.")
  }
  if (!identical(as.integer(dims_use), seq_len(max(dims_use)))) {
    stop("Use consecutive PCs starting at 1.")
  }
  if (!is.null(harmony_theta) &&
      (!is.numeric(harmony_theta) || length(harmony_theta) != 1L ||
       !is.finite(harmony_theta) || harmony_theta < 0)) {
    stop("harmony_theta must be NULL or a single nonnegative number.")
  }
  if (!is.numeric(cluster_resolutions) || !length(cluster_resolutions) ||
      any(!is.finite(cluster_resolutions)) || any(cluster_resolutions <= 0) ||
      anyDuplicated(cluster_resolutions) ||
      !active_resolution %in% cluster_resolutions) {
    stop("Check cluster_resolutions and active_resolution.")
  }
  if (!identical(batch_variable, "donor_id"))
    stop("This analysis uses donor_id for integration.")

  manifest_path <- file.path(work_dir, "02_QC", "02_singlet_manifest.rds")
  if (!file.exists(manifest_path)) {
    stop("Missing step 02 manifest: ", manifest_path)

  }
  manifest <- readRDS(manifest_path)
  needed <- c("sample_id", "donor_id", "disease_status", "region",
              "analysis_group", "rds_file", "status", "n_cells", "qc_run_id",
              "doublet_method", "doublet_version")
  if (!is.data.frame(manifest) || !all(needed %in% names(manifest))) {
    stop("Incomplete step 02 manifest.")
  }

  expected_ids <- c(
    paste0("C", 1:3),
    paste0("OA", rep(1:8, each = 2), "-", rep(1:2, 8))
  )
  if (nrow(manifest) != 19L || anyDuplicated(manifest$sample_id) ||
      !setequal(as.character(manifest$sample_id), expected_ids) ||
      anyNA(manifest[, needed, drop = FALSE]) ||
      any(as.character(manifest$status) != "complete")) {
    stop("Expected 19 complete records with unique sample IDs in step 02.")
  }
  manifest <- manifest[match(expected_ids, as.character(manifest$sample_id)), , drop = FALSE]
  if (length(unique(manifest$qc_run_id)) != 1L ||
      any(as.character(manifest$doublet_method) != "DoubletFinder") ||
      any(as.character(manifest$doublet_version) != "2.0.4")) {
    stop("Use one complete QC run with DoubletFinder 2.0.4.")
  }
  ids <- as.character(manifest$sample_id)
  expected_region <- c(rep("Control", 3), rep(c("NWB", "WB"), 8))
  expected_group <- c(rep("Control", 3), rep(c("OA-NWB", "OA-WB"), 8))
  if (any(manifest$donor_id != sub("-[12]$", "", ids)) ||
      any(manifest$region != expected_region) ||
      any(manifest$disease_status != c(rep("Control", 3), rep("OA", 16))) ||
      any(manifest$analysis_group != expected_group))
    stop("Unexpected donor, disease or region assignments in the step 02 manifest.")

  # Distinguish the final QC run from earlier threshold trials.
  qc_expected <- c(min_counts = 2000, max_counts = Inf, min_features = 400,
                   max_features = Inf, max_mt = 10, max_ribo = Inf)
  for (field in names(qc_expected)) {
    values <- manifest[[paste0("qc_", field)]]
    if (is.null(values) || anyNA(values) || any(values != qc_expected[[field]]))
      stop("Step 02 QC settings differ from this analysis: ", field)
  }
  # Rebuild paths on the current machine, even if the manifest was moved.
  manifest$rds_file <- file.path(work_dir, "02_QC", "sample_rds", paste0(ids, "_singlet.rds"))
  absent <- as.character(manifest$rds_file)[!file.exists(as.character(manifest$rds_file))]
  if (length(absent)) {
    stop("Missing singlet objects:\n",
         paste(absent, collapse = "\n"))
  }

  out_dir <- file.path(work_dir, "03_Harmony")
  fig_dir <- file.path(out_dir, "figures")
  out_rds <- file.path(out_dir, "03_GSE255460_Harmony_integrated.rds")

  resolution_tag <- function(x) {
    gsub("\\.", "p", format(x, scientific = FALSE, trim = TRUE))
  }
  cluster_columns <- paste0(
    "harmony_cluster_res", vapply(cluster_resolutions, resolution_tag, character(1))
  )
  names(cluster_columns) <- as.character(cluster_resolutions)

  pdf_files <- figure_paths()
  all_outputs <- c(out_rds, pdf_files)
  if (any(file.exists(all_outputs)) && !isTRUE(overwrite_outputs)) {
    stop("Step 03 outputs exist. Set overwrite_outputs to TRUE to replace them.")
  }
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(fig_dir)) stop("Cannot create output directory: ", fig_dir)

  get_counts <- function(obj, sid) {
    if (!"RNA" %in% names(obj)) stop(sid, " lacks an RNA assay.")
    if (inherits(obj[["RNA"]], "Assay5")) {
      layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts($|\\.)")
      if (length(layers) != 1L) {
        stop(sid, " must have a single RNA counts layer. Found ",
             paste(layers, collapse = ", "))
      }
      mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = layers)
    } else {
      mat <- SeuratObject::GetAssayData(obj, assay = "RNA", slot = "counts")
    }
    if (!inherits(mat, "sparseMatrix")) stop(sid, " requires sparse RNA counts.")
    mat
  }

  validate_object <- function(obj, row, sid) {
    if (!inherits(obj, "Seurat") || !"RNA" %in% names(obj)) {
      stop(sid, " is not a Seurat RNA object.")
    }
    if (ncol(obj) != as.integer(row$n_cells) || ncol(obj) == 0L) {
      stop(sid, " cell count differs from the manifest.")
    }
    md <- obj[[]]
    fields <- c("sample_id", "donor_id", "disease_status", "region", "analysis_group")
    if (!all(fields %in% names(md))) stop(sid, " lacks sample metadata.")
    for (nm in fields) {
      expected <- as.character(row[[nm]])
      if (anyNA(md[[nm]]) || any(as.character(md[[nm]]) != expected)) {
        stop(sid, " inconsistent sample metadata in ", nm)
      }
    }
    if (!all(c("DoubletFinder.class", "DoubletFinder.pANN", "doublet_method") %in% names(md)) ||
        anyNA(md$DoubletFinder.class) || anyNA(md$doublet_method) ||
        any(as.character(md$DoubletFinder.class) != "Singlet") ||
        any(as.character(md$doublet_method) != "DoubletFinder") ||
        any(!is.finite(md$DoubletFinder.pANN))) {
      stop(sid, " lacks valid DoubletFinder singlet calls or scores.")
    }
    qc_record <- obj@misc$step02
    if (is.null(qc_record) || !identical(qc_record$doublet_method, "DoubletFinder") ||
        !identical(qc_record$doublet_version, "2.0.4") ||
        !identical(as.character(qc_record$run_id), as.character(row$qc_run_id))) {
      stop(sid, " QC run or DoubletFinder version differs from the manifest.")
    }
    for (field in names(qc_expected)) {
      value <- qc_record$thresholds[[field]]
      if (!isTRUE(value == qc_expected[[field]]))
        stop(sid, " has inconsistent step 02 thresholds: ", field)
    }
    fm <- obj[["RNA"]][[]]
    if (!all(c("gene_id", "gene_symbol") %in% names(fm))) {
      stop(sid, " lacks gene_id or gene_symbol.")
    }
    fm <- fm[rownames(obj[["RNA"]]), c("gene_id", "gene_symbol"), drop = FALSE]
    fm[] <- lapply(fm, as.character)
    if (anyNA(fm) || any(fm$gene_id == "") || any(fm$gene_symbol == "") ||
        anyDuplicated(fm$gene_id)) {
      stop(sid, " contains missing gene annotations or duplicate gene IDs.")
    }
    fm
  }

  # 3. Align by stable gene ID. The first available symbol wins, starting with C1.
  message("Aligning gene IDs across samples.")
  map_list <- vector("list", length(ids))
  names(map_list) <- ids
  cell_names <- vector("list", length(ids))

  for (i in seq_along(ids)) {
    sid <- ids[i]
    obj <- readRDS(as.character(manifest$rds_file[i]))
    fm <- validate_object(obj, manifest[i, , drop = FALSE], sid)
    map_list[[i]] <- fm

    cell_names[[i]] <- colnames(obj)
    rm(obj, fm)
    invisible(gc())
  }
  all_cell_names <- unlist(cell_names, use.names = FALSE)
  if (anyDuplicated(all_cell_names)) {
    stop("Cell names must be unique across samples.")
  }
  rm(cell_names, all_cell_names)

  all_map <- do.call(rbind, map_list)

  first_rows <- !duplicated(all_map$gene_id)
  canonical_map <- all_map[first_rows, c("gene_id", "gene_symbol"), drop = FALSE]
  rownames(canonical_map) <- NULL
  duplicated_symbol <- duplicated(canonical_map$gene_symbol) |
    duplicated(canonical_map$gene_symbol, fromLast = TRUE)
  canonical_map$feature_name <- canonical_map$gene_symbol
  canonical_map$feature_name[duplicated_symbol] <- paste0(
    canonical_map$gene_symbol[duplicated_symbol], "--",
    canonical_map$gene_id[duplicated_symbol]
  )
  # Sanitize feature names once, before Seurat replaces separators.

  canonical_map$feature_name <- gsub("[_|]", "-", canonical_map$feature_name)
  canonical_map$feature_name <- make.unique(canonical_map$feature_name, sep = ".dup")
  canonical_map$duplicated_gene_symbol <- duplicated_symbol
  if (anyDuplicated(canonical_map$gene_id) || anyDuplicated(canonical_map$feature_name)) {
    stop("Duplicate gene IDs or names after alignment.")
  }
  shared_gene_ids <- Reduce(intersect, lapply(map_list, function(x) x$gene_id))
  n_union <- nrow(canonical_map)
  n_intersection <- length(shared_gene_ids)
  message("Gene IDs in union: ", n_union,
          " | shared by all samples: ", n_intersection,
          " | IDs with duplicated symbols: ", sum(duplicated_symbol))
  rm(all_map, shared_gene_ids, duplicated_symbol)

  # 4. Rebuild each assay with the same cell order and RNA counts.
  message("Rebuilding singlet objects with consistent feature names.")
  object_list <- vector("list", length(ids))
  names(object_list) <- ids

  for (i in seq_along(ids)) {
    sid <- ids[i]
    message("[", i, "/", length(ids), "] ", sid)
    old_obj <- readRDS(as.character(manifest$rds_file[i]))
    fm <- validate_object(old_obj, manifest[i, , drop = FALSE], sid)
    counts <- get_counts(old_obj, sid)
    if (!identical(rownames(counts), rownames(fm))) {
      stop(sid, " feature order differs from the count matrix.")
    }
    idx <- match(fm$gene_id, canonical_map$gene_id)
    if (anyNA(idx) || anyDuplicated(idx)) stop(sid, " failed gene ID alignment.")
    rownames(counts) <- canonical_map$feature_name[idx]

    md <- old_obj[[]]
    md <- md[, setdiff(names(md), c("orig.ident", "nCount_RNA", "nFeature_RNA")), drop = FALSE]
    new_obj <- SeuratObject::CreateSeuratObject(
      counts = counts,
      project = sid,
      assay = "RNA",
      min.cells = 0,
      min.features = 0,
      meta.data = md
    )
    if (!identical(rownames(new_obj), canonical_map$feature_name[idx]) ||
        !identical(colnames(new_obj), colnames(old_obj)) ||
        !all(as.numeric(new_obj$nCount_RNA) == as.numeric(old_obj$nCount_RNA)) ||
        !all(as.numeric(new_obj$nFeature_RNA) == as.numeric(old_obj$nFeature_RNA))) {
      stop(sid, " changed cell names or count statistics during alignment.")
    }

    object_list[[i]] <- new_obj
    rm(old_obj, new_obj, counts, fm, md, idx)
    invisible(gc())
  }
  rm(map_list)

  # 5. Merge all sample layers and remove only genes with zero total counts.
  message("Merging 19 samples.")
  merged <- merge(
    x = object_list[[1]],
    y = unname(object_list[-1]),
    project = "GSE255460",
    merge.data = FALSE
  )
  rm(object_list)
  invisible(gc())
  DefaultAssay(merged) <- "RNA"

  if (ncol(merged) != sum(as.integer(manifest$n_cells))) {
    stop("Unexpected cell count after merging.")
  }

  merged <- SeuratObject::JoinLayers(merged, assay = "RNA")
  joined_counts_layers <- SeuratObject::Layers(merged[["RNA"]], search = "^counts$")
  if (length(joined_counts_layers) != 1L) stop("Could not join counts layers.")
  joined_counts <- SeuratObject::LayerData(
    merged, assay = "RNA", layer = joined_counts_layers
  )
  expressed <- Matrix::rowSums(joined_counts) > 0
  rm(joined_counts)
  if (!all(expressed)) {
    message("Removing genes with zero counts across all singlets: ", sum(!expressed))
    merged <- subset(merged, features = rownames(merged)[expressed])
  }

  feature_md <- canonical_map[
    match(rownames(merged[["RNA"]]), canonical_map$feature_name),
    c("gene_id", "gene_symbol", "feature_name", "duplicated_gene_symbol"),
    drop = FALSE
  ]
  if (anyNA(feature_md$gene_id)) stop("Could not recover gene IDs after merging.")
  rownames(feature_md) <- rownames(merged[["RNA"]])
  merged[["RNA"]] <- SeuratObject::AddMetaData(merged[["RNA"]], metadata = feature_md)

  merged$sample_id <- factor(as.character(merged$sample_id), levels = ids)
  donor_levels <- unique(as.character(manifest$donor_id))
  merged$donor_id <- factor(as.character(merged$donor_id), levels = donor_levels)
  merged$analysis_group <- factor(
    as.character(merged$analysis_group), levels = c("Control", "OA-NWB", "OA-WB")
  )
  merged$disease_status <- factor(
    as.character(merged$disease_status), levels = c("Control", "OA")
  )
  merged$region <- factor(
    as.character(merged$region), levels = c("Control", "NWB", "WB")
  )

  batch_values <- merged[[batch_variable, drop = TRUE]]
  if (anyNA(batch_values) || length(unique(batch_values)) < 2L) {
    stop("Missing or insufficient donor identities.")
  }
  merged[["RNA"]] <- split(merged[["RNA"]], f = batch_values)
  layers <- SeuratObject::Layers(merged[["RNA"]], search = "^counts[.]")
  if (length(layers) != length(donor_levels))
    stop("Expected one count layer per donor.")
  layer_donors <- vapply(layers, function(layer) {
    cells <- SeuratObject::Cells(merged[["RNA"]], layer = layer)
    donor <- unique(as.character(batch_values[match(cells, colnames(merged))]))
    if (length(donor) != 1L || anyNA(donor)) stop("Invalid donor layer: ", layer)
    donor
  }, character(1))
  if (!setequal(layer_donors, donor_levels)) stop("Donor layers do not match the manifest.")
  rm(batch_values, feature_md, canonical_map)
  invisible(gc())

  # 6. Normalize and select consensus HVGs across donors. Scale only HVGs.
  message("Log-normalizing each donor layer.")
  merged <- NormalizeData(
    merged,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
  )
  message("Selecting consensus variable features.")
  merged <- FindVariableFeatures(
    merged,
    selection.method = "vst",
    nfeatures = n_variable_features,
    verbose = TRUE
  )
  if (length(VariableFeatures(merged)) < 500L) {
    stop("Fewer than 500 consensus variable features.")
  }
  # Save layer statistics before joining the RNA layers for step 04.
  hvg_plot_data <- summarize_hvg(merged)
  message("Scaling variable features.")
  merged <- ScaleData(
    merged,
    features = VariableFeatures(merged),
    block.size = 1000,
    verbose = TRUE
  )
  message("Running PCA.")
  merged <- RunPCA(
    merged,
    features = VariableFeatures(merged),
    npcs = n_pcs,
    approx = TRUE,
    seed.use = seed,
    verbose = TRUE
  )
  if (ncol(Embeddings(merged, reduction = "pca")) < max(dims_use)) {
    stop("Insufficient PCs for dims_use.")
  }

  message("Computing the baseline UMAP from PCA.")
  merged <- RunUMAP(
    merged,
    reduction = "pca",
    dims = dims_use,
    reduction.name = "umap.unintegrated",
    reduction.key = "UMAPunint_",
    n.neighbors = umap_n_neighbors,
    min.dist = umap_min_dist,
    metric = "cosine",
    seed.use = seed,
    verbose = TRUE
  )

  # 7. Supply a temporary reduction so Harmony receives exactly the selected PCs.

  pca_input <- Embeddings(merged, reduction = "pca")[, dims_use, drop = FALSE]
  colnames(pca_input) <- paste0("PCAin_", seq_along(dims_use))
  merged[["pca.harmony.input"]] <- SeuratObject::CreateDimReducObject(
    embeddings = pca_input, assay = "RNA", key = "PCAin_"
  )
  rm(pca_input)
  message("Integrating by ", batch_variable, " with PCs 1-", max(dims_use), ".")

  harmony_args <- list(
    object = merged,
    method = Seurat::HarmonyIntegration,
    orig.reduction = "pca.harmony.input",
    new.reduction = "harmony",
    verbose = TRUE
  )
  if (!is.null(harmony_theta)) harmony_args$theta <- harmony_theta
  set.seed(seed)
  merged <- do.call(Seurat::IntegrateLayers, harmony_args)
  rm(harmony_args)
  merged[["pca.harmony.input"]] <- NULL
  if (!"harmony" %in% Reductions(merged) ||
      ncol(Embeddings(merged, reduction = "harmony")) != length(dims_use)) {
    stop("Unexpected Harmony embedding dimensions.")
  }

  message("Computing the Harmony neighbor graph, UMAP and Louvain clusters.")
  merged <- FindNeighbors(
    merged,
    reduction = "harmony",
    dims = dims_use,
    k.param = neighbor_k,
    graph.name = c("harmony_nn", "harmony_snn"),
    verbose = TRUE
  )
  merged <- RunUMAP(
    merged,
    reduction = "harmony",
    dims = dims_use,
    reduction.name = "umap.harmony",
    reduction.key = "UMAPh_",
    n.neighbors = umap_n_neighbors,
    min.dist = umap_min_dist,
    metric = "cosine",
    seed.use = seed,
    verbose = TRUE
  )
  for (i in seq_along(cluster_resolutions)) {
    merged <- FindClusters(
      merged,
      graph.name = "harmony_snn",
      resolution = cluster_resolutions[i],
      algorithm = 1,
      random.seed = seed,
      cluster.name = unname(cluster_columns[i]),
      verbose = TRUE
    )
  }
  active_column <- unname(cluster_columns[as.character(active_resolution)])
  merged$seurat_clusters <- merged[[active_column, drop = TRUE]]
  Idents(merged) <- "seurat_clusters"

  # Keep joined RNA counts and normalized expression for marker analysis.
  merged <- SeuratObject::JoinLayers(merged, assay = "RNA")

  # 8. Save a single final object before generating the diagnostic figures.
  if (!isTRUE(save_scaled_data)) {
    merged[["RNA"]]$scale.data <- NULL
    invisible(gc())
  }
  merged@misc$step03 <- list(
    input_qc_thresholds = qc_expected,
    donor_layers = layer_donors,
    stage = "merged_normalized_PCA_Harmony_UMAP_clusters",
    run_id = format(Sys.time(), "%Y%m%d_%H%M%S"),
    input_manifest = normalizePath(manifest_path, winslash = "/"),
    input_qc_run_id = as.character(manifest$qc_run_id[1]),
    input_doublet_method = "DoubletFinder",
    input_doublet_version = "2.0.4",
    feature_alignment = "gene_id; C1-preferred gene symbol; duplicated symbols retain gene_id suffix",
    n_gene_ids_union_before_zero_filter = n_union,
    n_gene_ids_intersection_all_samples = n_intersection,
    normalization = "LogNormalize",
    scale_factor = 10000,
    n_variable_features_requested = n_variable_features,
    n_variable_features_used = length(VariableFeatures(merged)),
    n_pcs = n_pcs,
    dims_use = dims_use,
    harmony_input_dims = dims_use,
    batch_variable = batch_variable,
    harmony_theta = if (is.null(harmony_theta)) "default" else harmony_theta,
    umap_n_neighbors = umap_n_neighbors,
    umap_min_dist = umap_min_dist,
    neighbor_k = neighbor_k,
    cluster_resolutions = cluster_resolutions,
    active_resolution = active_resolution,
    seed = seed,
    scaled_data_saved = isTRUE(save_scaled_data),
    hvg_plot_data = hvg_plot_data,
    cluster_columns = cluster_columns,
    package_versions = vapply(
      required, function(p) as.character(utils::packageVersion(p)), character(1)
    )
  )
  tmp <- tempfile(tmpdir = out_dir, fileext = ".partial")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(merged, tmp, compress = "gzip")
  if (!isTRUE(file.size(tmp) > 0)) stop("Integrated RDS write failed.")
  if (file.exists(out_rds) && !isTRUE(overwrite_outputs)) stop("Output already exists.")
  if (!file.rename(tmp, out_rds)) stop("Cannot finalize integrated RDS: ", out_rds)
  # If plotting fails, use plots_only to reuse the saved analysis.

  draw_four_pdfs(merged)

  message("Step 03 complete. Cells: ", ncol(merged), " | genes: ", nrow(merged))

  message("Active clustering: ", active_column)
  message("Cells per sample")
  print(table(merged$sample_id))
  message("Cells per cluster")
  print(table(merged$seurat_clusters))
  message("Step 04 input: ", out_rds)
  message("Diagnostic figures: ", fig_dir)

  invisible(NULL)
}

run_harmony_integration()
