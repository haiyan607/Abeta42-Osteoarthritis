# GSE255460 | 01 | Import 19 cartilage samples (11 donors) before QC
# RStudio: open the repository root and Source this file, or set work_dir below.
# CLI: Rscript code/08_GSE255460/01_read_data.R [GSE255460_work_directory]
# Requirements: SeuratObject >= 5 and Matrix (installed with Seurat v5).
# No cell/gene filtering, published cell selection, normalization or clustering.
# Keep the generated 01_read_data directory local. Step 02 uses its manifest.

# Set to your existing GSE255460 directory if it is outside the repository.
work_dir <- NULL
download_raw <- FALSE  # TRUE allows a missing ~1.09 GB GEO archive to be downloaded.

run_import <- function(work_dir = NULL, download_raw = FALSE) {
  if (!requireNamespace("SeuratObject", quietly = TRUE) ||
      packageVersion("SeuratObject") < "5.0.0" ||
      !requireNamespace("Matrix", quietly = TRUE))
    stop("Install SeuratObject >= 5 and Matrix before running this script.")
  old <- options(Seurat.object.assay.version = "v5", stringsAsFactors = FALSE)
  on.exit(options(old), add = TRUE)

  # Support both the original GSE255460 project and the GitHub layout.
  if (is.null(work_dir)) {
    root <- getwd()
    if (basename(root) == "08_GSE255460" && basename(dirname(root)) == "code")
      root <- dirname(dirname(root))
    if (tolower(basename(root)) == "code") root <- dirname(root)
    work_dir <- if (dir.exists(file.path(root, "00.raw_data")) ||
                    dir.exists(file.path(root, "01.matrix_files"))) root else
      file.path(root, "data", "GSE255460")
  }
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  work_dir <- normalizePath(work_dir, winslash = "/", mustWork = TRUE)
  raw_dir <- file.path(work_dir, "00.raw_data")
  matrix_dir <- file.path(work_dir, "01.matrix_files")
  out_dir <- file.path(work_dir, "01_read_data")
  sample_dir <- file.path(out_dir, "sample_rds")
  for (path in c(raw_dir, matrix_dir, sample_dir)) {
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE))
      stop("Cannot create directory: ", path)
  }
  message("Working directory: ", work_dir)

  # 1. GEO sample order, GSM8072834 through GSM8072852.
  # Each OA donor contributed a non-weight-bearing and a weight-bearing sample.
  donor <- c(paste0("C", 1:3), paste0("OA", rep(1:8, each = 2)))
  region <- c(rep("Control", 3), rep(c("NWB", "WB"), 8))
  meta <- data.frame(
    GSM = paste0("GSM", 8072834:8072852),
    sample_id = c(donor[1:3], paste0(donor[4:19], "-", rep(1:2, 8))),
    donor_id = donor,
    disease_status = ifelse(region == "Control", "Control", "OA"),
    region = region,
    analysis_group = ifelse(region == "Control", "Control", paste0("OA-", region)),
    stringsAsFactors = FALSE
  )
  stopifnot(nrow(meta) == 19L, !anyDuplicated(meta$sample_id),
            length(unique(donor)) == 11L, all(table(donor[4:19], region[4:19]) == 1L))
  prefix <- paste(meta$GSM, meta$sample_id, sep = "_")
  manifest <- meta
  manifest$matrix_file <- file.path(matrix_dir, paste0(prefix, "_matrix.mtx.gz"))
  manifest$features_file <- file.path(matrix_dir, paste0(prefix, "_features.tsv.gz"))
  manifest$barcodes_file <- file.path(matrix_dir, paste0(prefix, "_barcodes.tsv.gz"))
  manifest$rds_file <- file.path(sample_dir, paste0(meta$sample_id, "_raw.rds"))
  manifest$status <- "pending"
  manifest$n_cells <- manifest$n_genes <- NA_integer_
  manifest_file <- file.path(out_dir, "01_sample_manifest.rds")

  # 2. Extract only the 57 expected GEO members. Do not unpack the inner gzip files.
  paths <- c(manifest$matrix_file, manifest$features_file, manifest$barcodes_file)
  archive <- file.path(raw_dir, "GSE255460_RAW.tar")
  url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255460/suppl/GSE255460_RAW.tar"
  incomplete <- function(x) !file.exists(x) | is.na(file.size(x)) | file.size(x) <= 0
  if (any(incomplete(paths))) {
    if (!file.exists(archive) && download_raw) {
      timeout <- options(timeout = max(3600, getOption("timeout")))
      on.exit(options(timeout), add = TRUE)
      tmp <- tempfile(tmpdir = raw_dir, fileext = ".tar")
      on.exit(unlink(tmp), add = TRUE)
      if (utils::download.file(url, tmp, mode = "wb") != 0L ||
          !all(basename(paths) %in% utils::untar(tmp, list = TRUE, tar = "internal")))
        stop("Incomplete GEO download.")
      if (!file.rename(tmp, archive)) stop("Cannot save the downloaded archive.")
    }
    if (!file.exists(archive)) stop("Place ", url, " at ", archive, " or set download_raw <- TRUE.")
    if (file.size(archive) != 1092177920)
      warning("Archive size differs from the original GEO file list. Checking contents.")
    members <- utils::untar(archive, list = TRUE, tar = "internal")
    if (!all(basename(paths) %in% members)) stop("GEO archive is missing required files.")
    missing <- basename(paths[incomplete(paths)])
    status <- utils::untar(archive, files = missing, exdir = matrix_dir, tar = "internal")
    if (status != 0L || any(incomplete(paths))) stop("Incomplete extraction. Check the archive.")
  }

  # 3. Validate input annotations without dropping rows or merging duplicated symbols.
  read_features <- function(path) {
    x <- read.delim(path, header = FALSE, quote = "", comment.char = "",
                    colClasses = "character", na.strings = character(), fill = FALSE)
    if (ncol(x) < 2L || !nrow(x) || any(!nzchar(x[[1]])) || any(!nzchar(x[[2]])) ||
        anyDuplicated(x[[1]]) || (ncol(x) >= 3L && any(x[[3]] != "Gene Expression")))
      stop("Check feature IDs, symbols and types: ", path)
    data.frame(gene_id = x[[1]], gene_symbol = x[[2]],
               row.names = make.unique(gsub("[_|]", "-", x[[2]])))
  }
  read_counts <- function(path, features, cells) {
    con <- gzfile(path, "rt")
    on.exit(close(con))
    mat <- Matrix::readMM(con)
    if (nrow(mat) != nrow(features) || ncol(mat) != length(cells) ||
        !inherits(mat, "sparseMatrix") || any(!is.finite(mat@x)) || any(mat@x < 0))
      stop("Invalid matrix or mismatched features/barcodes: ", path)
    mat <- methods::as(mat, "CsparseMatrix")
    dimnames(mat) <- list(rownames(features), cells)
    mat
  }

  # Write to a temporary file on the same volume before publishing the result.
  save_checked <- function(x, path) {
    temp <- tempfile(tmpdir = dirname(path), fileext = ".partial")
    on.exit(unlink(temp))
    saveRDS(x, temp, compress = "gzip")
    if (!file.rename(temp, path)) stop("Cannot update ", path, ". Check write permissions.")
  }

  # 4. Read one sample at a time. Existing objects are never silently replaced.
  tag <- "GSE255460_step01_unfiltered_v2"
  process_sample <- function(row) {
    sid <- row$sample_id
    files <- c(row$matrix_file, row$features_file, row$barcodes_file)
    sizes <- unname(file.size(files))
    hashes <- unname(tools::md5sum(files))
    if (anyNA(hashes)) stop("Cannot read source files for ", sid)
    fm <- read_features(row$features_file)
    bc <- readLines(row$barcodes_file, warn = FALSE)
    if (!length(bc) || any(!nzchar(bc)) || anyDuplicated(bc)) stop("Invalid barcodes: ", sid)
    cells <- paste(sid, bc, sep = "_")
    existing <- file.exists(row$rds_file)
    conflict <- function() stop("Existing object failed validation: ", row$rds_file,
                                ". Check it and move it to a backup location before rebuilding.")
    if (existing) {
      obj <- tryCatch(readRDS(row$rds_file), error = function(e) conflict())
      if (!inherits(obj, "Seurat") || !"RNA" %in% names(obj) ||
          !identical(obj@misc$source_sizes, sizes)) conflict()
      if (identical(obj@misc$step01_tag, tag)) {
        if (!identical(obj@misc$source_md5, hashes)) conflict()
      } else if (identical(obj@misc$step01_tag, "GSE255460_step01_unfiltered_v1")) {
        # Legacy objects contain only byte sizes. Verify counts before reusing them.
        message("Checking legacy counts for ", sid)
        original <- read_counts(row$matrix_file, fm, cells)
        stored <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
        if (!identical(dimnames(stored), dimnames(original)) ||
            !identical(stored@p, original@p) || !identical(stored@i, original@i) ||
            !identical(stored@x, original@x)) conflict()
        rm(original, stored)
      } else conflict()
    } else {
      counts <- read_counts(row$matrix_file, fm, cells)
      obj <- SeuratObject::CreateSeuratObject(
        counts = counts, assay = "RNA", project = sid, min.cells = 0, min.features = 0
      )
      rm(counts)
      obj$barcode_original <- bc
      for (field in names(meta)) obj[[field]] <- row[[field]]
      obj$dataset <- "GSE255460"
      obj$tissue <- "Cartilage"
      obj[["RNA"]] <- SeuratObject::AddMetaData(obj[["RNA"]], metadata = fm)
      obj@misc$step01_tag <- tag
      obj@misc$source_sizes <- sizes
      obj@misc$source_md5 <- hashes
    }

    # Check sample labels, feature order and the single RNA counts layer.
    md <- obj[[]]
    feature_md <- obj[["RNA"]][[]]
    if (!identical(rownames(md), cells) || !identical(md$barcode_original, bc) ||
        !identical(rownames(feature_md), rownames(fm)) ||
        !identical(feature_md$gene_id, fm$gene_id) ||
        !identical(feature_md$gene_symbol, fm$gene_symbol) ||
        !identical(SeuratObject::Layers(obj[["RNA"]], search = NA), "counts")) conflict()
    for (field in names(meta)) {
      if (!identical(unique(as.character(md[[field]])), row[[field]])) conflict()
    }
    x <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
    if (!inherits(x, "sparseMatrix") || !identical(colnames(x), cells) ||
        !identical(rownames(x), rownames(fm))) conflict()
    # Retain zero-UMI cells. Percentages for those cells are undefined.
    umi <- Matrix::colSums(x)
    if (!all(umi == md$nCount_RNA) || !all(diff(x@p) == md$nFeature_RNA)) conflict()
    percentage <- function(pattern) {
      idx <- grepl(pattern, fm$gene_symbol)
      if (!any(idx)) return(rep(NA_real_, length(umi)))
      val <- 100 * (Matrix::colSums(x[idx, , drop = FALSE]) / umi)
      val[umi == 0] <- NA_real_
      unname(val)
    }
    if (!any(grepl("^MT-", fm$gene_symbol))) stop("No mitochondrial features for ", sid)
    mt <- percentage("^MT-")
    ribo <- percentage("^RP[SL][0-9]")
    if (existing) {
      if (!isTRUE(all.equal(md$percent.mt, mt, tolerance = 1e-8)) ||
          !isTRUE(all.equal(md$percent.ribo, ribo, tolerance = 1e-8))) conflict()
    } else {
      obj$percent.mt <- mt
      obj$percent.ribo <- ribo
      save_checked(obj, row$rds_file)
    }
    data.frame(sample_id = sid, donor_id = row$donor_id, disease_status = row$disease_status,
               region = row$region, n_cells = ncol(x), n_genes = nrow(x),
               n_zero_UMI = sum(umi == 0), median_nFeature_RNA = median(md$nFeature_RNA),
               median_nCount_RNA = median(umi), median_percent_mt = median(mt, na.rm = TRUE),
               median_percent_ribo = median(ribo, na.rm = TRUE))
  }

  # 5. Each validated sample RDS is a checkpoint. Update the complete index last.
  rows <- vector("list", nrow(meta))
  for (i in seq_len(nrow(meta))) {
    message("[", i, "/19] ", meta$sample_id[i])
    rows[[i]] <- process_sample(manifest[i, ])
    invisible(gc())
  }
  qc <- do.call(rbind, rows)
  manifest$n_cells <- qc$n_cells
  manifest$n_genes <- qc$n_genes
  manifest$status <- "complete"
  stopifnot(all(file.exists(manifest$rds_file)), all(manifest$n_cells > 0))
  save_checked(qc, file.path(out_dir, "01_initial_QC_summary.rds"))
  save_checked(manifest, manifest_file)
  print(qc, row.names = FALSE)
  print(aggregate(n_cells ~ analysis_group, data = manifest, FUN = sum))
  message("19 samples | 11 donors | ", sum(qc$n_cells), " cells before QC")
  message("Step 02 input: ", manifest_file)
  invisible(manifest)
}

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args)) work_dir <- args[1L]
manifest_01 <- run_import(work_dir, download_raw)
