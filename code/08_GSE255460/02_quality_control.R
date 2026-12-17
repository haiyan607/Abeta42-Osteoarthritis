# GSE255460 | 02 | Per-sample quality control and DoubletFinder
# Input: 01_read_data/01_sample_manifest.rds from 01_read_data.R.
# Full run: Rscript code/08_GSE255460/02_quality_control.R [work_directory]
# Check only: add --basic-only to print pre-doublet counts without writing files.
# RStudio: Source from the project root or set work_dir to your existing directory.
# Dependencies for the full run (install once in a fresh R session):
# install.packages(c("Seurat", "ggplot2", "remotes"))
# remotes::install_github("chris-mcginnis-ucsf/DoubletFinder",
#   ref = "ba5d0927c5d1ce8bd64a132721362a674447d600", upgrade = "never")
# Outputs: 19 singlet RDS files, 02_singlet_manifest.rds, 02_QC_results.rds
# and 02_QC_report.pdf in 02_QC/. No input RDS is modified.

work_dir <- NULL
basic_only <- FALSE
overwrite_outputs <- FALSE  # Set TRUE only to deliberately replace a previous run.
seed <- 123L
scatter_cells_per_sample <- 1000L

# These are the cutoffs used in this reanalysis. All bounds are inclusive.
# No upper cap for UMIs, features or ribosomal percentage is applied by default.
qc_default <- list(min_features = 400, max_features = Inf,
                   min_counts = 2000, max_counts = Inf,
                   max_mt = 10, max_ribo = Inf)
qc_override <- data.frame(sample_id = character())

# DoubletFinder parameters. Each cartilage sample is treated as one capture.
# pN controls artificial doublets. The expected rate is an estimate based on
# cells before basic QC. The number of calls uses the cells retained after QC.
# Leave the named override vectors empty to reproduce the original settings.
df_required_version <- "2.0.4"
df_reference_commit <- "ba5d0927c5d1ce8bd64a132721362a674447d600"
df_nfeatures <- 2000L
df_npcs_compute <- 50L
df_pcs <- 1:20
df_cluster_resolution <- 0.5
df_pN <- 0.25
df_pK_by_sample <- c()
df_use_homotypic <- TRUE
df_rate_by_sample <- c()
df_rate_per_1000 <- 0.008
df_recovered_cells_by_sample <- c()

run_full_qc <- function(work_dir, basic_only = FALSE) {
  if (is.null(work_dir)) {
    root <- getwd()
    if (basename(root) == "08_GSE255460" && basename(dirname(root)) == "code")
      root <- dirname(dirname(root))
    if (tolower(basename(root)) == "code") root <- dirname(root)
    work_dir <- if (file.exists(file.path(root, "01_read_data", "01_sample_manifest.rds")))
      root else file.path(root, "data", "GSE255460")
  }
  work_dir <- normalizePath(work_dir, winslash = "/", mustWork = TRUE)
  required <- c("SeuratObject", "Matrix")
  if (!basic_only) required <- c(required, "Seurat", "ggplot2", "DoubletFinder")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the missing packages: ", paste(missing, collapse = ", "))
  if (packageVersion("SeuratObject") < "5.0.0") stop("SeuratObject >= 5 is required.")
  if (!basic_only) {
    if (packageVersion("Seurat") < "5.0.0") stop("Seurat >= 5 is required.")
    if (as.character(packageVersion("DoubletFinder")) != df_required_version)
      stop("Install the specified DoubletFinder 2.0.4 revision and restart R.")
    suppressPackageStartupMessages(library(Seurat))
    suppressPackageStartupMessages(library(ggplot2))
    old <- options(Seurat.object.assay.version = "v5")
    on.exit(options(old), add = TRUE)
    if (requireNamespace("future", quietly = TRUE)) {
      old_plan <- future::plan("sequential")
      on.exit(future::plan(old_plan), add = TRUE)
    }
    set.seed(seed)
  }

  # 1. Check study design and reconstruct local paths after moving the project.
  manifest_path <- file.path(work_dir, "01_read_data", "01_sample_manifest.rds")
  if (!file.exists(manifest_path)) stop("Missing step 01 index: ", manifest_path)
  raw_manifest <- readRDS(manifest_path)
  meta_fields <- c("sample_id", "donor_id", "disease_status", "region", "analysis_group")
  needed <- c(meta_fields, "rds_file", "status", "n_cells")
  if (!is.data.frame(raw_manifest) || !all(needed %in% names(raw_manifest)))
    stop("Incomplete step 01 manifest.")
  if (nrow(raw_manifest)!=19L || anyNA(raw_manifest[, needed]) ||
      anyDuplicated(raw_manifest$sample_id) || any(raw_manifest$status!="complete"))
    stop("Expected 19 complete step 01 records.")
  expected <- c(paste0("C", 1:3), paste0("OA", rep(1:8, each = 2), "-", rep(1:2, 8)))
  ids <- as.character(raw_manifest$sample_id)
  if (!setequal(ids, expected)) stop("Unexpected samples in the step 01 manifest.")
  raw_manifest <- raw_manifest[match(expected, ids), , drop = FALSE]
  ids <- expected
  expected_region <- c(rep("Control", 3), rep(c("NWB", "WB"), 8))
  expected_group <- c(rep("Control", 3), rep(c("OA-NWB", "OA-WB"), 8))
  if (any(raw_manifest$analysis_group != expected_group) ||
      any(raw_manifest$region != expected_region) ||
      any(raw_manifest$donor_id != sub("-[12]$", "", ids)) ||
      any(raw_manifest$disease_status != c(rep("Control", 3), rep("OA", 16))))
    stop("Check the paired OA samples and control assignments in step 01.")
  raw_manifest$rds_file <- file.path(work_dir, "01_read_data", "sample_rds",
                                    paste0(ids, "_raw.rds"))
  absent <- raw_manifest$rds_file[!file.exists(raw_manifest$rds_file)]
  if (length(absent)) stop("Missing step 01 RDS: ", paste(absent, collapse = ", "))
  save_checked <- function(object, path) {
    tmp <- tempfile(tmpdir = dirname(path), fileext = ".partial")
    on.exit(unlink(tmp))
    saveRDS(object, tmp, compress = "gzip")
    if (!file.rename(tmp, path)) stop("Could not write ", path)
  }

  if (!"sample_id" %in% names(qc_override) || anyNA(qc_override$sample_id) ||
      anyDuplicated(qc_override$sample_id) || any(!qc_override$sample_id %in% ids) ||
      any(!names(qc_override) %in% c("sample_id", names(qc_default))))
    stop("Invalid QC override or sample name.")
  thresholds <- data.frame(sample_id=ids, stringsAsFactors=FALSE)
  for (nm in names(qc_default)) thresholds[[nm]] <- qc_default[[nm]]
  for (j in seq_len(nrow(qc_override))) {
    i <- match(qc_override$sample_id[j], ids)
    for (nm in setdiff(names(qc_override), "sample_id")) {
      val <- qc_override[[nm]][j]
      if (!is.na(val)) thresholds[i,nm] <- val
    }
  }
  if (!all(vapply(thresholds[-1], is.numeric, logical(1))) ||
      anyNA(thresholds) || any(as.matrix(thresholds[-1])<0) ||
      any(!is.finite(thresholds$min_features)) || any(!is.finite(thresholds$min_counts)) ||
      any(thresholds$min_features > thresholds$max_features) ||
      any(thresholds$min_counts > thresholds$max_counts)) stop("Invalid QC thresholds.")
  scalar_number <- function(x, lower=0, upper=Inf) {
    is.numeric(x) && length(x)==1L && is.finite(x) && x>lower && x<upper
  }
  check_named <- function(x, name, upper=1) {
    if (!length(x)) return(invisible(NULL))
    if (is.null(names(x)) || anyDuplicated(names(x)) || any(!names(x) %in% ids) ||
        !all(vapply(as.list(x), scalar_number, logical(1), upper=upper)))
      stop(name, " must contain valid positive values named by sample ID.")
  }
  check_named(df_rate_by_sample, "df_rate_by_sample", upper=0.5)
  check_named(df_pK_by_sample, "df_pK_by_sample")
  check_named(df_recovered_cells_by_sample, "df_recovered_cells_by_sample", upper=Inf)
  if (!scalar_number(df_rate_per_1000, upper=1) || !scalar_number(df_pN, upper=0.5) ||
      !scalar_number(df_cluster_resolution) || !scalar_number(df_nfeatures, lower=499) ||
      !scalar_number(df_npcs_compute, lower=1) ||
      df_nfeatures!=as.integer(df_nfeatures) || df_npcs_compute!=as.integer(df_npcs_compute) ||
      !is.numeric(df_pcs) || !length(df_pcs) || any(!is.finite(df_pcs)) ||
      !identical(as.integer(df_pcs), seq_len(max(df_pcs))) ||
      any(df_pcs!=as.integer(df_pcs)) || max(df_pcs)>df_npcs_compute ||
      !is.logical(df_use_homotypic) || length(df_use_homotypic)!=1L || is.na(df_use_homotypic))
    stop("Invalid DoubletFinder parameters. Use consecutive PCs starting at 1.")
  stopifnot(length(scatter_cells_per_sample)==1L, scatter_cells_per_sample>=1)

  out_dir <- file.path(work_dir, "02_QC")
  sample_dir <- file.path(out_dir, "sample_rds")
  out_manifest_path <- file.path(out_dir, "02_singlet_manifest.rds")
  summary_path <- file.path(out_dir, "02_QC_results.rds")
  pdf_path <- file.path(out_dir, "02_QC_report.pdf")
  outputs <- file.path(sample_dir, paste0(ids, "_singlet.rds"))
  all_outputs <- c(outputs, out_manifest_path, summary_path, pdf_path)
  if (!basic_only) {
    if (any(file.exists(all_outputs)) && !isTRUE(overwrite_outputs))
      stop("QC outputs already exist. Back them up before explicitly enabling overwrite_outputs.")
    dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(sample_dir)) stop("Cannot create the QC directory.")
  }
  # Step 03 reads only a fully completed manifest from a single QC run.
  result_manifest <- raw_manifest
  result_manifest$raw_rds_file <- raw_manifest$rds_file
  result_manifest$rds_file <- outputs
  result_manifest$n_cells_raw <- raw_manifest$n_cells
  result_manifest$n_cells <- NA_integer_
  result_manifest$status <- "pending"
  result_manifest$qc_run_id <- format(Sys.time(), "%Y%m%d_%H%M%S")
  result_manifest$doublet_method <- "DoubletFinder"
  result_manifest$doublet_version <- df_required_version
  for (nm in names(qc_default)) result_manifest[[paste0("qc_",nm)]] <- thresholds[[nm]]
  if (!basic_only) save_checked(result_manifest, out_manifest_path)
  basic_counts <- integer(length(ids))

  metrics <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo")
  qc_list <- stats_list <- audit_list <- changes <- vector("list", length(ids))
  df_audit_list <- pk_list <- elbow_list <- vector("list", length(ids))
  names(changes) <- ids
  ref <- NULL
  get_counts <- function(obj) {
    layers <- SeuratObject::Layers(obj[["RNA"]], search = NA)
    if (!identical(layers, "counts")) stop("Expected one raw RNA counts layer.")
    SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  }

  # 2. Select pK within each sample. For a tie, use the smaller pK.
  select_pk <- function(model, sid, model_seed) {
    if (sid %in% names(df_pK_by_sample)) {
      pk <- unname(df_pK_by_sample[[sid]])
      return(list(pK=pk, selection="manual", edge_peak=NA,
        scan=data.frame(sample_id=sid, pK=pk, BCmetric=NA_real_, selected=TRUE)))
    }
    set.seed(model_seed)
    # Limit the parameter sweep to one core. The fitted model uses all QC-passing cells.
    sweep <- DoubletFinder::paramSweep(model, PCs=df_pcs, sct=FALSE, num.cores=1)
    sweep_stats <- DoubletFinder::summarizeSweep(sweep, GT=FALSE)
    rm(sweep)
    invisible(gc())
    # Suppress the screen plot created by find.pK. The PDF contains all scan curves.
    get_bc <- function(x) {
      grDevices::pdf(file=NULL)
      on.exit(grDevices::dev.off(), add=TRUE)
      DoubletFinder::find.pK(x)
    }
    bc <- get_bc(sweep_stats)
    bc$pK <- as.numeric(as.character(bc$pK))
    bc$BCmetric <- as.numeric(bc$BCmetric)
    valid <- is.finite(bc$pK) & bc$pK>0 & bc$pK<1 & is.finite(bc$BCmetric)
    if (!any(valid)) stop(sid, ": no finite BCmetric values.")
    if (any(!valid)) warning(sid, ": non-finite pK statistics excluded from selection.")
    candidates <- bc[valid, , drop=FALSE]
    candidates <- candidates[order(-candidates$BCmetric, candidates$pK), , drop=FALSE]
    pk <- candidates$pK[1]
    edge <- pk %in% range(bc$pK[is.finite(bc$pK)])
    if (edge) message(sid, ": pK peak at scan boundary. Review the curve.")
    list(pK=pk, selection="BCmetric_max", edge_peak=edge,
         scan=data.frame(sample_id=sid, pK=bc$pK, BCmetric=bc$BCmetric,
                         selected=bc$pK==pk))
  }

  # 3. Use a separate model for prediction and retain the original feature map.
  run_doubletfinder <- function(obj, sid, n_raw, model_seed) {
    counts <- get_counts(obj)
    if (!inherits(counts, "sparseMatrix")) stop(sid, ": expected sparse counts.")
    expressed <- Matrix::rowSums(counts)>0
    model <- Seurat::CreateSeuratObject(counts=counts[expressed,,drop=FALSE],
                                      min.cells=0, min.features=0, project=sid)
    rm(counts)
    if (nrow(model)<500L || ncol(model)<=df_npcs_compute+1L)
      stop(sid, ": insufficient genes or cells for PCA.")
    set.seed(model_seed)
    model <- Seurat::NormalizeData(model, normalization.method="LogNormalize",
                                   scale.factor=10000, verbose=FALSE)
    model <- Seurat::FindVariableFeatures(model, selection.method="vst",
                                          nfeatures=df_nfeatures, verbose=FALSE)
    model <- Seurat::ScaleData(model, features=SeuratObject::VariableFeatures(model),
                               block.size=1000, verbose=FALSE)
    model <- Seurat::RunPCA(model, features=SeuratObject::VariableFeatures(model),
                            npcs=df_npcs_compute, seed.use=model_seed, verbose=FALSE)
    if (ncol(SeuratObject::Embeddings(model,"pca"))<max(df_pcs))
      stop(sid, ": insufficient principal components.")
    stdev <- SeuratObject::Stdev(model[["pca"]])
    elbow <- data.frame(sample_id=sid, PC=seq_along(stdev), SD=stdev)
    model <- Seurat::FindNeighbors(model, reduction="pca", dims=df_pcs,
                                   k.param=20, verbose=FALSE)
    model <- Seurat::FindClusters(model, resolution=df_cluster_resolution,
                                  algorithm=1, random.seed=model_seed, verbose=FALSE)
    preliminary <- as.character(SeuratObject::Idents(model))
    homotypic <- DoubletFinder::modelHomotypic(preliminary)
    n_reference <- n_raw
    if (sid %in% names(df_recovered_cells_by_sample))
      n_reference <- unname(df_recovered_cells_by_sample[[sid]])
    if (sid %in% names(df_rate_by_sample)) {
      rate <- unname(df_rate_by_sample[[sid]])
      rate_source <- "manual"
    } else {
      rate <- df_rate_per_1000*n_reference/1000
      rate_source <- "10X_approximation"
    }
    if (!is.finite(rate) || rate<=0 || rate>=0.5)
      stop(sid, ": invalid expected doublet rate. Check capture details.")
    n_exp <- as.integer(round(rate*ncol(model)))
    n_adj <- as.integer(round(n_exp*(1-homotypic)))
    if (n_exp<1L || n_exp>=ncol(model) || (df_use_homotypic && n_adj<1L))
      stop(sid, ": invalid expected doublet count. Review the rate and preliminary clusters.")
    selected_pk <- select_pk(model, sid, model_seed)
    pk <- selected_pk$pK
    n_merged <- ncol(model)+round(ncol(model)/(1-df_pN)-ncol(model))
    if (round(n_merged*pk)<1L || round(n_merged*pk)>=n_merged)
      stop(sid, ": invalid neighborhood size.")
    message(sid, " | pK=", pk, " | expected rate=", round(100*rate,2),
            "% | nExp=", n_exp, " | adjusted nExp=", n_adj,
            " | distance matrix alone: ", round(8*n_merged^2/1024^3,2), " GiB")
    set.seed(model_seed)
    # DoubletFinder 2.0.4 expects FALSE for the first pass, then a pANN column name.
    model <- DoubletFinder::doubletFinder(model, PCs=df_pcs, pN=df_pN, pK=pk,
                  nExp=n_exp, reuse.pANN=FALSE, sct=FALSE)
    score_col <- paste("pANN", df_pN, pk, n_exp, sep="_")
    class_col <- paste("DF.classifications", df_pN, pk, n_exp, sep="_")
    if (!all(c(score_col,class_col) %in% names(model[[]])))
      stop(sid, ": missing DoubletFinder output columns.")
    unadjusted <- as.character(model[[class_col,drop=TRUE]])
    adjusted <- unadjusted
    if (n_adj==0L) adjusted[] <- "Singlet"
    if (n_adj>0L && n_adj!=n_exp) {
      model <- DoubletFinder::doubletFinder(model, PCs=df_pcs, pN=df_pN, pK=pk,
                   nExp=n_adj, reuse.pANN=score_col, sct=FALSE)
      adjusted <- as.character(model[[paste("DF.classifications",df_pN,pk,n_adj,sep="_"),drop=TRUE]])
    }
    labels <- if (df_use_homotypic) adjusted else unadjusted
    scores <- as.numeric(model[[score_col,drop=TRUE]])
    expected_called <- if (df_use_homotypic) n_adj else n_exp
    if (anyNA(labels) || any(!labels %in% c("Singlet","Doublet")) ||
        any(!is.finite(scores)) || any(scores<0 | scores>1) ||
        sum(labels=="Doublet")!=expected_called)
      stop(sid, ": invalid DoubletFinder predictions.")
    calls <- data.frame(cell_id=colnames(model), DoubletFinder.pANN=scores,
      DoubletFinder.class=labels, DoubletFinder.class_unadjusted=unadjusted,
      DoubletFinder.class_adjusted=adjusted, DF_precluster=preliminary)
    audit <- data.frame(sample_id=sid, n_reference=n_reference, n_model=ncol(model),
      rate=rate, rate_source=rate_source, pN=df_pN, pK=pk,
      pK_selection=selected_pk$selection, pK_edge_peak=selected_pk$edge_peak,
      n_preclusters=length(unique(preliminary)), homotypic_prop=homotypic,
      nExp_unadjusted=n_exp, nExp_adjusted=n_adj,
      nExp_used=if(df_use_homotypic) n_adj else n_exp,
      classification_used=if(df_use_homotypic) "homotypic_adjusted" else "unadjusted",
      nfeatures_used=length(SeuratObject::VariableFeatures(model)))
    rm(model)
    invisible(gc())
    list(calls=calls, audit=audit, pk_scan=selected_pk$scan, elbow=elbow)
  }

  # 4. Process samples independently. Keep the two OA regions separate.
  for (i in seq_along(ids)) {
    sid <- ids[i]
    message("\n[", i, "/", length(ids), "] ", sid, " | reading the raw object")
    obj <- readRDS(raw_manifest$rds_file[i])
    if (!inherits(obj, "Seurat") || !"RNA" %in% names(obj)) stop("Expected a Seurat RNA object: ",sid)
    if (!is.null(obj@misc$step02) || "DoubletFinder.class" %in% names(obj[[]]))
      stop("Use an unfiltered step 01 RDS for ", sid)
    md <- obj[[]]
    if (!all(c(meta_fields, metrics) %in% names(md)) ||
        ncol(obj)!=raw_manifest$n_cells[i] || ncol(obj)==0L)
      stop("Cell count or metadata differ from step 01: ",sid)
    for (nm in meta_fields) {
      if (anyNA(md[[nm]]) || any(as.character(md[[nm]])!=as.character(raw_manifest[[nm]][i])))
        stop("Sample assignment mismatch: ", sid, " / ", nm)
    }
    if (!all(vapply(md[,metrics], is.numeric, logical(1)))) stop("Expected numeric metrics: ",sid)

    # Compare gene IDs with C1. Step 03 resolves naming differences during integration.
    fm <- obj[["RNA"]][[]]
    if (!all(c("gene_id", "gene_symbol") %in% names(fm)))
      stop("Missing gene_id/gene_symbol: ",sid)
    fm <- fm[rownames(obj[["RNA"]]), c("gene_id", "gene_symbol"), drop=FALSE]
    fm[] <- lapply(fm, as.character)
    if (anyNA(fm) || any(fm$gene_id=="") || any(fm$gene_symbol=="") || anyDuplicated(fm$gene_id))
      stop("Missing or duplicated gene IDs: ", sid)
    if (is.null(ref)) ref <- fm
    ix <- match(fm$gene_id, ref$gene_id)
    shared <- which(!is.na(ix))
    changed <- shared[fm$gene_symbol[shared]!=ref$gene_symbol[ix[shared]]]
    changes[[i]] <- data.frame(gene_id=fm$gene_id[changed],
                              symbol_in_sample=fm$gene_symbol[changed],
                              symbol_in_C1=ref$gene_symbol[ix[changed]])
    audit_list[[i]] <- data.frame(sample_id=sid, n_features=nrow(fm),
      duplicated_symbol_rows=sum(duplicated(fm$gene_symbol)), shared_IDs_with_C1=length(shared),
      sample_only_IDs=sum(is.na(ix)), same_ID_different_symbol=length(changed))

    th <- thresholds[i,]
    pass <- is.finite(md$nFeature_RNA) & is.finite(md$nCount_RNA) &
      is.finite(md$percent.mt) & md$nCount_RNA>0 &
      md$nFeature_RNA>=th$min_features & md$nFeature_RNA<=th$max_features &
      md$nCount_RNA>=th$min_counts & md$nCount_RNA<=th$max_counts & md$percent.mt<=th$max_mt
    if (is.finite(th$max_ribo)) pass <- pass & is.finite(md$percent.ribo) & md$percent.ribo<=th$max_ribo
    pass[is.na(pass)] <- FALSE
    basic_counts[i] <- sum(pass)
    message(sid, " | after basic QC: ", sum(pass), "/", length(pass))
    if (basic_only) {
      rm(obj, md, fm)
      invisible(gc())
      next
    }
    qc <- data.frame(cell_id=rownames(md), md[,c(meta_fields,metrics),drop=FALSE],
                     qc_pass=pass, DoubletFinder.pANN=NA_real_,
                     DoubletFinder.class=NA_character_,
                     DoubletFinder.class_unadjusted=NA_character_,
                     DoubletFinder.class_adjusted=NA_character_, DF_precluster=NA_character_,
                     final_keep=FALSE, stringsAsFactors=FALSE, row.names=NULL)
    if (sum(pass)<100L) stop(sid,": fewer than 100 cells passed QC. Review thresholds.")
    obj <- subset(obj, cells=qc$cell_id[pass])
    detected <- run_doubletfinder(obj, sid, nrow(qc), seed+i)
    df_audit_list[[i]] <- detected$audit
    pk_list[[i]] <- detected$pk_scan
    elbow_list[[i]] <- detected$elbow
    idx <- match(detected$calls$cell_id, qc$cell_id)
    if (anyNA(idx) || anyDuplicated(idx) || !setequal(idx, which(pass)))
      stop("Predictions do not cover exactly the QC-passing cells of ", sid)
    df_fields <- setdiff(names(detected$calls), "cell_id")
    for (nm in df_fields) qc[idx,nm] <- detected$calls[[nm]]
    labels <- detected$calls$DoubletFinder.class
    qc$final_keep <- qc$qc_pass & !is.na(qc$DoubletFinder.class) & qc$DoubletFinder.class=="Singlet"
    if (!any(qc$final_keep)) stop("No predicted singlets: ",sid)
    obj <- subset(obj, cells=qc$cell_id[qc$final_keep])
    k <- match(colnames(obj), qc$cell_id)
    if (anyNA(k) || !setequal(k, which(qc$final_keep)))
      stop("Singlet cell identifiers do not match the QC table for ", sid)
    if (!identical(rownames(obj[["RNA"]]), rownames(fm)))
      stop("Feature order changed during subsetting for ", sid)
    for (nm in df_fields) obj[[nm]] <- qc[[nm]][k]
    obj$doublet_method <- "DoubletFinder"
    obj$qc_pass <- TRUE
    obj@misc$step02 <- list(stage="QC_singlet", thresholds=th, seed=seed+i,
                           doublet_method="DoubletFinder", doublet_version=df_required_version,
                           reference_commit=df_reference_commit,
                           doublet_parameters=detected$audit,
                           doublet_pcs=df_pcs, preprocessing_resolution=df_cluster_resolution,
                           run_id=result_manifest$qc_run_id[i])
    save_checked(obj, outputs[i])
    result_manifest$n_cells[i] <- ncol(obj)
    result_manifest$n_genes[i] <- nrow(obj[["RNA"]])
    result_manifest$status[i] <- "complete"
    stats_list[[i]] <- data.frame(sample_id=sid, analysis_group=raw_manifest$analysis_group[i],
      n_raw=nrow(qc), n_after_basic_QC=sum(pass), n_QC_removed=sum(!pass),
      n_doublets=sum(labels=="Doublet"), n_singlets=ncol(obj),
      doublet_pct_after_QC=100*mean(labels=="Doublet"), retained_pct=100*ncol(obj)/nrow(qc))
    qc_list[[i]] <- qc
    message(sid, " | predicted singlets=", ncol(obj), ", doublet=", sum(labels=="Doublet"))
    rm(obj, md, fm, qc, detected)
    invisible(gc())
  }

  if (basic_only) {
    audit <- data.frame(sample_id = ids, analysis_group = raw_manifest$analysis_group,
                        Raw = raw_manifest$n_cells, BasicQC = basic_counts)
    print(audit, row.names = FALSE)
    print(aggregate(cbind(Raw, BasicQC) ~ analysis_group, audit, sum))
    message("Before doublet prediction: ", sum(basic_counts), " / ", sum(audit$Raw))
    return(invisible(audit))
  }

  # 5. Audit cell accounting before releasing results to the Harmony step.
  qc_cells <- do.call(rbind,qc_list)
  if (anyDuplicated(qc_cells$cell_id)) stop("Duplicated cell IDs across samples.")
  sample_summary <- do.call(rbind,stats_list)
  feature_audit <- do.call(rbind,audit_list)
  if (any(sample_summary$n_raw != sample_summary$n_after_basic_QC + sample_summary$n_QC_removed) ||
      any(sample_summary$n_after_basic_QC != sample_summary$n_doublets + sample_summary$n_singlets) ||
      any(result_manifest$n_cells != sample_summary$n_singlets) ||
      !all(file.exists(outputs))) stop("QC bookkeeping failed.")
  df_audit <- do.call(rbind,df_audit_list)
  pk_scan <- do.call(rbind,pk_list)
  pca_elbows <- do.call(rbind,elbow_list)
  rm(qc_list, stats_list, audit_list)
  stages <- c("Before QC", "After basic QC", "Singlet")
  masks <- list(rep(TRUE,nrow(qc_cells)), qc_cells$qc_pass, qc_cells$final_keep)
  quantiles <- do.call(rbind, lapply(seq_along(stages), function(z) {
    do.call(rbind,lapply(ids,function(sid) {
      do.call(rbind,lapply(metrics,function(m) {
        x <- qc_cells[[m]][masks[[z]] & qc_cells$sample_id==sid]
        v <- x[is.finite(x)]
        q <- if(length(v)) quantile(v,c(.01,.05,.5,.95,.99),names=FALSE) else rep(NA_real_,5)
        data.frame(sample_id=sid, stage=stages[z], metric=m, n=length(x),
                   n_missing=sum(!is.finite(x)), p01=q[1],p05=q[2],p50=q[3],p95=q[4],p99=q[5])
      }))
    }))
  }))
  results <- list(stage="complete_QC_singlet", run_id=result_manifest$qc_run_id[1],
    thresholds=thresholds, doublet_parameters=list(method="DoubletFinder",version=df_required_version,
      reference_commit=df_reference_commit, pN=df_pN, pK_by_sample=df_pK_by_sample,
      rate_by_sample=df_rate_by_sample, rate_per_1000=df_rate_per_1000,
      recovered_cells_by_sample=df_recovered_cells_by_sample,
      homotypic_adjustment=df_use_homotypic, nfeatures=df_nfeatures,
      PCs=df_pcs, resolution=df_cluster_resolution, seed=seed),
    doublet_audit=df_audit, pK_scan=pk_scan, PCA_elbows=pca_elbows,
    sample_summary=sample_summary, cell_QC=qc_cells,
    quantiles=quantiles,feature_audit=feature_audit,symbol_changes_vs_C1=changes,
    package_versions=vapply(required,function(p) as.character(utils::packageVersion(p)),character(1)))
  save_checked(results, summary_path)

  # 6. Retention tables, metric distributions, pANN, pK and PCA diagnostics.
  colours <- c(Control="#0072B2", "OA-NWB"="#D55E00", "OA-WB"="#8E2676")
  theme_qc <- theme_bw(base_size=10) + theme(
    axis.text.x=element_text(angle=60,hjust=1), legend.position="bottom",
    panel.grid.minor=element_blank())
  qc_cells$sample_id <- factor(qc_cells$sample_id,levels=ids)
  draw_pdf <- function() {
    grDevices::pdf(pdf_path,width=13,height=9,useDingbats=FALSE)
    on.exit(grDevices::dev.off(),add=TRUE)
    table_page <- function(d, title, note) {
      grid::grid.newpage()
      grid::grid.text(title,y=.95,gp=grid::gpar(fontsize=15,fontface="bold"))
      x <- seq(.035,.965,length.out=ncol(d)+1L)
      x <- (head(x,-1L)+tail(x,-1L))/2
      height <- min(.033,.70/(nrow(d)+1L))
      grid::grid.rect(x=.5,y=.855,width=.94,height=height,
                      gp=grid::gpar(fill="#DCE6F1",col=NA))
      for (j in seq_len(ncol(d))) {
        grid::grid.text(names(d)[j],x=x[j],y=.855,
                         gp=grid::gpar(fontsize=9,fontface="bold"))
      }
      for (i in seq_len(nrow(d))) {
        y <- .855-i*height
        if (i%%2==0) grid::grid.rect(x=.5,y=y,width=.94,height=height,
                                    gp=grid::gpar(fill="#F3F5F7",col=NA))
        for (j in seq_len(ncol(d))) grid::grid.text(as.character(d[i,j]),x=x[j],y=y,
                                                  gp=grid::gpar(fontsize=9))
      }
      grid::grid.text(note,x=.04,y=.075,just=c("left","center"),
                      gp=grid::gpar(fontsize=9))
    }
    settings <- thresholds[,c("sample_id","min_counts","min_features","max_mt",
                               "max_counts","max_features","max_ribo")]
    names(settings) <- c("Sample","UMI min","Genes min","MT max %","UMI max","Genes max","Ribo max %")
    table_page(settings,"GSE255460: basic QC thresholds",
      "Boundary values are retained. Inf = no upper cutoff.\nCounts are UMI counts; genes are detected features per cell. DoubletFinder version: 2.0.4.")
    retained <- data.frame(Sample=sample_summary$sample_id,Raw=sample_summary$n_raw,
      BasicQC=sample_summary$n_after_basic_QC,QCremoved=sample_summary$n_QC_removed,
      Doublets=sample_summary$n_doublets,Singlets=sample_summary$n_singlets,
      DFpct=round(sample_summary$doublet_pct_after_QC,2),
      RetainedPct=round(sample_summary$retained_pct,2))
    table_page(retained,"GSE255460: cell retention",
      "DFpct = predicted doublets / cells after basic QC (%). RetainedPct = singlets / raw cells (%).\nPredicted labels are not experimental validation of single-cell identity.")
    df_table <- data.frame(Sample=df_audit$sample_id,ReferenceN=df_audit$n_reference,
      RatePct=round(100*df_audit$rate,2),pK=signif(df_audit$pK,3),
      Clusters=df_audit$n_preclusters,HomotypicPct=round(100*df_audit$homotypic_prop,2),
      nExpRaw=df_audit$nExp_unadjusted,nExpAdjusted=df_audit$nExp_adjusted,nExpUsed=df_audit$nExp_used)
    table_page(df_table,"DoubletFinder: parameters used for each sample",
      paste0("pN = ",df_pN,"; PCs = 1-",max(df_pcs),"; preliminary resolution = ",df_cluster_resolution,
        ". Homotypic adjustment = ",df_use_homotypic,".\n",
        "Unless manually specified, expected rates use the stated 10X approximation; they are not reported paper values.\n",
        "pANN is a neighbor proportion, not a calibrated doublet probability. Review pK curves and sample retention."))

    counts <- rbind(
      data.frame(sample_id=ids,stage=stages[1],n=sample_summary$n_raw),
      data.frame(sample_id=ids,stage=stages[2],n=sample_summary$n_after_basic_QC),
      data.frame(sample_id=ids,stage=stages[3],n=sample_summary$n_singlets))
    counts$sample_id <- factor(counts$sample_id,levels=ids)
    counts$stage <- factor(counts$stage,levels=stages)
    print(ggplot(counts,aes(sample_id,n,fill=stage))+geom_col(position="dodge")+
      labs(title="Cell counts at each QC stage",x=NULL,y="Cells",fill=NULL)+theme_qc)

    for (m in metrics) {
      before <- qc_cells[,c("sample_id","analysis_group",m),drop=FALSE]
      names(before)[3] <- "value"
      after <- before[qc_cells$final_keep,,drop=FALSE]
      before$stage <- "Before QC"; after$stage <- "Singlet"
      d <- rbind(before,after)
      d <- d[is.finite(d$value),,drop=FALSE]
      if (!nrow(d)) next
      d$stage <- factor(d$stage,levels=c("Before QC","Singlet"))
      if (m=="nCount_RNA") d$value <- log10(d$value+1)
      print(ggplot(d,aes(sample_id,value,fill=analysis_group))+
        geom_violin(scale="width",trim=TRUE,linewidth=.2)+
        geom_boxplot(width=.12,outlier.shape=NA,fill="white",linewidth=.2)+
        facet_wrap(~stage,ncol=1,scales="fixed")+scale_fill_manual(values=colours)+
        labs(title=paste("QC comparison:",m),x=NULL,
             y=if(m=="nCount_RNA") "log10(UMI + 1)" else m,fill="Group")+theme_qc)
    }
    set.seed(seed)
    for (z in c(1L,3L)) {
      d <- qc_cells[masks[[z]],,drop=FALSE]
      idx <- unlist(lapply(split(seq_len(nrow(d)),d$sample_id),function(v) {
        if(length(v)>scatter_cells_per_sample) sample(v,scatter_cells_per_sample) else v
      }),use.names=FALSE)
      print(ggplot(d[idx,,drop=FALSE],aes(log10(nCount_RNA+1),log10(nFeature_RNA+1),colour=percent.mt))+
        geom_point(size=.4,alpha=.6)+
        geom_vline(data=thresholds,aes(xintercept=log10(min_counts+1)),
                   linetype=2,linewidth=.25,colour="#D55E00")+
        geom_hline(data=thresholds,aes(yintercept=log10(min_features+1)),
                   linetype=2,linewidth=.25,colour="#0072B2")+
        facet_wrap(~sample_id,ncol=4)+scale_colour_viridis_c()+
        labs(title=paste(stages[z],": UMI vs genes (sampled for display only)"),
             subtitle="Dashed orange: UMI minimum; dashed blue: detected-gene minimum",
             x="log10(UMI + 1)",y="log10(genes + 1)",colour="MT %")+theme_bw(base_size=9))
    }
    d <- qc_cells[qc_cells$qc_pass,,drop=FALSE]
    print(ggplot(d,aes(DoubletFinder.pANN,fill=DoubletFinder.class))+
      geom_histogram(bins=35,position="identity",alpha=.65)+facet_wrap(~sample_id,ncol=4)+
      scale_fill_manual(values=c(Singlet="#0072B2",Doublet="#B2182B"))+
      labs(title="DoubletFinder pANN after basic QC (independent sample models)",
           x="pANN (artificial-neighbor proportion)",y="Cells",fill="Class")+theme_bw(base_size=9))
    sample_summary$sample_id <- factor(sample_summary$sample_id,levels=ids)
    print(ggplot(sample_summary,aes(sample_id,doublet_pct_after_QC,fill=analysis_group))+
      geom_col()+scale_fill_manual(values=colours)+
      labs(title="Predicted doublets / cells after basic QC",x=NULL,y="Doublet %",fill="Group")+theme_qc)
    pk_draw <- pk_scan[is.finite(pk_scan$pK) & is.finite(pk_scan$BCmetric),,drop=FALSE]
    if (nrow(pk_draw)) {
      pk_draw$sample_id <- factor(pk_draw$sample_id,levels=ids)
      print(ggplot(pk_draw,aes(pK,BCmetric))+geom_line(linewidth=.35,colour="#0072B2")+
        geom_point(aes(colour=selected),size=1)+facet_wrap(~sample_id,ncol=4,scales="free_y")+
        scale_colour_manual(values=c("FALSE"="#0072B2","TRUE"="#B2182B"),guide="none")+
        labs(title="DoubletFinder pK scan: red point marks selected pK",
             subtitle="Selection uses the highest finite BCmetric; boundary or competing peaks need review.",
             x="pK",y="BCmetric (BCmvn)")+theme_bw(base_size=9))
    }
    pca_elbows$sample_id <- factor(pca_elbows$sample_id,levels=ids)
    print(ggplot(pca_elbows,aes(PC,SD))+geom_line(linewidth=.3)+geom_point(size=.6)+
      geom_vline(xintercept=max(df_pcs),linetype=2,colour="#B2182B")+
      facet_wrap(~sample_id,ncol=4,scales="free_y")+
      labs(title="Per-sample PCA before DoubletFinder",
           subtitle=paste("Dashed line: preset number of PCs used =",max(df_pcs)),
           x="PC",y="Standard deviation")+theme_bw(base_size=9))
  }
  draw_pdf()
  if (!file.exists(pdf_path) || file.size(pdf_path) <= 0) stop("QC report was not written.")
  save_checked(result_manifest, out_manifest_path)
  print(sample_summary, row.names = FALSE, digits = 5)
  print(feature_audit, row.names = FALSE)
  message("Step 03 input: ", out_manifest_path)
  message("QC report: ", pdf_path)
  invisible(sample_summary)
}

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if ("--basic-only" %in% args) basic_only <- TRUE
args <- setdiff(args, "--basic-only")
if (length(args)) work_dir <- args[1L]
qc_02 <- run_full_qc(work_dir, basic_only)
