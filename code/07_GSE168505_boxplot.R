# 07 | GSE168505 | APP, PSEN1 and BACE1 in human cartilage
# Run from the project root: Rscript code/07_GSE168505_boxplot.R
# In RStudio, open the project and click Source. Only standard R is needed.
# Optional argument: project root. The full GEO matrix is cached in data/.
# GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168505

# Run from the project root or code/. Keep the archived figure unless explicitly replaced.
overwrite_outputs <- FALSE
gse168505 <- local({
  args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
  root <- if (length(args)) args[1L] else getwd()
  if (!length(args) && tolower(basename(root)) == "code") root <- dirname(root)
  data_dir <- file.path(root, "data")
  out_dir <- file.path(root, "results")
  for (path in c(data_dir, out_dir)) {
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE))
      stop("Cannot create directory: ", path)
  }
  filename <- "GSE168505_osteoarthritis_matrix.tsv.gz"
  url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168505/suppl/", filename)
  input <- file.path(data_dir, filename)
  output <- file.path(out_dir, "07_GSE168505_boxplot.pdf")

  if (file.exists(output) && !isTRUE(overwrite_outputs))
    stop("PDF exists. Set overwrite_outputs to TRUE to replace it: ", output)

  # 1. Download only when missing. Never overwrite an existing input.
  get_matrix <- function() {
    tmp <- tempfile(tmpdir = data_dir, fileext = ".gz")
    on.exit(unlink(tmp), add = TRUE)
    old <- options(timeout = max(600, getOption("timeout")))
    on.exit(options(old), add = TRUE)
    message("Downloading ", filename)
    # Both methods keep TLS certificate verification enabled.
    status <- tryCatch(
      suppressWarnings(utils::download.file(url, tmp, mode = "wb", method = "libcurl")),
      error = function(e) 1L
    )
    if (status != 0L && nzchar(Sys.which("curl"))) {
      message("Retrying with the system curl client.")
      status <- tryCatch(
        utils::download.file(url, tmp, mode = "wb", method = "curl",
                             extra = "--fail --location --retry 2 --silent --show-error"),
        error = function(e) 1L
      )
    }
    if (status != 0L || file.info(tmp)$size < 1000L ||
        !identical(readBin(tmp, "raw", 2L), as.raw(c(31, 139))))
      stop("Save ", url, " as ", input, " and rerun.")
    if (!file.rename(tmp, input)) stop("Could not save the GEO file in data/.")
  }
  if (!file.exists(input)) get_matrix()
  checksum <- unname(tools::md5sum(input))
  if (checksum != "bcf84425373f7818e71b290e23d093db")
    warning("This file differs from the GEO archive used for the manuscript. Verify its origin.")
  message("Input MD5: ", checksum)

  # 2. GEO samples s1-s3 are non-arthritic. Samples s4-s7 are OA.
  genes <- c("APP", "PSEN1", "BACE1")
  samples <- data.frame(
    GSM = paste0("GSM", 5144858:5144864),
    column = c("1_S7", "2_S8", "3_S9", "4_S10", "5_S11", "6_S12", "7_S13"),
    group = rep(c("Non-OA", "OA"), c(3, 4)), stringsAsFactors = FALSE
  )
  ref <- which(samples$group == "Non-OA")
  oa <- which(samples$group == "OA")
  dat <- read.delim(input, check.names = FALSE, stringsAsFactors = FALSE,
                    quote = "", comment.char = "", fill = FALSE)
  if (anyDuplicated(names(dat)) || !all(c("gene", samples$column) %in% names(dat)))
    stop("Check the gene and sample columns in the GSE168505 table.")
  if (nrow(dat) != 58233L) stop("Expected the complete 58,233-row GEO matrix.")
  if (any(tabulate(match(dat$gene, genes), nbins = length(genes)) != 1L))
    stop("Each target gene must occur exactly once.")
  x <- as.matrix(dat[, samples$column, drop = FALSE])
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0))
    stop("The matrix contains invalid expression values.")
  totals <- colSums(x)
  if (any(!is.finite(totals)) || any(totals <= 0)) stop("Invalid sample totals.")

  # 3. Reproduce the original transformation. The deposited processed
  # matrix contains fractional values. CPM here denotes per-million scaling
  # of that matrix. Its entries are not assumed to be raw integer reads.
  # Compute denominators over ALL rows before selecting the three targets.
  target <- x[match(genes, dat$gene), , drop = FALSE]
  rownames(target) <- genes
  expr <- log2(sweep(target, 2L, totals, "/") * 1e6 + 1)

  # 4. Exact two-sided test of the difference in mean log expression.
  # Enumerate all 35 allocations, including the observed one.
  # BH adjustment is restricted to the three target genes.
  allocations <- combn(seq_len(ncol(expr)), length(ref), simplify = FALSE)
  stopifnot(length(allocations) == 35L)
  mean_ref <- rowMeans(expr[, ref, drop = FALSE])
  mean_oa <- rowMeans(expr[, oa, drop = FALSE])
  delta <- mean_oa - mean_ref
  null_delta <- vapply(allocations, function(idx) {
    rowMeans(expr[, -idx, drop = FALSE]) - rowMeans(expr[, idx, drop = FALSE])
  }, numeric(length(genes)))
  p <- rowMeans(sweep(abs(null_delta), 1L, abs(delta) - 1e-12, ">="))
  stats <- data.frame(Gene = genes, NonOA_mean = mean_ref, OA_mean = mean_oa,
                      Delta_OA_minus_NonOA = delta, P_exact = p,
                      Q_BH_3genes = p.adjust(p, method = "BH"), row.names = NULL)
  print(stats, row.names = FALSE, digits = 7)

  # 5. One boxplot per gene, with separate y scales and all samples shown.
  # Interpolated quartiles (type 7) and whiskers within 1.5 IQR match ggplot2.
  strips <- c("#EA6A61", "#6696C5", "#0AAA78")
  point_cols <- adjustcolor(c("#6B9FD2", "#E58B8E"), alpha.f = 0.58)
  draw_group <- function(y, at) {
    quart <- quantile(y, c(.25, .5, .75), type = 7, names = FALSE)
    fence <- 1.5 * (quart[3] - quart[1])
    whiskers <- range(y[y >= quart[1] - fence & y <= quart[3] + fence])
    segments(at, whiskers[1], at, whiskers[2], col = "#333333")
    segments(at - .12, whiskers, at + .12, whiskers, col = "#333333")
    rect(at - .25, quart[1], at + .25, quart[3], col = "white",
         border = "#333333", lwd = 1.05)
    segments(at - .25, quart[2], at + .25, quart[2], lwd = 1.9, col = "#333333")
    # Fixed horizontal offsets leave measured y coordinates unchanged.
    offsets <- if (length(y) == 3L) c(.055, -.055, 0) else c(.07, -.03, -.07, .035)
    points(at + offsets, y, pch = 16, cex = .76, col = point_cols[at])
  }
  draw <- function() {
    par(mfrow = c(1, 3), mar = c(2.5, 2.65, 1.95, .25), oma = c(0, 1.90, 0, 0),
        mgp = c(1.6, .36, 0), tcl = -.18, xaxs = "i", yaxs = "i", las = 1)
    for (i in seq_along(genes)) {
      v <- expr[i, ]
      span <- max(diff(range(v)), .25)
      limits <- range(v) + c(-.06, .30) * span
      plot.new()
      plot.window(c(.4, 2.6), limits)
      ticks <- pretty(limits, n = 4)
      ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
      axis(2, at = ticks, labels = sprintf("%.1f", ticks), cex.axis = .78, lwd = .85)
      axis(1, at = 1:2, labels = c("Non-OA", "OA"), tick = FALSE, cex.axis = .83)
      mtext(paste0("n=", c(length(ref), length(oa))), side = 1, at = 1:2,
            line = 1.14, cex = .65)
      draw_group(v[ref], 1)
      draw_group(v[oa], 2)
      q <- stats$Q_BH_3genes[i]
      text(1.5, max(v) + .233 * span, if (q < .05) "*" else "NS", font = 2, cex = .93)
      text(1.5, max(v) + .112 * span, sprintf("Delta=%+.2f; q=%.2g", delta[i], q),
           cex = .79)
      h <- .105 * diff(limits)
      rect(.4, limits[2], 2.6, limits[2] + h, col = strips[i], border = NA, xpd = NA)
      text(1.5, limits[2] + h / 2, paste("GSE168505 \u00b7", genes[i]),
           font = 2, cex = .94, col = "white", xpd = NA)
      box(lwd = 1)
    }
    mtext(expression(log[2](CPM + 1)), side = 2, outer = TRUE, line = .08, las = 0, cex = .88)
  }

  if (capabilities("cairo")) {
    grDevices::cairo_pdf(output, width = 5.2, height = 2.30, pointsize = 10, family = "serif")
  } else {
    grDevices::pdf(output, width = 5.2, height = 2.30, pointsize = 10,
                   family = "serif", useDingbats = FALSE)
  }
  tryCatch(draw(), finally = grDevices::dev.off())
  if (interactive()) {
    old <- par(no.readonly = TRUE)
    tryCatch(draw(), finally = par(old))
  }
  message("Saved: ", normalizePath(output, winslash = "/"))
  list(samples = samples, expression = expr, statistics = stats)
})
