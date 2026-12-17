# 06 | Upregulated mouse transcription factors in chondrocytes
# A = TNF-alpha. B = TNF-alpha + Abeta42. Heatmap values are FC (B/A).
# Run from the project root with RStudio Source or Rscript code/06_Abeta42_TF_top15.R
# Optional arguments: full expression table, TF workbook, output directory.
# The original files need only base R and grid. Save this script as UTF-8.
# The TF workbook is an annotation snapshot, not a live QuickGO query.

tf_06 <- local({
  args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
  locate <- function(i, path) {
    if (length(args) >= i) path <- args[i]
    if (!file.exists(path) && interactive()) {
      message("Select ", basename(path))
      path <- file.choose()
    }
    normalizePath(path, winslash = "/", mustWork = TRUE)
  }
  input <- locate(1L, file.path("data", "A-vs-B.all.annot.xls"))
  folder <- dirname(input)
  workbook <- locate(2L, file.path(folder, "AB42_mouse_TF_identity.xlsx"))
  root <- if (tolower(basename(folder)) == "data") dirname(folder) else folder
  out <- if (length(args) >= 3L) args[3L] else file.path(root, "results")
  pdf_file <- file.path(out, "06_Abeta42_TF_top15.pdf")

  # The original .xls is tab-delimited text. Use its reported FDR, without
  # recomputing multiple-testing correction on the TF subset.
  if (grepl("\\.filter\\.", basename(input), ignore.case = TRUE))
    stop("Select A-vs-B.all.annot.xls, not the filtered table.")
  tab <- read.delim(input, check.names = FALSE, quote = "", comment.char = "",
                    fill = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM",
                    na.strings = c("", "NA", "--"))
  required <- c("id", "Symbol", "log2(fc)", "FDR", "A_mean", "B_mean")
  if (!all(required %in% names(tab)) || nrow(tab) != 22186L)
    stop("Expected the full study table (22,186 rows) with columns: ",
         paste(required, collapse = ", "))

  # Read only the identity and status fields. The original workbook stores
  # columns B and C as literal strings. That shortcut is safe only for
  # this exact file. Re-saved workbooks require the standard Excel reader.
  read_reference <- function(path) {
    if (unname(tools::md5sum(path)) == "d202f32abfa20c658bbd35d680888e94") {
      con <- unz(path, "xl/worksheets/sheet2.xml", open = "rb")
      on.exit(close(con))
      xml <- rawToChar(readBin(con, "raw", n = 5000000L))
      Encoding(xml) <- "UTF-8"
      column <- function(letter) {
        pattern <- paste0('<x:c r="', letter, '[0-9]+"[^>]*><x:v>[^<]*')
        cells <- regmatches(xml, gregexpr(pattern, xml, perl = TRUE, useBytes = TRUE))[[1L]]
        Encoding(cells) <- "UTF-8"
        sub("^.*<x:v>", "", cells)
      }
      id <- column("B")
      status <- column("C")
      stopifnot(length(id) == 1618L, length(status) == length(id),
                id[1L] == "NCBI GeneID", status[1L] == "核对结果")
      return(data.frame(id = id[-1L], status = status[-1L], stringsAsFactors = FALSE))
    }
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("For a re-saved workbook, run install.packages('readxl') first.")
    ref <- readxl::read_xlsx(path, sheet = "TF核对明细", col_types = "text")
    if (!all(c("NCBI GeneID", "核对结果") %in% names(ref)))
      stop("Check the columns in the TF identity workbook.")
    data.frame(id = trimws(ref[["NCBI GeneID"]]), status = trimws(ref[["核对结果"]]))
  }

  # Use all QuickGO-supported candidates, whether or not TF_family was supplied.
  ref <- read_reference(workbook)
  supported <- ref$status %in% c("两方均支持", "仅QuickGO支持")
  ids <- ref$id[supported]
  if (!length(ids) || anyNA(ids) || any(!grepl("^[0-9]+$", ids)) || anyDuplicated(ids))
    stop("Missing, malformed or duplicated QuickGO-supported NCBI GeneIDs.")
  if (length(ids) != 1303L) stop("Expected 1,303 candidates in the study annotation snapshot.")
  gene_id <- sub("^ncbi_", "", trimws(tab$id), ignore.case = TRUE)
  hits <- tabulate(match(gene_id, ids), nbins = length(ids))
  if (any(hits != 1L))
    stop("Missing or duplicate TF GeneIDs: ", paste(head(ids[hits != 1L]), collapse = ", "))
  src <- tab[match(ids, gene_id), required]
  tf <- data.frame(GeneID = ids, Symbol = trimws(src$Symbol),
                   log2FC = src[["log2(fc)"]], FDR = src$FDR, stringsAsFactors = FALSE)
  if (!all(vapply(src[required[3:6]], is.numeric, logical(1))) ||
      any(!is.finite(tf$log2FC)) || any(!is.finite(tf$FDR)) ||
      any(tf$FDR < 0 | tf$FDR > 1)) stop("Invalid TF statistics in the full table.")
  # Direction check only. The heatmap uses the supplied log2(fc) values.
  ok <- is.finite(src$A_mean) & src$A_mean > 0 & is.finite(src$B_mean) & src$B_mean > 0
  if (!all(ok) || any(abs(log2(src$B_mean / src$A_mean) - tf$log2FC) > 1e-4))
    stop("Check the group means and B/A direction.")

  up <- tf[tf$FDR < 0.05 & tf$log2FC > 0, ]
  if (nrow(up) < 15L) stop("Fewer than 15 eligible TFs. Check the two input files.")
  up <- up[order(-up$log2FC, up$FDR, up$GeneID, method = "radix"), ]
  up$FC <- 2^up$log2FC
  up$Rank <- seq_len(nrow(up))
  up <- up[c("Rank", "Symbol", "GeneID", "log2FC", "FC", "FDR")]
  rownames(up) <- NULL
  top <- head(up, 15L)
  if (anyNA(top$Symbol) || any(!nzchar(top$Symbol)) || anyDuplicated(top$Symbol))
    stop("Missing or duplicated plot labels. Check the reported symbols.")
  message("Matched TFs: ", nrow(tf), " | FDR < 0.05 and log2FC > 0: ", nrow(up),
          " | Shown: ", nrow(top))
  print(top, row.names = FALSE, digits = 6)

  # Original single-column FC plot. The bold italic label does not affect rank.
  fc_min <- 1
  fc_max <- max(3, ceiling(max(top$FC)))
  palette <- grDevices::colorRampPalette(c("#2CCF9F", "#D3B5E8", "#8200AA"))(256L)
  color_index <- 1L + round(255L * (top$FC - fc_min) / (fc_max - fc_min))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out)) stop("Cannot create output directory: ", out)

  if (capabilities("cairo")) {
    grDevices::cairo_pdf(pdf_file, width = 3.6, height = 4.5, family = "sans")
    comparison_label <- expression(paste("TNF-\u03b1 + A", "\u03b2"[42], " / TNF-\u03b1"))
  } else {
    grDevices::pdf(pdf_file, width = 3.6, height = 4.5, useDingbats = FALSE,
                   encoding = "ISOLatin1.enc")
    comparison_label <- "TNF-alpha + Abeta42 / TNF-alpha"
  }
  tryCatch({
    grid::grid.newpage()
    grid::grid.text(
      comparison_label,
      x = 0.50, y = 0.878, gp = grid::gpar(fontsize = 10)
    )

    y_top <- 0.826
    y_bottom <- 0.275
    cell_height <- (y_top - y_bottom) / nrow(top)
    row_y <- y_top - (seq_len(nrow(top)) - 0.5) * cell_height
    grid::grid.rect(
      x = 0.34, y = row_y, width = 0.13, height = cell_height,
      gp = grid::gpar(fill = palette[color_index], col = NA)
    )
    for (i in seq_len(nrow(top))) {
      symbol <- top$Symbol[i]
      face <- if (symbol == "Srebf2") "bold.italic" else "italic"
      grid::grid.text(
        symbol, x = 0.43, y = row_y[i], just = "left",
        gp = grid::gpar(fontsize = 9.2, fontface = face)
      )
    }
    grid::grid.text("Transcription factor", x = 0.18, y = (y_top + y_bottom) / 2, rot = 90,
                    gp = grid::gpar(fontsize = 9))

    # Align the FC legend with the last row.
    bar_y <- tail(row_y, 1L)
    bar_left <- 0.59
    bar_width <- 0.11
    grid::grid.rect(
      x = bar_left + (seq_along(palette) - 0.5) / length(palette) * bar_width,
      y = bar_y, width = bar_width / length(palette) + 0.0001,
      height = 0.013, gp = grid::gpar(fill = palette, col = NA)
    )
    ticks <- c(fc_min, (fc_min + fc_max) / 2, fc_max)
    grid::grid.text("FC", x = bar_left, y = bar_y + 0.026, just = "left",
                    gp = grid::gpar(fontsize = 6.5))
    grid::grid.text(
      format(ticks, trim = TRUE),
      x = bar_left + (ticks - fc_min) / (fc_max - fc_min) * bar_width,
      y = bar_y - 0.024, gp = grid::gpar(fontsize = 6)
    )
  }, finally = grDevices::dev.off())

  message("Saved: ", normalizePath(pdf_file, winslash = "/"))
  list(upregulated = up, top15 = top)
})
