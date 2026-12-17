# 04 | Mouse KEGG enrichment of upregulated genes, B vs A
# Run from the project root or code/ in RStudio.
# Both modes use data/A-vs-B.all.annot.xls (original tab-delimited study table).
#
# archive (optional, offline): draw the manuscript statistics saved in
#   results/KEGG_upregulated.xlsx. Requires readxl. Write results/04_KEGG_default.pdf.
#   The workbook contains significant pathways only. Its adjusted P values are
#   retained. The original database snapshot and full test set are not reconstructed.
# online (default): run a new mouse KEGG analysis with clusterProfiler and internet access.
#   Write comparison/04_KEGG_default_online.pdf. Annotations and statistics may change.
# Results are also available in kegg_04$summary, $results, $top10 and $links.
analysis_mode <- "online"    # "archive" or "online"
overwrite_outputs <- FALSE    # TRUE explicitly replaces the PDF for the chosen mode
library(grid)

kegg_04 <- local({
  if (length(analysis_mode) != 1L || !analysis_mode %in% c("archive", "online"))
    stop("Choose archive or online for analysis_mode.")
  archived <- analysis_mode == "archive"
  if (archived && !requireNamespace("readxl", quietly = TRUE)) stop('Install readxl with install.packages("readxl").')
  if (!archived && !requireNamespace("clusterProfiler", quietly = TRUE)) stop("Install clusterProfiler for online analysis.")
  message("Figure 04 | Mode: ", analysis_mode)
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (tolower(basename(root)) == "code") root <- dirname(root)
  label <- "KEGG default background"
  pdf_name <- if (archived) "04_KEGG_default.pdf" else "04_KEGG_default_online.pdf"
  archive_file <- NULL

  # 1. Read the full differential expression table, not the 212-row subset.
  input_file <- file.path(root, "data", "A-vs-B.all.annot.xls")
  if (!file.exists(input_file) && interactive()) {
    message("Choose the full A-vs-B.all.annot.xls (not date.csv or a filter table).")
    input_file <- file.choose()
    parent <- dirname(input_file)
    root <- if (tolower(basename(parent)) == "data") dirname(parent) else parent
  }
  if (!file.exists(input_file)) stop("Missing study table: ", input_file)
  input_file <- normalizePath(input_file, winslash = "/", mustWork = TRUE)
  out_dir <- file.path(root, if (archived) "results" else "comparison")
  message("Study table: ", input_file)

  top_n <- 10L
  count_cols <- paste0(rep(c("A", "B"), each = 3), 1:3, "_count")
  if (length(strsplit(readLines(input_file, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]]) < 11L) {
    stop("Select the full original TAB-separated A-vs-B.all.annot.xls. Do not select date.csv.")
  }
  needed <- c("id", "Symbol", count_cols, "log2(fc)", "PValue", "FDR")
  tab <- read.delim(input_file, header = TRUE, sep = "\t", quote = "",
                    comment.char = "", check.names = FALSE, fill = FALSE,
                    stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (!all(needed %in% names(tab))) {
    stop("Use the original tab-delimited A-vs-B.all.annot.xls. Missing: ",
         paste(setdiff(needed, names(tab)), collapse = ", "))
  }
  if (!all(vapply(tab[c(count_cols, "log2(fc)", "PValue", "FDR")],
                  is.numeric, logical(1)))) stop("Non-numeric counts or statistics.")
  counts <- as.matrix(tab[count_cols])
  if (any(!is.finite(counts) | counts < 0 | counts != floor(counts))) {
    stop("Missing, negative or non-integer counts. Check the full table.")
  }

  # 2. Use the existing mouse NCBI Gene IDs, retaining symbols as labels -----
  if (anyNA(tab$id) || !all(grepl("^ncbi_[0-9]+$", tab$id))) {
    stop("Expected IDs such as ncbi_14219 in column id.")
  }
  ids <- sub("^ncbi_", "", tab$id)
  if (anyDuplicated(ids)) stop("Duplicate NCBI Gene IDs in input.")
  symbols <- trimws(tab$Symbol)
  if (anyNA(symbols) || any(symbols == "") || anyDuplicated(symbols)) {
    stop("Missing or duplicated gene symbols. Check the original full table.")
  }
  id_to_symbol <- setNames(symbols, ids)
  expressed <- rowSums(counts) > 0
  fc <- tab[["log2(fc)"]]
  p <- tab$PValue
  q <- tab$FDR
  if (any(!is.finite(p[expressed]) | p[expressed] < 0 | p[expressed] > 1) ||
      any(!is.finite(q[expressed]) | q[expressed] < 0 | q[expressed] > 1) ||
      any(!is.finite(fc[expressed]))) stop("Invalid statistics for detected genes.")

  # 3. Select upregulated B vs A genes. Detected genes are counted for QC only.
  # Use the FDR supplied by the original differential expression analysis.
  if (nrow(tab) == 212L || all(q[expressed] < 0.05)) {
    stop("This appears to be a filtered table. Select A-vs-B.all.annot.xls, not the filter file.")
  }
  detected_ids <- ids[expressed]
  gene <- ids[expressed & fc > 1 & q < 0.05]
  if (!length(gene)) stop("No upregulated genes passed the study filters.")
  stopifnot(all(gene %in% detected_ids))
  cat("Rows:", nrow(tab), "| All-zero:", sum(!expressed),
      "| Nonzero genes:", length(detected_ids), "| Upregulated:", length(gene), "\n")
  if (nrow(tab) != 22186L || length(detected_ids) != 16942L || length(gene) != 77L) {
    warning("This input differs from the original study counts (22186 / 16942 / 77). Check the file.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out_dir)) stop("Cannot create output directory: ", out_dir)

  # 4. Either read the original significant results or run a fresh enrichment.
  # The archival workflow uses the full table ONLY to check gene membership and
  # assign labels and colors. All pathway statistics come from the workbook.
  if (archived) {
    archive_file <- file.path(root, "results", "KEGG_upregulated.xlsx")
    if (!file.exists(archive_file) && interactive()) {
      message("Choose KEGG_upregulated.xlsx from the original mouse KEGG analysis.")
      archive_file <- file.choose()
    }
    if (!file.exists(archive_file) || tolower(tools::file_ext(archive_file)) != "xlsx")
      stop("Expected the archived Excel workbook: ", archive_file)
    message("Archived pathways: ", archive_file)
    z <- as.data.frame(readxl::read_xlsx(archive_file, sheet = "Sheet1"))
    required <- c("ID", "Description", "GeneRatio", "BgRatio", "Count",
                  "pvalue", "p.adjust", "geneID")
    if (!all(required %in% names(z)) || nrow(z) != 21L || anyNA(z[required]) ||
        !all(grepl("^mmu[0-9]{5}$", z$ID)))
      stop("Expected the archived 21 significant mouse pathways in Sheet1.")
    if (!all(vapply(z[c("Count", "pvalue", "p.adjust")], is.numeric, logical(1))) ||
        any(!is.finite(z$Count)) || any(z$Count < 1 | z$Count != floor(z$Count)) ||
        any(!is.finite(z$pvalue) | z$pvalue <= 0 | z$pvalue >= 0.05) ||
        any(!is.finite(z$p.adjust) | z$p.adjust < z$pvalue | z$p.adjust >= 0.05))
      stop("Unexpected counts or significance values in the archived workbook.")
    parse_ratio <- function(x) {
      if (!all(grepl("^[1-9][0-9]*/[1-9][0-9]*$", x))) stop("Invalid ratio format.")
      cbind(hits = as.numeric(sub("/.*$", "", x)), total = as.numeric(sub("^.*/", "", x)))
    }
    gr <- parse_ratio(z$GeneRatio)
    bg <- parse_ratio(z$BgRatio)
    # These constants validate the selected workbook. No ratio is overwritten.
    if (any(gr[, "hits"] != z$Count | gr[, "total"] != 52L | bg[, "total"] != 11153L) ||
        any(z$Count > bg[, "hits"] | bg[, "hits"] > bg[, "total"] | z$Count > gr[, "total"]))
      stop("The ratio columns do not match the archived analysis. Check the selected workbook.")
    p_check <- stats::phyper(z$Count - 1, bg[, "hits"], bg[, "total"] - bg[, "hits"],
                             gr[, "total"], lower.tail = FALSE)
    if (any(!is.finite(p_check)) || any(abs(p_check / z$pvalue - 1) > 1e-7))
      stop("Archived P values are inconsistent with the pathway counts and ratios.")
    # Recover identifiers by exact symbol lookup in the original study table.
    # This does not reconstruct the old mapping for genes outside these pathways.
    parts <- lapply(strsplit(z$geneID, ",", fixed = TRUE), trimws)
    if (any(lengths(parts) != z$Count) || any(vapply(parts, anyDuplicated, integer(1)) > 0L))
      stop("Check the archived gene symbols and Count for each pathway.")
    z$gene_symbols <- z$geneID
    z$geneID <- vapply(parts, function(x) {
      mapped <- ids[match(x, symbols)]
      if (anyNA(mapped) || any(!mapped %in% gene))
        stop("Unmatched or non-upregulated gene(s): ", paste(x[!mapped %in% gene], collapse = ", "))
      paste(mapped, collapse = "/")
    }, character(1))
    message("Archive verified. The total number tested is unavailable (Tested = NA).")
  } else {
    run_kegg <- function() {
      old <- options(timeout = max(300, getOption("timeout", 60)),
                     enrichment_force_universe = FALSE)
      on.exit(options(old), add = TRUE)
      clusterProfiler::enrichKEGG(
        gene = gene,
        organism = "mmu",
        keyType = "ncbi-geneid",
        # No universe supplied: use the mouse KEGG annotation background.
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        pAdjustMethod = "BH",
        minGSSize = 10L,
        maxGSSize = 500L,
        use_internal_data = FALSE
      )
    }
    obj <- run_kegg()
    if (is.null(obj)) stop("No KEGG result. Check KEGG access and ID mapping.")
    z <- as.data.frame(obj)
    if (!nrow(z)) stop("No tested pathways returned. Check KEGG connectivity.")
  }
  if (anyDuplicated(z$ID) || anyNA(z$Description) || any(z$Description == z$ID) ||
      any(!is.finite(z$pvalue)) || any(!is.finite(z$p.adjust))) {
    stop("Incomplete KEGG results. Check annotation download before plotting.")
  }
  z$Description <- as.character(z$Description)
  z$ID <- as.character(z$ID)
  z$significant <- z$pvalue < 0.05 & z$p.adjust < 0.05
  z <- z[order(z$pvalue, z$ID), , drop = FALSE]
  z$rank_sig <- NA_integer_
  z$rank_sig[z$significant] <- seq_len(sum(z$significant))
  z$in_top <- z$significant & z$rank_sig <= top_n

  denom <- function(x) as.integer(sub("^.*/", "", as.character(x)))
  ratio <- function(x) as.numeric(sub("/.*$", "", as.character(x))) / denom(x)
  summarize_run <- function(z, label) {
    n <- unique(denom(z$GeneRatio))
    N <- unique(denom(z$BgRatio))
    if (length(n) != 1L || length(N) != 1L || anyNA(c(n, N))) {
      stop("Inconsistent GeneRatio or BgRatio denominators.")
    }
    data.frame(Background = label, Effective_query = n, Effective_background = N,
               Tested = if (archived) NA_integer_ else nrow(z),
               Significant = sum(z$significant), Plotted = sum(z$in_top))
  }

  # 5. Keep all available rows in memory. Plot the first ten by raw P value.
  summary_table <- summarize_run(z, label)
  print(summary_table, row.names = FALSE)
  # Display the actual denominator in the input results for both modes.
  if (!archived && (summary_table$Effective_background != 11153L || summary_table$Effective_query != 52L))
    warning("Denominators differ from the archive. Compare pathway membership, ranks and adjusted P values.")
  if (summary_table$Effective_query > length(gene)) stop("Check query ID mapping.")
  top <- z[z$in_top, , drop = FALSE]
  print(top[, c("ID", "Description", "Count", "GeneRatio", "BgRatio", "pvalue", "p.adjust")],
        row.names = FALSE, digits = 5)

  # 6. Validate gene membership and use the reference color key.
  make_edges <- function(z) {
    parts <- strsplit(as.character(z$geneID), "/", fixed = TRUE)
    gid <- trimws(unlist(parts, use.names = FALSE))
    e <- data.frame(EntrezID = gid, Gene = unname(id_to_symbol[gid]),
                    ID = rep(as.character(z$ID), lengths(parts)),
                    Pathway = rep(as.character(z$Description), lengths(parts)),
                    stringsAsFactors = FALSE)
    if (anyNA(e) || any(!gid %in% gene) || anyDuplicated(e[c("EntrezID", "ID")]) ||
        any(lengths(parts) != z$Count) || any(z$Count < 1) ||
        !all(tabulate(match(e$ID, z$ID), nbins = nrow(z)) == z$Count)) {
      stop("Invalid gene-pathway membership. No links have been guessed.")
    }
    e
  }

  links <- make_edges(top)
  # This key affects colors only. Ranking and gene membership come from KEGG.
  path_cols <- c(mmu00100="#1f77b4", mmu05323="#ff7f0e", mmu00900="#2ca02c",
                 mmu04657="#d62728", mmu00220="#9467bd", mmu05146="#8c564b",
                 mmu05330="#e377c2", mmu05332="#7f7f7f", mmu04940="#bcbd22",
                 mmu05320="#17becf")
  extra <- setdiff(top$ID, names(path_cols))
  if (length(extra)) {
    hues <- (as.integer(sub("^mmu", "", extra)) * 137.508) %% 360
    path_cols <- c(path_cols, setNames(grDevices::hcl(hues, c = 54, l = 55), extra))
  }
  set3 <- c("#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3","#FDB462",
            "#B3DE69","#FCCDE5","#D9D9D9","#BC80BD","#CCEBC5","#FFED6F")

  # The original plot assigned Set3 colors by first appearance in the top ten.
  shown <- unique(links$EntrezID)
  gene_cols <- if (length(shown)) {
    setNames(grDevices::colorRampPalette(set3)(length(shown)), shown)
  } else character()
  # Reference display ranges. Never clip future outliers.
  color_lim <- c(-log10(0.05), 12)
  count_max <- 8L
  xmax <- 0.17
  if (nrow(top)) {
    scores <- -log10(pmax(top$p.adjust, .Machine$double.xmin))
    if (any(!is.finite(ratio(top$GeneRatio))) || any(ratio(top$GeneRatio) <= 0)) {
      stop("Invalid GeneRatio.")
    }
    if (max(scores) > color_lim[2] || max(top$Count) > count_max ||
        max(ratio(top$GeneRatio))*1.06 > xmax) {
      message("Expanded plot scale(s) for this result. Check legends when comparing runs.")
      color_lim[2] <- max(color_lim[2], ceiling(max(scores)))
      count_max <- max(count_max, top$Count)
      xmax <- max(xmax, max(ratio(top$GeneRatio))*1.06)
    }
  }
  color_at <- function(value) {
    u <- (value - color_lim[1]) / max(diff(color_lim), 1e-12)
    m <- grDevices::colorRamp(c("#2166ac", "#b2182b"), space = "Lab")(pmin(1, pmax(0, u)))
    grDevices::rgb(m[,1], m[,2], m[,3], maxColorValue = 255)
  }
  radius <- function(k) 2.3 + 7.1 * (k - 1) / (count_max - 1)

  # 7. Fixed reference panel in a 720 x 936 point PDF.
  # Keep the compact, bottom-aligned panel.
  panel04 <- list(x0 = 347, x1 = 592, top = 246, bottom = 876)
  # Explicit, continuous ribbon polygons. Layout uses points from the top.
  # Node height is proportional to its number of incident edges on both sides.
  layout_edges <- function(z, e) {
    genes <- unique(e$EntrezID)
    paths <- z$ID
    gi <- match(e$EntrezID, genes)
    pi <- match(e$ID, paths)
    k <- nrow(e)
    band <- min(12, 830 / (k + 0.75 * (length(genes) - 1)),
                800 / (k + 0.75 * (length(paths) - 1)))
    layout_one <- function(idx, n, span) {
      counts <- tabulate(idx, nbins = n)
      gap <- if (n > 1) min(60, (span - k * band) / (n - 1)) else 0
      start <- 461 - (k * band + gap * (n - 1)) / 2
      y <- start + (cumsum(counts) - counts) * band + (seq_len(n) - 1) * gap
      data.frame(top = y, bottom = y + counts * band, mid = y + counts * band / 2)
    }
    left <- layout_one(gi, length(genes), 830)
    # Anchor the pathway nodes to the compact panel, including both ends.
    # Each hit receives one slot, with one spacer slot between pathways.
    slot_h <- (panel04$bottom - panel04$top) / (k + length(paths) - 1L)
    n_hit <- tabulate(pi, nbins = length(paths))
    r_top <- panel04$top + (cumsum(n_hit) - n_hit + seq_along(paths) - 1L) * slot_h
    right <- data.frame(top = r_top, bottom = r_top + n_hit * slot_h,
                        mid = r_top + n_hit * slot_h / 2)
    stopifnot(abs(right$top[1] - panel04$top) < 1e-7,
              abs(tail(right$bottom, 1) - panel04$bottom) < 1e-7)
    # Within a source, sort by target position, and conversely at the target.
    slot <- function(a, b) {
      ord <- order(a, b)
      ans <- integer(length(a))
      ans[ord] <- sequence(tabulate(a)) - 1L
      ans
    }
    e$start <- left$top[gi] + band * slot(gi, pi)
    e$end <- right$top[pi] + slot_h * slot(pi, gi)
    stopifnot(all(e$start + band <= left$bottom[gi] + 1e-7),
              all(e$end + slot_h <= right$bottom[pi] + 1e-7),
              nrow(e) == sum(z$Count), all(is.finite(e$start)), all(is.finite(e$end)),
              all(diff(sort(e$start)) >= band - 1e-7),
              all(diff(sort(e$end)) >= slot_h - 1e-7))
    list(left = left, right = right, edges = e, band = band, end_band = slot_h, genes = genes)
  }

  draw_kegg <- function(z, edges, label, N) {
    grid.newpage()
    pushViewport(viewport(xscale = c(0,720), yscale = c(0,936)))
    on.exit(popViewport(), add = TRUE)
    U <- function(x) unit(x, "native")
    box_at <- function(x0, y0, x1, y1, fill, border = NA) {
      grid.rect(U((x0+x1)/2), U(936-(y0+y1)/2), U(x1-x0), U(y1-y0),
                gp = gpar(fill = fill, col = border, lwd = 0.9))
    }
    txt <- function(x, y, text, size = 11, just = "centre", face = "bold", col = "#151515") {
      grid.text(text, U(x), U(936-y), just = just,
                gp = gpar(fontfamily = "sans", fontface = face, fontsize = size,
                          col = col, lineheight = 0.95))
    }
    dot <- function(x, y, r, fill) {
      grid.circle(U(x), U(936-y), U(r), gp = gpar(fill = fill, col = NA))
    }
    txt(360, 19, paste0(label, "  |  N = ", format(N, big.mark = ",", trim = TRUE)), 14)
    if (!nrow(z)) {
      txt(360, 455, "No pathways with BH-adjusted P < 0.05", 13)
      return(invisible(0L))
    }
    L <- layout_edges(z, edges)
    e <- L$edges
    left <- L$left
    right <- L$right
    # The two polygon boundaries follow smoothstep curves with zero end slope.
    t <- seq(0, 1, length.out = 121L)
    s <- 3*t^2 - 2*t^3
    x <- 82 + (334 - 82) * t
    width_at <- (1-s) * L$band + s * L$end_band
    for (i in seq_len(nrow(e))) {
      y <- (1-s) * e$start[i] + s * e$end[i]
      fill <- unname(path_cols[e$ID[i]])
      if (is.na(fill)) stop("Missing ribbon color for ", e$ID[i])
      grid.polygon(U(c(x, rev(x))), U(936 - c(y, rev(y + width_at))),
                   gp = gpar(col = NA, fill = grDevices::adjustcolor(fill, alpha.f = 0.43)),
                   name = paste0("link_", i))
    }
    box_at(70, left$top, 82, left$bottom, unname(gene_cols[L$genes]))
    box_at(334, right$top, 347, right$bottom, unname(path_cols[z$ID]))
    txt(65, left$mid, unname(id_to_symbol[L$genes]),
        min(10.6, 0.79 * min(c(15, diff(left$mid)))), "right")
    for (i in seq_len(nrow(z))) {
      name <- paste(strwrap(as.character(z$Description[i]), width = 38), collapse = "\n")
      # Fine white halo keeps labels readable while the ribbons stay visible.
      fs <- 10.3
      tg <- textGrob(name, gp = gpar(fontfamily = "sans", fontface = "bold", fontsize = fs))
      w <- convertWidth(grobWidth(tg), "native", valueOnly = TRUE)
      fs <- fs * min(1, 231 / max(1, w))
      for (angle in seq(0, 7*pi/4, by = pi/4)) {
        txt(329 + 0.85*cos(angle), right$mid[i] + 0.85*sin(angle),
            name, fs, "right", col = "#FFFFFF")
      }
      txt(329, right$mid[i], name, fs, "right")
    }
    # Bubbles share the exact target midpoints.
    x0 <- panel04$x0
    x1 <- panel04$x1
    box_at(x0, panel04$top, x1, panel04$bottom, "white", "#333333")
    score <- -log10(pmax(z$p.adjust, .Machine$double.xmin))
    dot(x0 + (x1 - x0) * ratio(z$GeneRatio) / xmax,
        right$mid, radius(z$Count), color_at(score))
    ticks <- pretty(c(0, xmax), n = 4)
    ticks <- ticks[ticks >= 0 & ticks <= xmax]
    tx <- x0 + (x1 - x0) * ticks / xmax
    grid.segments(U(tx), U(936-panel04$bottom), U(tx), U(936-panel04$bottom-5), gp = gpar(col = "#333333"))
    txt(tx, panel04$bottom + 17, format(ticks, trim = TRUE, nsmall = 2), 10, col = "#444444")
    txt((x0+x1)/2, 914, "GeneRatio", 12)
    txt(195, 914, "Upregulated Gene-Term relationship", 11.7)
    txt(602, 538, "-log10(p.adjust)", 11.5, "left")
    vals <- seq(color_lim[2], color_lim[1], length.out = 128)
    strip_y <- seq(553, 647, length.out = length(vals) + 1L)
    box_at(603.5, head(strip_y, -1L), 622.5, tail(strip_y, -1L) + 0.3, color_at(vals))
    ticks <- pretty(color_lim, n = 4)
    ticks <- ticks[ticks >= color_lim[1] & ticks <= color_lim[2]]
    if (!length(ticks)) ticks <- color_lim[1]
    txt(630, 647 - 94 * (ticks - color_lim[1]) / max(diff(color_lim), 1e-12),
        format(ticks, digits = 3, trim = TRUE), 10, "left")
    txt(602, 678, "Count", 11.5, "left")
    k <- unique(round(seq(1, count_max, length.out = 5)))
    cy <- 702 + (seq_along(k) - 1) * 29
    dot(rep(614, length(k)), cy, radius(k), "#111111")
    txt(633, cy, k, 10, "left")
    invisible(nrow(e))
  }

  # 8. Write one vector PDF.
  save_linked <- function(z, edges, label, N, filename) {
    path <- file.path(out_dir, filename)
    if (file.exists(path) && !isTRUE(overwrite_outputs)) {
      message("Keeping existing PDF: ", path, "\nA temporary preview will be generated. ",
              "Set overwrite_outputs to TRUE to replace the existing PDF.")
      path <- tempfile("04_KEGG_preview_", fileext = ".pdf")
    }
    if (capabilities("cairo")) {
      grDevices::cairo_pdf(path, width = 10, height = 13, family = "sans", bg = "white")
    } else {
      grDevices::pdf(path, width = 10, height = 13, version = "1.4",
                     family = "Helvetica", useDingbats = FALSE, bg = "white")
    }
    on.exit(grDevices::dev.off(), add = TRUE)
    drawn <- draw_kegg(z, edges, label, N)
    if (drawn != sum(z$Count)) stop("Ribbon count mismatch.")
    message(label, " | ", length(unique(edges$EntrezID)), " genes | ",
            nrow(z), " pathways | ", drawn, " ribbons = sum(Count)")
    invisible(path)
  }

  pdf_file <- save_linked(top, links, label, summary_table$Effective_background, pdf_name)
  if (!file.exists(pdf_file) || !isTRUE(file.size(pdf_file) > 0)) stop("Failed to write PDF.")
  message("Saved: ", pdf_file)
  if (interactive()) draw_kegg(top, links, label, summary_table$Effective_background)
  list(mode = analysis_mode, archive_file = archive_file,
       summary = summary_table, results = z, top10 = top, links = links,
       query_ids = gene, input_file = input_file, pdf = pdf_file,
       clusterProfiler_version = if (archived) NA_character_ else as.character(utils::packageVersion("clusterProfiler")),
       run_date = Sys.Date())
})
