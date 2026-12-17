# 05 | RNA-seq radar plots for 33 selected mouse chondrocyte genes.
# A: TNF-alpha (zero reference). B: TNF-alpha + Abeta42.
# Red profile: log2(B/A) as provided in the full differential expression table.
# Run with Source in RStudio or Rscript code/05_Abeta42_cartilage_radar.R
# from the project root. Optional CLI arguments: full table, output directory.
# Uses base R only. No significance or expression threshold is applied.
# The PDF is the only file written. Inspect radar_05, p_not_lt_005, p_missing
# and fdr_not_lt_005 in RStudio for the gene-level statistics.

# Run from the project root or code/. Keep the archived figure unless explicitly replaced.
overwrite_outputs <- FALSE
radar_05 <- local({
  root <- getwd()
  if (tolower(basename(root)) == "code") root <- dirname(root)
  args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
  input <- if (length(args)) args[1] else file.path(root, "data", "A-vs-B.all.annot.xls")
  if (!file.exists(input) && interactive()) {
    message("Select the full A-vs-B.all.annot.xls table, not the filtered table.")
    input <- file.choose()
  }
  if (!file.exists(input)) stop("Missing full input table: ", input)
  input <- normalizePath(input, winslash = "/", mustWork = TRUE)
  output <- if (length(args) > 1L) args[2] else file.path(root, "results")
  pdf_file <- file.path(output, "05_Abeta42_cartilage_radar.pdf")

  if (file.exists(pdf_file) && !isTRUE(overwrite_outputs))
    stop("PDF exists. Set overwrite_outputs to TRUE to replace it: ", pdf_file)

  # The source .xls is a tab-separated text file. Use the original values.
  if (length(strsplit(readLines(input, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]) < 4L) {
    stop("Choose the tab-separated full A-vs-B.all.annot.xls, not date.csv.")
  }
  dat <- read.delim(input, sep = "\t", quote = "", comment.char = "", fill = FALSE,
                    check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = c("", "NA", "NaN", "--", "-"))
  if (nrow(dat) != 22186L) stop("Expected the full 22,186-row study table.")
  fields <- c("Symbol", "log2(fc)", "PValue", "FDR")
  has_means <- all(c("A_mean", "B_mean") %in% names(dat))
  if (has_means) fields <- c(fields, "A_mean", "B_mean")
  if (!all(fields %in% names(dat))) {
    stop("Missing columns: ", paste(setdiff(fields, names(dat)), collapse = ", "))
  }
  dat$Symbol <- trimws(dat$Symbol)
  if (!all(vapply(dat[fields[-1L]], function(x) is.numeric(x) || all(is.na(x)), logical(1)))) {
    stop("Check the numeric columns of the original full table.")
  }

  # Each list is ordered clockwise from 12 o'clock. Categories reproduce
  # the figure's annotation; they are not an enrichment-test result.
  # Keep each symbol tied to its category even when the order changes.
  # Values index the six legend entries below, in display order.
  catabolic <- c(Mmp3 = 1L, Nos2 = 2L, Ptgs2 = 2L, Ptges = 2L, Ccl2 = 2L,
                 Cxcl1 = 2L, Cxcl2 = 2L, Lcn2 = 2L, Nfkbiz = 3L, Tlr4 = 3L,
                 Tlr2 = 3L, Ctsl = 1L, Ctsb = 1L, Mmp12 = 1L)
  anabolic <- c(Col2a1 = 4L, Igf1 = 6L, Fam20b = 6L, Chst11 = 6L, Csgalnact1 = 6L,
                Matn3 = 5L, Matn1 = 5L, Col9a1 = 5L, Serpinh1 = 5L, Col11a2 = 5L,
                Tgfb2 = 5L, Acan = 4L, Fgfr3 = 4L, Atp7a = 4L, Sox6 = 4L,
                Sox9 = 4L, Creb3l2 = 4L, Col11a1 = 4L, Epyc = 4L)
  categories <- c("Matrix catabolism-related", "Inflammatory output",
                  "Inflammatory regulation and signaling", "Cartilage development",
                  "Extracellular matrix organization", "Proteoglycan metabolism")
  fill <- c("#E9E2F8", "#FCE0EF", "#FFF1E9", "#E0EDFC", "#E2F8F8", "#F0F9E8")
  outline <- c("#B266D9", "#F068A8", "#FF9377", "#7066E0", "#36D0D9", "#66D988")
  group_colors <- c(A = "#236799", B = "#D83A3A")
  group <- c(catabolic, anabolic)
  targets <- names(group)
  left <- seq_along(catabolic)
  right <- length(catabolic) + seq_along(anabolic)
  stopifnot(length(left) == 14L, length(right) == 19L, !anyDuplicated(targets),
            all(group %in% seq_along(categories)))
  hits <- tabulate(match(dat$Symbol, targets), nbins = length(targets))
  if (any(hits != 1L)) {
    stop("Use A-vs-B.all.annot.xls. Missing or duplicated targets: ",
         paste(targets[hits != 1L], collapse = ", "))
  }
  src <- dat[match(targets, dat$Symbol), fields, drop = FALSE]
  d <- data.frame(Panel = rep(c("Catabolic", "Anabolic"), c(length(left), length(right))),
                  Gene = targets, Category = categories[group], log2FC = src[["log2(fc)"]],
                  PValue = src$PValue, FDR = src$FDR, stringsAsFactors = FALSE)
  for (key in c("PValue", "FDR")) {
    if (any(d[[key]] < 0 | d[[key]] > 1, na.rm = TRUE)) stop("Invalid ", key)
  }
  invalid <- !is.finite(d$log2FC) | abs(d$log2FC) > 2
  if (any(invalid)) {
    stop("Missing or out-of-range log2FC (fixed range -2 to 2): ",
         paste(d$Gene[invalid], collapse = ", "))
  }
  # Audit only. The plotted values always come from log2(fc).
  if (has_means) {
    check <- is.finite(src$A_mean) & src$A_mean > 0 & is.finite(src$B_mean) & src$B_mean > 0
    delta <- abs(log2(src$B_mean[check] / src$A_mean[check]) - d$log2FC[check])
    if (any(delta > 1e-4)) {
      stop("Check B/A direction and input precision for: ",
           paste(d$Gene[check][delta > 1e-4], collapse = ", "))
    }
    if (!all(check)) message("Mean-ratio audit unavailable for: ", paste(d$Gene[!check], collapse = ", "))
  } else {
    message("No A_mean/B_mean pair. Using supplied log2(fc) without the direction audit.")
  }
  message("Plotting all 33 selected genes. P values and FDR are reported only.")
  print(d[c("Panel", "Gene", "log2FC", "PValue", "FDR")], row.names = FALSE, digits = 5)

  # Geometry and line styles match the original two-panel figure.
  width <- 10.8
  height <- 4.3
  cy <- height * 0.49
  radius <- min(height * 0.314, width * 0.125)
  ticks <- seq(-2, 2, by = 0.5)
  radial <- function(x) radius * 0.9 * (x + 2) / 4
  circle <- seq(0, 2*pi, length.out = 721)
  panel <- function(rows, cx, title) {
    n <- length(rows)
    groups <- group[rows]
    theta <- pi/2 - 2*pi*(seq_len(n) - 1)/n
    arc_gap <- pi/180
    for (i in seq_len(n)) {
      a <- theta[i] - pi/n
      b <- theta[i] + pi/n
      angle <- seq(a, b, length.out = 60)
      polygon(cx + radial(2)*c(0, cos(angle)), cy + radial(2)*c(0, sin(angle)),
              col = fill[groups[i]], border = NA)
      if (groups[i %% n + 1L] != groups[i]) a <- a + arc_gap
      if (groups[(i - 2L) %% n + 1L] != groups[i]) b <- b - arc_gap
      arc <- seq(a, b, length.out = 60)
      lines(cx + radius*cos(arc), cy + radius*sin(arc),
            col = outline[groups[i]], lwd = 1.2, lend = "butt")
    }
    for (v in ticks) {
      lines(cx + radial(v)*cos(circle), cy + radial(v)*sin(circle), col = "#E0E1E5", lwd = 0.5)
    }
    xx <- cos(theta)
    yy <- sin(theta)
    segments(cx, cy, cx + radial(2)*xx, cy + radial(2)*yy, col = "#E4E5E8", lwd = 0.5)
    lines(cx + radial(0)*cos(circle), cy + radial(0)*sin(circle), col = group_colors["A"], lwd = 1.2)
    points(cx + radial(0)*xx, cy + radial(0)*yy, pch = 16, col = group_colors["A"], cex = 0.48)
    r <- radial(d$log2FC[rows])
    loop <- c(seq_len(n), 1L)
    lines(cx + (r*xx)[loop], cy + (r*yy)[loop], col = group_colors["B"], lwd = 1.3)
    points(cx + r*xx, cy + r*yy, pch = 16, col = group_colors["B"], cex = 0.5)
    for (i in seq_len(n)) {
      ax <- if (xx[i] > 0.05) 0 else if (xx[i] < -0.05) 1 else 0.5
      ay <- if (yy[i] > 0.9) 0 else if (yy[i] < -0.9) 1 else 0.5
      text(cx + radius*1.055*xx[i], cy + radius*1.055*yy[i], d$Gene[rows[i]],
           adj = c(ax, ay), font = 3, cex = 1)
    }
    tick_text <- ifelse(ticks == 0, "0", sprintf("%+.1f", ticks))
    text(cx - radius*0.045, cy + radial(ticks), tick_text, adj = c(1, 0.5),
         cex = 0.75, col = "#444444")
    text(cx, cy + radius*1.40, title, cex = 1.20)
  }

  draw_legend <- function(left, right) {
    size <- 0.95
    step <- strheight("M", cex = size) * 1.45
    block <- function(indices, top, right_align) {
      x <- if (right_align) right - 0.16 else left + 0.16
      bx <- if (right_align) right - 0.05 else left + 0.05
      h <- 5.5/72/2
      for (i in indices) {
        # Fit category labels even when Arial is substituted on another system.
        lines <- ""
        for (word in strsplit(categories[i], " ", fixed = TRUE)[[1]]) {
          j <- length(lines)
          joined <- trimws(paste(lines[j], word))
          if (nzchar(lines[j]) && strwidth(joined, cex = size) > right - left - 0.16) {
            lines <- c(lines, word)
          } else lines[j] <- joined
        }
        ys <- top - (seq_along(lines) - 1)*step
        text(x, ys, lines, adj = c(as.numeric(right_align), 0.5), cex = size)
        y <- mean(range(ys))
        rect(bx-h, y-h, bx+h, y+h, col = fill[i], border = outline[i], lwd = 0.7)
        top <- min(ys) - step - 0.07
      }
    }
    block(1:3, height*0.885, FALSE)
    labels <- expression(paste("TNF-", alpha, " (reference)"), paste("TNF-", alpha, " + A", beta[42]))
    x <- (left + right - 0.41 - 0.13 - max(strwidth(labels, cex = size)))/2
    ys <- cy + c(0.13, -0.13)
    for (i in 1:2) {
      segments(x, ys[i], x + 0.41, ys[i], col = group_colors[i], lwd = 1.3)
      points(x + 0.205, ys[i], pch = 16, col = group_colors[i], cex = 0.8)
      text(x + 0.54, ys[i], labels[i], adj = c(0, 0.5), cex = size)
    }
    block(4:6, height*0.335, TRUE)
  }

  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output)) stop("Cannot create directory: ", output)
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(pdf_file, width, height, pointsize = 10, family = "Arial")
  } else {
    grDevices::pdf(pdf_file, width, height, pointsize = 10, family = "Helvetica", useDingbats = FALSE)
  }
  tryCatch({
    par(mar = rep(0, 4), oma = rep(0, 4), xpd = NA)
    plot.new()
    plot.window(xlim = c(0, width), ylim = c(0, height), asp = 1, xaxs = "i", yaxs = "i")
    panel(left, width*0.237, "Catabolic and inflammatory factors")
    panel(right, width*0.774, "Anabolic factor")
    draw_legend(width*0.389, width*0.615)
  }, finally = grDevices::dev.off())
  message("Saved: ", normalizePath(pdf_file, winslash = "/"))
  d
})

# Report thresholds never affect the plot or its gene order.
p_not_lt_005 <- subset(radar_05, !is.na(PValue) & PValue >= 0.05, select = -Category)
p_missing <- subset(radar_05, is.na(PValue), select = -Category)
fdr_not_lt_005 <- subset(radar_05, !is.na(FDR) & FDR >= 0.05, select = -Category)
message("Raw P >= 0.05 (", nrow(p_not_lt_005), "): ", paste(p_not_lt_005$Gene, collapse = ", "))
message("Missing P: ", nrow(p_missing), " | Missing FDR: ", sum(is.na(radar_05$FDR)))
message("FDR >= 0.05 (", nrow(fdr_not_lt_005), "): ", paste(fdr_not_lt_005$Gene, collapse = ", "))
