# ============================================================
# Aβ42 and ThT heatmap
# Treatment groups: Ctrl, IL-1β, and TNF-α
# Sample types: Supernatant and Lysate
# Normalization: log2 fold change relative to the control mean
# ============================================================

# Run from the project root or code/. Keep the archived figure unless explicitly replaced.
overwrite_outputs <- FALSE
root <- getwd()
if (tolower(basename(root)) == "code") root <- dirname(root)
output_dir <- file.path(root, "results")
output_file <- file.path(output_dir, "01_Abeta42_ThT_log2FC_three_groups.pdf")
if (file.exists(output_file) && !isTRUE(overwrite_outputs))
  stop("PDF exists. Set overwrite_outputs to TRUE to replace it: ", output_file)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(output_dir)) stop("Cannot create directory: ", output_dir)


library(ComplexHeatmap)
library(circlize)
library(grid)

# ============================================================
# 1. Define labels
# ============================================================

tnfa_label <- "TNF-\u03B1"
il1b_label <- "IL-1\u03B2"
ab42_label <- "A\u03B242"

groups <- c("Ctrl", il1b_label, tnfa_label)

# ============================================================
# 2. Input raw experimental data
# ============================================================

ThT_supernatant <- data.frame(
  Ctrl = c(5092.607, 5463.491, 5760.610),
  `IL-1β` = c(5359.091, 5147.560, 5059.725),
  `TNF-α` = c(6620.163, 6504.869, 6153.994),
  check.names = FALSE
)

ThT_lysate <- data.frame(
  Ctrl = c(96271.86, 108644.7, 110080.6),
  `IL-1β` = c(104465, 100312.3, 100716.6),
  `TNF-α` = c(144078.3, 146497.1, 140550.2),
  check.names = FALSE
)

Ab42_supernatant <- data.frame(
  Ctrl = c(105.6053, 110.4961, 142.4209),
  `IL-1β` = c(336.0632, 349.9377, 360.9219),
  `TNF-α` = c(354.1387, 300.1406, 332.3335),
  check.names = FALSE
)

Ab42_lysate <- data.frame(
  Ctrl = c(27.8656, 31.49041, 35.29347),
  `IL-1β` = c(116.1319, 101.6286, 112.6659),
  `TNF-α` = c(126.1964, 126.3003, 125.8053),
  check.names = FALSE
)

# ============================================================
# 3. Calculate log2 fold change
# Each measurement is normalized to the corresponding
# control mean within the same assay and sample type.
# ============================================================

calc_log2fc <- function(df) {

  stopifnot(identical(names(df), groups), all(is.finite(as.matrix(df))), all(df > 0))
  ctrl_mean <- mean(df$Ctrl)

  log2(as.matrix(df) / ctrl_mean)
}

ThT_sup_log2fc  <- calc_log2fc(ThT_supernatant)
ThT_lys_log2fc  <- calc_log2fc(ThT_lysate)

Ab42_sup_log2fc <- calc_log2fc(Ab42_supernatant)
Ab42_lys_log2fc <- calc_log2fc(Ab42_lysate)

# ============================================================
# 4. Construct the heatmap matrix
# Rows: Ctrl, IL-1β, and TNF-α
# Columns: Aβ42 replicates 1-3 and ThT replicates 1-3
# ============================================================

make_block <- function(tht_mat, ab42_mat) {

  out <- cbind(
    t(ab42_mat),
    t(tht_mat)
  )

  colnames(out) <- c(
    "1", "2", "3",
    "1", "2", "3"
  )

  rownames(out) <- groups

  return(out)
}

mat_sup <- make_block(
  tht_mat = ThT_sup_log2fc,
  ab42_mat = Ab42_sup_log2fc
)

mat_lys <- make_block(
  tht_mat = ThT_lys_log2fc,
  ab42_mat = Ab42_lys_log2fc
)

mat <- rbind(mat_sup, mat_lys)

print(round(mat, 3))

# ============================================================
# 5. Define row and column groups
# ============================================================

row_split <- factor(
  c(
    rep("Supernatant", 3),
    rep("Lysate", 3)
  ),
  levels = c("Supernatant", "Lysate")
)

column_split <- factor(
  c(
    rep(ab42_label, 3),
    rep("ThT", 3)
  ),
  levels = c(ab42_label, "ThT")
)

# ============================================================
# 6. Define the color scale
# ============================================================

col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("#4C72B0", "#F8F8F8", "#F4A6A6")
)

# ============================================================
# 7. Construct the heatmap
# ============================================================

ht <- Heatmap(
  mat,
  name = "log2FC",
  col = col_fun,

  row_split = row_split,
  column_split = column_split,

  cluster_rows = FALSE,
  cluster_columns = FALSE,

  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(
    fontsize = 11,
    fontface = "bold"
  ),

  show_column_names = TRUE,
  column_names_side = "top",
  column_names_gp = gpar(
    fontsize = 11,
    fontface = "bold"
  ),
  column_names_rot = 0,

  width = unit(3.8, "cm"),
  height = unit(4.8, "cm"),

  row_gap = unit(4, "mm"),

  row_title_rot = 90,
  row_title_gp = gpar(
    fontsize = 11,
    fontface = "bold"
  ),

  column_title_gp = gpar(
    fontsize = 12,
    fontface = "bold"
  ),

  rect_gp = gpar(
    col = "white",
    lwd = 1.2
  ),

  heatmap_legend_param = list(
    title = "log2FC",
    at = c(-2, -1, 0, 1, 2),
    labels = c("-2", "-1", "0", "1", "2"),

    title_gp = gpar(
      fontsize = 11,
      fontface = "bold"
    ),

    labels_gp = gpar(
      fontsize = 10
    )
  )
)

# ============================================================
# 8. Draw the heatmap and add horizontal lines
# ============================================================

draw_heatmap <- function() {

  draw(ht)

  for (i in 1:2) {

    decorate_column_title("log2FC", slice = i, {

      grid.lines(
        x = unit(c(0.12, 0.88), "npc"),
        y = unit(c(0, 0), "npc"),
        gp = gpar(
          col = "black",
          lwd = 1.2
        )
      )
    })
  }
}

# 9. Export one PDF. A second drawing is only for the RStudio plot pane.
if (!capabilities("cairo")) stop("Use R with Cairo support for Greek letters.")
grDevices::cairo_pdf(filename = output_file, width = 6, height = 4)
tryCatch(draw_heatmap(), finally = grDevices::dev.off())
if (interactive()) draw_heatmap()
message("Saved: ", normalizePath(output_file, winslash = "/"))
