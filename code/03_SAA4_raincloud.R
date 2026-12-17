# ============================================================
# SAA4 abundance raincloud plot
# Groups: NL and L
# Statistical test: Wilcoxon rank-sum test
# ============================================================

# Run from the project root or code/. Keep the archived figure unless explicitly replaced.
overwrite_outputs <- FALSE
root <- getwd()
if (tolower(basename(root)) == "code") root <- dirname(root)
output_dir <- file.path(root, "results")
output_file <- file.path(output_dir, "03_SAA4_raincloud.pdf")
if (file.exists(output_file) && !isTRUE(overwrite_outputs))
  stop("PDF exists. Set overwrite_outputs to TRUE to replace it: ", output_file)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(output_dir)) stop("Cannot create directory: ", output_dir)


library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(gghalves)
library(ggsignif)

# ============================================================
# 1. Load the source data
# ============================================================

input_file <- file.path(root, "data", "疾病差异分析.xlsx")

if (!file.exists(input_file) && interactive()) input_file <- file.choose()
if (!file.exists(input_file)) stop("Missing workbook: ", input_file)

df <- read_excel(
  path = input_file,
  sheet = 1,
  .name_repair = "minimal"
)
if (anyDuplicated(names(df)[grepl("^S[0-9]+_(Control|injured)$", names(df))]))
  stop("Duplicate sample columns. Check the source workbook.")

# Check the gene annotation column

gene_col <- "PG.Genes"

if (!gene_col %in% colnames(df)) {
  stop("The PG.Genes column was not found.")
}

# ============================================================
# 2. Extract SAA4
# ============================================================

df_saa4 <- df %>%
  mutate(
    gene = toupper(trimws(as.character(.data[[gene_col]])))
  ) %>%
  filter(gene == "SAA4")

if (nrow(df_saa4) == 0) {
  stop("SAA4 was not found in the source data.")
}

if (nrow(df_saa4) > 1) {
  stop("Multiple SAA4 entries were found. Check protein annotations.")
}

# ============================================================
# 3. Identify sample columns
# ============================================================

control_cols <- grep(
  "^S\\d+_Control$",
  colnames(df_saa4),
  value = TRUE
)

injured_cols <- grep(
  "^S\\d+_injured$",
  colnames(df_saa4),
  value = TRUE
)

cat("Control sample columns:", length(control_cols), "\n")
cat("Injured sample columns:", length(injured_cols), "\n")

if (length(control_cols) == 0 ||
    length(injured_cols) == 0) {
  stop("Required sample columns were not found.")
}

if (length(control_cols) != 55 ||
    length(injured_cols) != 55) {
  warning("Expected 55 sample columns per group. Check the input data.")
}

sample_cols <- c(control_cols, injured_cols)

# Shared identifiers alone do not establish donor pairing. Check the study design.

control_ids <- sub("_Control$", "", control_cols)
injured_ids <- sub("_injured$", "", injured_cols)

cat(
  "Matching sample identifiers:",
  length(intersect(control_ids, injured_ids)),
  "\n"
)

# ============================================================
# 4. Convert expression values to numeric format
# ============================================================

convert_numeric <- function(x) {

  out <- suppressWarnings(as.numeric(x))

  if (any(!is.na(x) & is.na(out))) {
    stop("Non-numeric values were found in sample columns.")
  }

  return(out)
}

df_saa4 <- df_saa4 %>%
  mutate(
    across(
      all_of(sample_cols),
      convert_numeric
    )
  )

# ============================================================
# 5. Reshape data from wide to long format
# ============================================================

dat <- df_saa4 %>%
  select(
    gene,
    all_of(sample_cols)
  ) %>%
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "sample",
    values_to = "value"
  ) %>%
  mutate(
    sample_id = sub(
      "_(Control|injured)$",
      "",
      sample
    ),

    group = case_when(
      grepl("_Control$", sample) ~ "NL",
      grepl("_injured$", sample) ~ "L",
      TRUE ~ NA_character_
    ),

    group = factor(
      group,
      levels = c("NL", "L")
    )
  )

if (anyNA(dat$group)) {
  stop("Unexpected sample group labels were found.")
}

# Remove missing and non-finite values

dat <- dat %>%
  filter(
    !is.na(value),
    is.finite(value)
  )

# Check the number of valid observations

sample_counts <- table(dat$group)

cat("\nValid observations per group:\n")

print(sample_counts)

if (any(sample_counts < 2)) {
  stop("Insufficient valid observations in one or both groups.")
}

# ============================================================
# 6. Statistical analysis
# Original unpaired rank-sum test. If the same donors supplied both
# tissues, confirm pairing before interpreting the P value.
# ============================================================

wilcox_result <- wilcox.test(
  value ~ group,
  data = dat
)

p_value <- wilcox_result$p.value
if (!is.finite(p_value)) stop("Wilcoxon P value is undefined. Check sample variation.")

p_label <- sprintf(
  "p = %.2g",
  p_value
)

print(wilcox_result)

y_pos <- max(
  dat$value,
  na.rm = TRUE
) * 1.08

# ============================================================
# 7. Define the color palette
# ============================================================

my_color <- c(
  "NL" = "#98C3CE",
  "L"  = "#F4D3D4"
)

# ============================================================
# 8. Construct the raincloud plot
# ============================================================

p_saa4 <- ggplot(
  dat,
  aes(x = group, y = value)
) +

  # Individual observations

  geom_jitter(
    aes(color = group),
    position = position_jitter(
      width = 0.10,
      height = 0,
      seed = 123
    ),
    size = 1.5,
    alpha = 0.9
  ) +

  # Right-sided half violin

  geom_half_violin(
    aes(fill = group),
    side = "r",
    position = position_nudge(x = 0.25),
    trim = FALSE,
    alpha = 0.85,
    color = "black"
  ) +

  # Boxplot

  geom_boxplot(
    width = 0.12,
    fill = "white",
    outlier.shape = NA,
    position = position_nudge(x = 0.25),
    color = "black"
  ) +

  # Statistical significance

  geom_signif(
    comparisons = list(c("NL", "L")),
    annotations = p_label,
    y_position = y_pos,
    tip_length = 0,
    textsize = 5,
    vjust = -0.2
  ) +

  # Color scales

  scale_fill_manual(
    values = my_color,
    guide = "none"
  ) +

  scale_color_manual(
    values = my_color,
    guide = "none"
  ) +

  # Axis labels and title

  labs(
    x = NULL,
    y = "Value",
    title = "SAA4"
  ) +

  # Plot theme

  theme_classic(base_size = 16) +

  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "plain",
      size = 26
    ),

    axis.title = element_text(
      size = 22,
      face = "plain"
    ),

    axis.text = element_text(
      size = 18,
      face = "plain",
      color = "black"
    ),

    legend.position = "none"
  )

# ============================================================
# 9. Display and export the plot
# ============================================================

if (interactive()) print(p_saa4)

ggsave(
  filename = output_file,
  plot = p_saa4,
  width = 6.5,
  height = 5.5
)

message("Saved: ", normalizePath(output_file, winslash = "/"))
