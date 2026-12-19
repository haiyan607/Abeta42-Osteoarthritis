# 09 | GSE147529 | WT mouse articular cartilage after DMM or sham surgery
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147529
# Study: https://doi.org/10.1038/s41467-020-18208-y
#
# RStudio: Source from the repository root or code/ directory.
# Input: data/GSE147529/GSE147529_RAW.tar or its extracted GSE147529_RAW/ folder.
# Output: results/GSE147529_TPM_log2FC_6genes.pdf
# For an existing dataset folder, set GSE147529_DIR or supply a command-line path:
# Rscript code/09_GSE147529_TPM_log2FC_6genes.R [data_directory] [output_directory]
# Only a second explicit argument overrides the project results/ folder.
#
# The four WT groups each have one pooled RNA-seq profile. The plot describes
# abundance and within-week changes. It does not estimate significance.
# Requires R with Cairo support and the bundled grid package.

library(grid)

# 1. Paths and display settings
work_dir <- Sys.getenv("GSE147529_DIR", unset = "")
overwrite_outputs <- FALSE
max_radius <- 20
title_fill <- "#4178E6"
font_family <- "Arial"
if (.Platform$OS.type == "windows" && interactive() && font_family == "Arial") {
  grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
}

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Expected a data directory and an optional output directory.")
if (length(args)) work_dir <- args[1L]
root <- getwd()
if (tolower(basename(root)) == "code") root <- dirname(root)
if (!nzchar(work_dir)) {
  work_dir <- if (file.exists(file.path(root, "GSE147529_RAW.tar")) ||
                  dir.exists(file.path(root, "GSE147529_RAW"))) root else
    file.path(root, "data", "GSE147529")
}
out_dir <- file.path(root, "results")
if (length(args) == 2L) out_dir <- args[2L]
pdf_file <- file.path(out_dir, "GSE147529_TPM_log2FC_6genes.pdf")

# 2. Fixed gene order and mouse Ensembl IDs. All TPM values come from GEO files.
# ID reference: https://www.informatics.jax.org/downloads/reports/MGI_Gene_Model_Coord.rpt
gene_ids <- c(
  App    = "ENSMUSG00000022892",
  Psen1  = "ENSMUSG00000019969",
  Bace1  = "ENSMUSG00000032086",
  Mmp3   = "ENSMUSG00000043613",
  Mmp13  = "ENSMUSG00000050578",
  Ptgs2  = "ENSMUSG00000032487"
)
target_genes <- names(gene_ids)
samples <- c(
  "Sham-2w" = "GSM4432655", "DMM-2w" = "GSM4432656",
  "Sham-4w" = "GSM4432659", "DMM-4w" = "GSM4432660"
)

# 3. Match each WT accession exactly and verify the week and treatment.
# Source filenames contain 2_WT_Sham, 2_WT_DMM, 4_WT_SHAM or 4_WT_DMM.
select_wt <- function(paths) {
  prefixes <- paste(samples, c("2_WT_Sham", "2_WT_DMM", "4_WT_Sham", "4_WT_DMM"), sep = "_")
  picks <- vapply(seq_along(samples), function(i) {
    hits <- paths[startsWith(basename(paths), paste0(samples[i], "_"))]
    if (length(hits) > 1L) stop("Duplicate expression files for ", samples[i])
    if (!length(hits)) return(NA_character_)
    if (!startsWith(toupper(basename(hits)), paste0(toupper(prefixes[i]), "_")))
      stop("Check the genotype, week and treatment in ", basename(hits))
    hits
  }, character(1))
  setNames(picks, names(samples))
}

read_tpm <- function(path) {
  # Read only gene IDs and TPM, skipping long transcript lists and other fields.
  header <- names(read.delim(path, nrows = 0, check.names = FALSE, quote = "", comment.char = ""))
  if (sum(header == "gene_id") != 1L || sum(header == "TPM") != 1L)
    stop("Expected one gene_id column and one TPM column in ", basename(path))
  classes <- rep("NULL", length(header))
  classes[header == "gene_id"] <- "character"
  classes[header == "TPM"] <- "numeric"
  dat <- read.delim(path, colClasses = classes, check.names = FALSE,
                    quote = "", comment.char = "", fill = FALSE, stringsAsFactors = FALSE)
  ids <- sub("[.][0-9]+$", "", dat$gene_id)
  matches <- tabulate(match(ids, gene_ids), nbins = length(gene_ids))
  if (any(matches != 1L))
    stop("Missing or duplicate gene ID in ", basename(path), ": ",
         paste(target_genes[matches != 1L], collapse = ", "))
  values <- dat$TPM[match(gene_ids, ids)]
  if (any(!is.finite(values) | values <= 0))
    stop("A finite positive TPM is required for unadjusted log2 ratios in ", basename(path),
         ". Check ", paste(target_genes[!is.finite(values) | values <= 0], collapse = ", "))
  setNames(values, target_genes)
}

read_wt_profiles <- function(work_dir) {
  raw_dir <- file.path(work_dir, "GSE147529_RAW")
  archive <- file.path(work_dir, "GSE147529_RAW.tar")
  pattern <- "[.]genes[.]results[.]txt([.]gz)?$"
  paths <- if (dir.exists(raw_dir)) {
    list.files(raw_dir, pattern = pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  } else character()
  files <- select_wt(paths)

  # Use a single source for all four profiles. Fall back to the complete TAR
  # if the extracted directory contains only a subset of the required files.
  if (anyNA(files)) {
    if (!file.exists(archive))
      stop("Missing WT inputs for ", paste(names(files)[is.na(files)], collapse = ", "),
           ". Supply ", archive, " or the extracted files under ", raw_dir)
    members <- utils::untar(archive, list = TRUE, tar = "internal")
    # Only the plain top-level filenames from the GEO archive are needed.
    members <- members[grepl("^(\\./)?[A-Za-z0-9_.-]+$", members) &
                       grepl(pattern, members, ignore.case = TRUE)]
    wanted <- select_wt(members)
    if (anyNA(wanted))
      stop("Missing WT profiles in the archive: ", paste(names(wanted)[is.na(wanted)], collapse = ", "))
    td <- tempfile("GSE147529_WT_")
    if (!dir.create(td)) stop("Cannot create a temporary directory.")
    on.exit(unlink(td, recursive = TRUE), add = TRUE)
    status <- utils::untar(archive, files = unname(wanted), exdir = td, tar = "internal")
    files <- setNames(file.path(td, wanted), names(samples))
    if (status != 0L || !all(file.exists(files))) stop("WT file extraction failed.")
  }
  message("WT inputs in plotting order:")
  print(setNames(basename(files), names(files)))
  vapply(files, read_tpm, setNames(numeric(length(gene_ids)), target_genes))
}

# 4. Use the matched Sham profile for each week. Only the area metric adds 1.
tpm_matrix <- read_wt_profiles(work_dir)
stopifnot(identical(rownames(tpm_matrix), target_genes),
          identical(colnames(tpm_matrix), names(samples)))
abundance <- log2(tpm_matrix + 1)
ref <- tpm_matrix[, c("Sham-2w", "Sham-2w", "Sham-4w", "Sham-4w")]
log2_fc <- log2(tpm_matrix / ref)
stopifnot(all(is.finite(log2_fc)), all(log2_fc[, c("Sham-2w", "Sham-4w")] == 0),
          all(sign(log2_fc) == sign(tpm_matrix - ref)))

# 5. Square-root scaling makes disk area proportional to log2(TPM + 1).
size_limit <- max(8, ceiling(max(abundance)))
radius_for <- function(value) max_radius * sqrt(value / size_limit)
radii <- radius_for(abundance)

# Apply the same nonlinear colour map to the data and colour bar.
# The exponent enhances small changes without altering the log2FC values.
bound <- max(3, ceiling(max(abs(log2_fc))))
neg <- colorRamp(c("#E8EBF0", "#FFBC88", "#F28A54", "#CA5429", "#973112"), space = "Lab")
pos <- colorRamp(c("#E8EBF0", "#A8C9FA", "#659EF2", "#3E73E3", "#1947A2"), space = "Lab")
paint <- function(v) {
  q <- (abs(v) / bound)^0.60
  ans <- character(length(v))
  down <- v < 0
  if (any(down)) ans[down] <- rgb(neg(q[down]), maxColorValue = 255)
  if (any(!down)) ans[!down] <- rgb(pos(q[!down]), maxColorValue = 255)
  ans
}

# 6. Six genes in four columns. Keep the original row spacing.
W <- 596
plot_top <- 52.75
ys <- 85.15 + (seq_along(target_genes) - 1) * 54.26875
plot_bottom <- tail(ys, 1L) + 32.05
H <- plot_bottom + 32.65
draw_plot <- function() {
  grid.newpage()
  k <- min(convertWidth(unit(1,"npc"),"bigpts",valueOnly=TRUE)/W,
           convertHeight(unit(1,"npc"),"bigpts",valueOnly=TRUE)/H)
  pushViewport(viewport(width=unit(W*k,"bigpts"),height=unit(H*k,"bigpts"),
                        xscale=c(0,W),yscale=c(H,0)))
  on.exit(popViewport())
  txt <- function(x,y,t,size,face="plain",h=0.5,col="black") {
    grid.text(t,x,y,default.units="native",just=c(h,0.5),
              gp=gpar(fontfamily=font_family,fontsize=size*k,fontface=face,col=col))
  }
  dots <- function(x,y,r,fill) {
    grid.circle(x,y,r=unit(r*k,"bigpts"),default.units="native",
                gp=gpar(fill=fill,col=NA))
  }

  grid.rect(x=270.25,y=31.8,width=376.5,height=42,default.units="native",
            gp=gpar(fill=title_fill,col=NA))
  txt(270.25,32.6,"GSE147529",23,face="bold",col="white")
  xs <- c(136,225.75,315.5,405.25)
  div <- mean(ys[3:4])
  grid.segments(82,div,458.5,div,default.units="native",
                gp=gpar(col="#BDBDBD",lty="44",lwd=1.48*k,lineend="butt"))
  grid.rect(x=270.25,y=(plot_top+plot_bottom)/2,width=376.5,
            height=plot_bottom-plot_top,default.units="native",
            gp=gpar(fill=NA,col="black",lwd=1.58*k))
  txt(73.8,ys+0.7,target_genes,19.9,face="italic",h=1)
  txt(xs,plot_bottom+16.15,colnames(tpm_matrix),16.6,face="bold")
  for (j in seq_along(xs)) {
    dots(xs[j],ys,radii[,j],paint(log2_fc[,j]))
  }

  # Plotmath uses a true subscript in both legends.
  txt(475.5,64,expression("log"[2] * "(TPM+1)"),18,h=0)
  sizes <- c(1,3,5,7)
  ysize <- c(87,114,147,186)
  dots(495,ysize,radius_for(sizes),"#B1BDCE")
  txt(526,ysize,as.character(sizes),16,h=0)

  # Both Sham columns have log2FC = 0 relative to their own week.
  center <- plot_bottom - 67
  bar_height <- 116
  txt(475.5,center-100,expression("log"[2] * "FC"),18,h=0)
  txt(475.5,center-79,"(DMM/Sham)",17.5,h=0)
  n <- 420
  u <- (seq_len(n)-0.5)/n
  grid.rect(x=483.75,y=center+(0.5-u)*bar_height,width=16,height=bar_height/n+0.32,
            default.units="native",gp=gpar(fill=paint(bound*(2*u-1)),col=NA))
  ticks <- seq(bound,-bound,by=-1)
  ty <- center-ticks*bar_height/(2*bound)
  grid.segments(475.75,ty,491.75,ty,default.units="native",
                gp=gpar(col="#444444",lwd=0.85*k,lty="44"))
  labs <- ifelse(ticks==0,"0",sprintf("%+d",as.integer(ticks)))
  txt(501,ty+0.4,sub("^-","\u2212",labs),16,h=0)
}

# 7. Write one vector PDF. Close the device even if drawing fails.
save_plot <- function(path, overwrite = FALSE) {
  if (!capabilities("cairo")) stop("Use an R installation with Cairo support.")
  if (file.exists(path) && !isTRUE(overwrite))
    stop("PDF exists. Set overwrite_outputs to TRUE to replace it: ", path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(dirname(path))) stop("Cannot create output directory: ", dirname(path))
  tmp <- tempfile(tmpdir = dirname(path), fileext = ".pdf")
  on.exit(unlink(tmp), add = TRUE)
  grDevices::cairo_pdf(tmp, width = 6.3, height = 6.3 * H / W, family = font_family, bg = "white")
  tryCatch(draw_plot(), finally = grDevices::dev.off())
  if (!isTRUE(file.size(tmp) > 0) || !file.rename(tmp, path))
    stop("Cannot write the PDF. Check file permissions and close any open copy: ", path)
  message("Saved ", normalizePath(path, winslash = "/"))
}

save_plot(pdf_file, overwrite_outputs)
if (interactive()) draw_plot()
