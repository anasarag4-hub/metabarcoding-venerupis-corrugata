#Predicted pathways analysis


## Packages
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

BiocManager::install("edgeR", update = FALSE)

library(edgeR)
packageVersion("edgeR")

library(readxl)
library(dplyr)
library(edgeR)
library(ComplexHeatmap)
library(circlize)
library(ggplot2)



## File paths
data_dir <- ""
data_path <- file.path(data_dir, "picrust2.sample.pathways.absolute.xls")
meta_path <- "metadata.xlsx"   # must have columns: Sample, Group
outdir <- file.path(dirname(normalizePath(data_dir)), "Results", "pathways")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

message("Pathway results folder: ", normalizePath(outdir))

## 1) Import data 
# Use the data_dir already defined in your script
data_path <- file.path(data_dir, "picrust2.sample.pathways.absolute.xls")

if (!file.exists(data_path)) {
  stop("File not found: ", data_path)
}

raw <- tryCatch(
  as.data.frame(readxl::read_xls(data_path)),
  error = function(e) {
    read.delim(
      data_path,
      header = TRUE,
      sep = "\t",
      check.names = FALSE,
      comment.char = "",  # keep the "#pathway" header
      stringsAsFactors = FALSE
    )
  }
)

# Check the imported table
print(dim(raw))
print(names(raw))
print(head(raw[, 1:min(4, ncol(raw)), drop = FALSE]))

# First column = pathway ID, last column = description, middle = samples
pathway_ids  <- raw[[1]]
pathway_desc <- raw[[ncol(raw)]]

counts <- raw[, 2:(ncol(raw)-1), drop = FALSE]    # sample columns only
counts <- as.data.frame(counts)

# Ensure all sample columns are numeric
counts[] <- lapply(counts, function(x) as.numeric(as.character(x)))

rownames(counts) <- pathway_ids


##  2) Import metadata & align 
# Metadata must have: Sample (exactly matching column names in 'counts'), Group (CTL, HA, DOI, GBA26, PA)
meta <- readxl::read_excel(meta_path)

# Check & align sample order
missing_in_counts <- setdiff(meta$Sample, colnames(counts))
if (length(missing_in_counts) > 0) {
  stop(paste("These metadata samples are not in the counts table:", paste(missing_in_counts, collapse = ", ")))
}
counts <- counts[, meta$Sample, drop = FALSE]
group  <- factor(meta$Group)

##  3) edgeR setup 
# Replace NA/NaN/Inf with 0
counts[!is.finite(as.matrix(counts))] <- 0

# Remove any all-zero samples (rare, but safe)
keep_samples <- colSums(counts) > 0
counts <- counts[, keep_samples, drop = FALSE]
group  <- group[keep_samples]

# Remove pathways with zero counts across all kept samples
keep_rows <- rowSums(counts) > 0
counts <- counts[keep_rows, , drop = FALSE]
pathway_ids  <- pathway_ids[keep_rows]
pathway_desc <- pathway_desc[keep_rows]

# DGEList + normalization
y <- DGEList(counts = counts, group = group)
y <- calcNormFactors(y)

design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

y   <- estimateDisp(y, design)
fit <- glmQLFit(y, design)

##  4) Contrasts (treatments vs CTL) 
# Assumes groups include CTL, HA, DOI, GBA26, PA
# If some are missing, edgeR will error — that’s expected
contrasts <- makeContrasts(
  HA_vs_CTL    = HA - CTL,
  DOI_vs_CTL   = DOI - CTL,
  GBA26_vs_CTL = GBA26 - CTL,
  PA_vs_CTL    = PA - CTL,
  levels = design
)

##  5) Differential testing & export 
all_sig_list <- list()

for (cn in colnames(contrasts)) {
  qlf <- glmQLFTest(fit, contrast = contrasts[, cn])
  res <- topTags(qlf, n = Inf)$table
  res$Pathway_ID <- rownames(res)
  # bring back description aligned by Pathway_ID
  res$Description <- pathway_desc[match(res$Pathway_ID, pathway_ids)]
  res$Contrast <- cn

  # Save ALL results (with IDs & descriptions)
  write.csv(res,
            file = file.path(outdir, paste0("ALL_pathways_", cn, ".csv")),
            row.names = FALSE)

  # Significant: FDR<0.05 & |log2FC|>=1  (≈ 2-fold)
  sig <- res %>% filter(FDR < 0.05 & abs(logFC) >= 1)
  write.csv(sig,
            file = file.path(outdir, paste0("SIG_pathways_", cn, ".csv")),
            row.names = FALSE)

  all_sig_list[[cn]] <- sig
}

# Combined significant table (all contrasts together)
sig_combined <- dplyr::bind_rows(all_sig_list, .id = "Contrast_Source")
if (nrow(sig_combined) > 0) {
  write.csv(sig_combined,
            file = file.path(outdir, "SIG_pathways_ALL_contrasts.csv"),
            row.names = FALSE)
}

##  6) Heatmap of logFC (contrasts) 
# Build a matrix Pathway x Contrast with logFC for significant union

install.packages("circlize", repos = "https://cloud.r-project.org")
library(circlize)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

BiocManager::install("ComplexHeatmap", ask = FALSE, update = FALSE)
library(ComplexHeatmap)
packageVersion("ComplexHeatmap")

#
sig_paths_all <- unique(unlist(lapply(all_sig_list, function(x) x$Pathway_ID)))
if (length(sig_paths_all) > 0) {
  # Gather all results with logFC per contrast
  logFC_long <- lapply(names(all_sig_list), function(cn) {
    df <- read.csv(file.path(outdir, paste0("ALL_pathways_", cn, ".csv")), stringsAsFactors = FALSE)
    df[, c("Pathway_ID", "logFC", "Contrast")]
  })
  logFC_long <- dplyr::bind_rows(logFC_long)

  logFC_sig <- logFC_long[logFC_long$Pathway_ID %in% sig_paths_all, , drop = FALSE]

  # wide matrix
  # Avoid tidyr if you prefer: use base reshape
  logFC_mat <- reshape(
    logFC_sig,
    idvar   = "Pathway_ID",
    timevar = "Contrast",
    direction = "wide"
  )
  rownames(logFC_mat) <- logFC_mat$Pathway_ID
  logFC_mat$Pathway_ID <- NULL
  colnames(logFC_mat) <- sub("^logFC\\.", "", colnames(logFC_mat))

  logFC_mat <- as.matrix(logFC_mat)
  logFC_mat[!is.finite(logFC_mat)] <- NA
  # drop rows all NA and replace remaining NA with 0
  keep_rows <- rowSums(is.na(logFC_mat)) < ncol(logFC_mat)
  logFC_mat <- logFC_mat[keep_rows, , drop = FALSE]
  logFC_mat[is.na(logFC_mat)] <- 0

  # Optional: drop columns with all zeros (in case a contrast has no sig anywhere)
  if (ncol(logFC_mat) > 1) {
    keep_cols <- colSums(abs(logFC_mat)) > 0
    logFC_mat <- logFC_mat[, keep_cols, drop = FALSE]
  }

  # Color thresholds around -2..2
  col_fun_fc <- circlize::colorRamp2(
    c(-2, -1.5, -1, 0, 1, 1.5, 2),
    c("darkblue", "blue", "lightblue", "white", "orange", "red", "darkred")
  )

  png(file.path(outdir, "Heatmap_logFC_sig_pathways.png"), width = 1600, height = 2200, res = 200)
  ComplexHeatmap::Heatmap(
    logFC_mat,
    name = "log2FC",
    col = col_fun_fc,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_gp = grid::gpar(fontsize = 6),       # smaller row labels
  column_names_gp = grid::gpar(fontsize = 8),    # smaller column labels
    column_title = "Differential MetaCyc Pathways (log2FC vs CTL)",
    row_title = "Pathway ID"
  )
  dev.off()
}

##  7) Abundance heatmap (mean per group) for sig pathways 
## 7. Heatmap of mean predicted pathway abundance per group

if (length(sig_paths_all) > 0) {
  
  # Calculate normalized logCPM for each pathway in each sample
  logCPM <- edgeR::cpm(y, log = TRUE, prior.count = 1)
  
  # Average the sample-level logCPM values within each group
  mean_by_group <- sapply(levels(group), function(g) {
    rowMeans(logCPM[, group == g, drop = FALSE])
  })
  
  # Keep pathways that met the thresholds in at least one contrast
  mean_sig <- mean_by_group[
    rownames(mean_by_group) %in% sig_paths_all, , drop = FALSE
  ]
  
  stopifnot(nrow(mean_sig) > 0, all(is.finite(mean_sig)))
  
  # Use the same colour scale as the original figure
  col_fun_ab <- circlize::colorRamp2(
    c(min(mean_sig), 0, max(mean_sig)),
    c("blue", "white", "red")
  )
  
  # Create the heatmap object
  ht_abundance <- ComplexHeatmap::Heatmap(
    mean_sig,
    name = "logCPM (mean)",
    col = col_fun_ab,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_gp = grid::gpar(fontsize = 5),
    column_names_gp = grid::gpar(fontsize = 8),
    column_title = "Mean abundance per group (significant pathways)",
    row_title = "Pathway ID"
  )
  
  # Open the PDF, draw the heatmap onto a page, then close the file
  output_pdf <- file.path(outdir, "Heatmap_abundance_sig_pathways_meanByGroup.pdf")
  grDevices::pdf(output_pdf, width = 7.5, height = 7.5)
  tryCatch(
    ComplexHeatmap::draw(ht_abundance),
    finally = grDevices::dev.off()
  )
  
  cat("Heatmap saved to:", normalizePath(output_pdf), "\n")
} else {
  message("No pathways met the selection thresholds.")
}

##  8) Barplots: top pathways per contrast 
install.packages("ggtext", repos = "https://cloud.r-project.org")
library(ggtext)


for (cn in names(all_sig_list)) {
  sig <- all_sig_list[[cn]]
  if (nrow(sig) == 0) next
  
  # Select the 10 qualifying pathways with the lowest FDR
  top10 <- head(sig[order(sig$FDR), ], 10)
  
  # Build each axis label: pathway ID, then a smaller description underneath
  labels <- vapply(seq_len(nrow(top10)), function(i) {
    id <- htmltools::htmlEscape(top10$Pathway_ID[i])
    desc <- top10$Description[i]
    
    if (is.na(desc) || !nzchar(trimws(desc))) return(id)
    
    lines <- strwrap(trimws(desc), width = 40)
    desc_html <- paste(htmltools::htmlEscape(lines), collapse = "<br>")
    
    paste0(
      id, "<br>",
      "<span style='font-size:10pt; color:#555555;'>",
      desc_html, "</span>"
    )
  }, character(1))
  
  names(labels) <- top10$Pathway_ID
  
  p <- ggplot(
    top10,
    aes(x = reorder(Pathway_ID, logFC), y = logFC, fill = logFC > 0)
  ) +
    geom_col() +
    scale_x_discrete(labels = labels) +
    coord_flip() +
    scale_fill_manual(
      name = NULL,
      values = c("TRUE" = "darkred", "FALSE" = "darkblue"),
      labels = c("TRUE" = "Up (vs CTL)", "FALSE" = "Down (vs CTL)")
    ) +
    labs(
      title = paste("Top significant pathways:", cn),
      x = "Pathway",
      y = expression(log[2]~"fold change")
    ) +
    theme_bw() +
    theme(
      axis.text.y  = ggtext::element_markdown(size = 12, hjust = 1),
      axis.text.x  = element_text(size = 12),
      axis.title   = element_text(size = 15),
      legend.text  = element_text(size = 12),
      legend.position = "bottom"
    )
  
  ggsave(
    file.path(outdir, paste0("Barplot_top10_", cn, ".pdf")),
    plot = p, width = 6, height = 6, units = "in"
  )
}

##  9) Also export a tidy table with IDs & Descriptions 
# All results combined (with IDs & descriptions), one CSV
all_combined <- do.call(rbind, lapply(colnames(contrasts), function(cn) {
  df <- read.csv(file.path(outdir, paste0("ALL_pathways_", cn, ".csv")), stringsAsFactors = FALSE)
  df$Contrast <- cn
  df
}))
write.csv(all_combined, file.path(outdir, "ALL_pathways_ALL_contrasts.csv"), row.names = FALSE)



session_file <- file.path(outdir, "sessionInfo.txt")
writeLines(capture.output(sessionInfo()), session_file)

message("Session information saved to: ", normalizePath(session_file))

