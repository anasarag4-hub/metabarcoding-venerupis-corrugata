#TOP 10 PHYLA (groups)

# 1. Locate the Novogene phylum-level table
data_dir <- ""
taxonomy_output_dir <- file.path(dirname(data_dir), "Results", "Taxonomy")
dir.create(taxonomy_output_dir, recursive = TRUE, showWarnings = FALSE)

input_file <- file.path(data_dir, "featureTable.group.p.relative.xls")
if (!file.exists(input_file)) stop("File not found: ", input_file)

# 2. Read the file, including tab-separated exports labelled .xls
file_format <- readxl::format_from_signature(input_file)

phylum_table <- if (identical(file_format, "xls")) {
  as.data.frame(readxl::read_xls(input_file))
} else if (identical(file_format, "xlsx")) {
  as.data.frame(readxl::read_xlsx(input_file))
} else {
  read.delim(
    input_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    comment.char = ""
  )
}

# 3. Extract the phylum names and the five group columns
names(phylum_table) <- trimws(names(phylum_table))
groups <- c("CTL", "HA", "DOI", "GBA26", "PA")
missing_groups <- setdiff(groups, names(phylum_table))

if (length(missing_groups) > 0) {
  stop("Missing group columns: ", paste(missing_groups, collapse = ", "),
       "\nAvailable columns: ", paste(names(phylum_table), collapse = ", "))
}

phylum <- trimws(as.character(phylum_table[[1]]))
group_data <- phylum_table[, groups, drop = FALSE]

if (!all(vapply(group_data, is.numeric, logical(1)))) {
  stop("Some group columns contain non-numeric values.")
}

# Remove any summary total so its abundance is not counted twice
is_total <- tolower(phylum) %in% c("total", "grand total")
phylum <- phylum[!is_total]
abundance <- as.matrix(group_data[!is_total, , drop = FALSE])

if (any(!is.finite(abundance)) || any(abundance < 0 | abundance > 1)) {
  stop("Expected complete relative abundances on the 0–1 scale.")
}

# 4. Select the top 10 named phyla by mean abundance across the five groups
mean_abundance <- rowMeans(abundance)

# These categories contribute to Others
exclude <- c(
  "other", "others", "unassigned", "unclassified",
  "unknown", "unidentified", "uncultured", "p__"
)

eligible <- which(
  !is.na(phylum) & nzchar(phylum) &
    !(tolower(phylum) %in% exclude) & mean_abundance > 0
)

if (length(eligible) < 10) stop("Fewer than 10 eligible phyla were found.")
if (anyDuplicated(phylum[eligible])) {
  stop("Duplicate phylum labels found. Check the input table before ranking.")
}

# Rank by mean abundance; break ties alphabetically
ranked_rows <- eligible[order(-mean_abundance[eligible], phylum[eligible])]

# Restore the selected phyla to their original order in the Novogene file
top_rows <- sort(head(ranked_rows, 10))

# 5. Put groups in rows and phyla in columns
top_matrix <- t(abundance[top_rows, , drop = FALSE])
colnames(top_matrix) <- phylum[top_rows]

# Sum all remaining rows separately for each group
others <- colSums(abundance[-top_rows, , drop = FALSE])

top10_phyla <- data.frame(
  Group = groups,
  top_matrix,
  Others = unname(others),
  row.names = NULL,
  check.names = FALSE
)

# Verify that the 10 phyla plus Others preserve each group's original total
stopifnot(
  all(abs(rowSums(top10_phyla[, -1, drop = FALSE]) -
            colSums(abundance)) < 1e-10)
)

# 6. Save and preview the top 10 phyla table
output_file <- file.path(taxonomy_output_dir, "Top10_phyla_groups_in_rows.xlsx")
writexl::write_xlsx(top10_phyla, output_file)

print(top10_phyla, row.names = FALSE)
message("Excel file saved to: ", normalizePath(output_file))





# TOP 30 GENERA (groups)

# 1. Locate the Novogene genus-level group table
input_file <- file.path(data_dir, "featureTable.group.g.relative.xls")
if (!file.exists(input_file)) stop("File not found: ", input_file)

# 2. Read the file, including tab-separated exports labelled .xls
file_format <- readxl::format_from_signature(input_file)

genus_table <- if (identical(file_format, "xls")) {
  as.data.frame(readxl::read_xls(input_file))
} else if (identical(file_format, "xlsx")) {
  as.data.frame(readxl::read_xlsx(input_file))
} else {
  read.delim(
    input_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    comment.char = ""
  )
}

# 3. Extract the genus names and the five group columns
names(genus_table) <- trimws(names(genus_table))
groups <- c("CTL", "HA", "DOI", "GBA26", "PA")
missing_groups <- setdiff(groups, names(genus_table))

if (length(missing_groups) > 0) {
  stop("Missing group columns: ", paste(missing_groups, collapse = ", "),
       "\nAvailable columns: ", paste(names(genus_table), collapse = ", "))
}

genus <- trimws(as.character(genus_table[[1]]))
group_data <- genus_table[, groups, drop = FALSE]

if (!all(vapply(group_data, is.numeric, logical(1)))) {
  stop("Some group columns contain non-numeric values.")
}

# Remove summary totals before calculating abundances
is_total <- tolower(genus) %in% c("total", "grand total")
genus <- genus[!is_total]
abundance <- as.matrix(group_data[!is_total, , drop = FALSE])

if (any(!is.finite(abundance)) || any(abundance < 0 | abundance > 1)) {
  stop("Expected complete relative abundances on the 0–1 scale.")
}

# 4. Select the top 30 named genus-level taxa across the five groups
mean_abundance <- rowMeans(abundance)

# These categories are retained in Others
exclude <- c(
  "other", "others", "unassigned", "unclassified",
  "unknown", "unidentified", "uncultured", "g__"
)

eligible <- which(
  !is.na(genus) & nzchar(genus) &
    !(tolower(genus) %in% exclude) & mean_abundance > 0
)

if (length(eligible) < 30) stop("Fewer than 30 eligible genera were found.")
if (anyDuplicated(genus[eligible])) {
  stop("Duplicate genus labels found. Check the input table before ranking.")
}

# Select by mean abundance, breaking ties alphabetically
ranked_rows <- eligible[order(-mean_abundance[eligible], genus[eligible])]

# Display the selected genera in their original Novogene order
top_rows <- sort(head(ranked_rows, 30))

# 5. Put groups in rows and genera in columns
top_matrix <- t(abundance[top_rows, , drop = FALSE])
colnames(top_matrix) <- genus[top_rows]

# Sum all remaining abundance separately for each group
others <- colSums(abundance[-top_rows, , drop = FALSE])

top30_genera <- data.frame(
  Group = groups,
  top_matrix,
  Others = unname(others),
  row.names = NULL,
  check.names = FALSE
)

# Verify that the 30 genera plus Others preserve each group's original total
stopifnot(
  all(abs(rowSums(top30_genera[, -1, drop = FALSE]) -
            colSums(abundance)) < 1e-10)
)

# 6. Save the workbook in Results/Taxonomy
output_file <- file.path(taxonomy_output_dir, "Top30_genera_groups_in_rows.xlsx")
writexl::write_xlsx(top30_genera, output_file)

# Preview the first five columns and display the saved file path
print(top30_genera[, 1:5], row.names = FALSE)
message("Excel file saved to: ", normalizePath(output_file))





#TOP 30 genera (samples)
# Top 30 genera: selection and treatment-versus-control comparisons

install.packages("writexl", repos = "https://cloud.r-project.org")
writexl::write_xlsx(top30, output_file)
normalizePath(output_file, mustWork = TRUE)

# Define the input and output directories
data_dir <- path.expand("")

taxonomy_output_dir <- file.path(dirname(data_dir), "Results", "Taxonomy")
dir.create(taxonomy_output_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load the full Novogene genus-level relative-abundance table
input_file <- file.path(data_dir, "featureTable.sample.g.relative.xls")
if (!file.exists(input_file)) stop("File not found: ", input_file)


# Identify the format from the file contents
format <- readxl::format_from_signature(input_file)

if (identical(format, "xls")) {
  genus_table <- as.data.frame(readxl::read_xls(input_file))
} else if (identical(format, "xlsx")) {
  genus_table <- as.data.frame(readxl::read_xlsx(input_file))
} else {
  genus_table <- read.delim(
    input_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    comment.char = ""
  )
}

# Preview the first three taxa and the first few sample columns
print(genus_table[1:3, 1:min(6, ncol(genus_table)), drop = FALSE])

# 2. Select the same 25 samples used in your diversity analyses
sample_ids <- c(
  paste0("CTL", 1:5),
  paste0("HA", c(1, 2, 4, 5, 6)),
  paste0("DOI", 1:5),
  paste0("GBA26", c(1, 2, 3, 4, 6)),
  paste0("PA", 1:5)
)

names(genus_table) <- trimws(names(genus_table))
missing_ids <- setdiff(sample_ids, names(genus_table))

if (length(missing_ids) > 0) {
  stop("Sample columns missing: ", paste(missing_ids, collapse = ", "))
}

# 3. Read genus names and relative abundances on the original 0–1 scale
genus <- trimws(as.character(genus_table[[1]]))
abundance <- genus_table[, sample_ids, drop = FALSE]

if (!all(vapply(abundance, is.numeric, logical(1)))) {
  stop("Some sample columns contain non-numeric values.")
}

abundance <- as.matrix(abundance)

if (any(!is.finite(abundance)) || any(abundance < 0 | abundance > 1)) {
  stop("Expected relative abundances between 0 and 1 in every sample column.")
}

# 4. Select eligible genus-level taxa
exclude <- c(
  "other", "others", "total", "unassigned", "unclassified",
  "unknown", "unidentified", "uncultured", "g__"
)

keep <- !is.na(genus) & nzchar(genus) &
  !(tolower(genus) %in% exclude) & rowSums(abundance) > 0

genus <- genus[keep]
abundance <- abundance[keep, , drop = FALSE]

if (anyDuplicated(genus)) stop("Duplicate genus labels found. Check the input table.")
if (length(genus) < 30) stop("Fewer than 30 eligible genus-level taxa found.")

# 5. Select the top 30 by mean relative abundance across the 25 samples
mean_abundance <- rowMeans(abundance)
ranked_rows <- order(-mean_abundance, genus)
top30_ranked <- head(ranked_rows, 30)

# Display the selected genera in their original input-file order
top30_rows <- sort(top30_ranked)

top30 <- data.frame(
  Rank = match(top30_rows, top30_ranked),
  Genus = genus[top30_rows],
  Mean_relative_abundance = mean_abundance[top30_rows],
  abundance[top30_rows, , drop = FALSE],
  row.names = NULL,
  check.names = FALSE
)

# Add an "Others" row using the original, unfiltered Novogene table
all_labels <- trimws(as.character(genus_table[[1]]))
all_abundance <- as.matrix(genus_table[, sample_ids, drop = FALSE])

# Include all rows outside the selected top 30, including unassigned taxa.
# Exclude any summary total to avoid counting the same reads twice.
is_total <- tolower(all_labels) %in% c("total", "grand total")
is_other <- !is_total & !(all_labels %in% top30$Genus)

others_per_sample <- colSums(all_abundance[is_other, , drop = FALSE])

# Append Others after the 30 genera, leaving its rank blank
others_row <- data.frame(
  Rank = NA_integer_,
  Genus = "Others",
  Mean_relative_abundance = mean(others_per_sample),
  as.list(others_per_sample),
  row.names = NULL,
  check.names = FALSE
)

top30 <- rbind(top30, others_row)

# Verify that the 30 genera plus Others reproduce each original sample total
original_totals <- colSums(all_abundance[!is_total, , drop = FALSE])
export_totals <- colSums(top30[, sample_ids, drop = FALSE])
stopifnot(all(abs(export_totals - original_totals) < 1e-10))

# 6. Export relative abundances in two clearly labelled layouts

# Transpose only the 25 sample columns.
# Rank and Mean_relative_abundance are summaries, not samples.
sample_matrix <- t(as.matrix(top30[, sample_ids, drop = FALSE]))
colnames(sample_matrix) <- top30$Genus

samples_in_rows <- data.frame(
  SampleID = rownames(sample_matrix),
  Condition = sub("[1-6]$", "", rownames(sample_matrix)),
  sample_matrix,
  row.names = NULL,
  check.names = FALSE
)

output_file <- file.path(
  taxonomy_output_dir,
  "Top30_genera_input_order_proportions.xlsx"
)

writexl::write_xlsx(
  list(
    "Taxa in rows" = top30,
    "Samples in rows" = samples_in_rows
  ),
  path = output_file
)

message("Abundance workbook saved to: ", normalizePath(output_file))


# 7. Select the 30 named genera and the 25 individual samples
taxa <- top30[top30$Genus != "Others", , drop = FALSE]
exposures <- c("HA", "DOI", "GBA26", "PA")

stopifnot(
  nrow(taxa) == 30,
  !anyDuplicated(taxa$Genus),
  length(sample_ids) == 25,
  !anyDuplicated(sample_ids),
  all(sample_ids %in% names(taxa))
)

# Remove only the final replicate digit: GBA261 becomes GBA26
condition <- factor(
  sub("[1-6]$", "", sample_ids),
  levels = c("CTL", exposures)
)

stopifnot(!anyNA(condition), all(table(condition) == 5))

abundance_matrix <- as.matrix(taxa[, sample_ids, drop = FALSE])
stopifnot(
  is.numeric(abundance_matrix),
  all(is.finite(abundance_matrix)),
  all(abundance_matrix >= 0 & abundance_matrix <= 1)
)

# 8. Run the tests separately for each genus
kw_rows <- vector("list", nrow(taxa))
dunn_rows <- vector("list", nrow(taxa))

for (i in seq_len(nrow(taxa))) {
  genus_name <- taxa$Genus[i]
  y <- abundance_matrix[i, ]
  
  # Dunn's test uses ranks pooled across all five groups.
  # Average ranks account for ties, including repeated zeros.
  ranks <- rank(y, ties.method = "average")
  rank_variance <- var(ranks)
  testable <- rank_variance > 0
  
  # Overall Kruskal–Wallis test
  kw_H <- kw_p <- NA_real_
  
  if (testable) {
    kw <- kruskal.test(y, condition)
    kw_H <- unname(kw$statistic)
    kw_p <- kw$p.value
  }
  
  kw_rows[[i]] <- data.frame(
    Genus = genus_name,
    N = length(y),
    H = kw_H,
    df = nlevels(condition) - 1L,
    p_raw = kw_p
  )
  
  # Four planned Dunn comparisons against CTL
  ctl <- condition == "CTL"
  ctl_mean <- mean(y[ctl])
  
  comparisons <- lapply(exposures, function(exposure) {
    treated <- condition == exposure
    exposure_mean <- mean(y[treated])
    
    z <- p_raw <- NA_real_
    
    if (testable) {
      se <- sqrt(rank_variance * (1 / sum(treated) + 1 / sum(ctl)))
      z <- (mean(ranks[treated]) - mean(ranks[ctl])) / se
      p_raw <- 2 * pnorm(-abs(z))
    }
    
    data.frame(
      Genus = genus_name,
      Exposure = exposure,
      Mean_CTL = ctl_mean,
      Mean_exposure = exposure_mean,
      Fold_change = if (ctl_mean > 0) exposure_mean / ctl_mean else NA_real_,
      Dunn_Z = z,
      p_raw = p_raw
    )
  })
  
  dunn_rows[[i]] <- do.call(rbind, comparisons)
}

kw_results <- do.call(rbind, kw_rows)
dunn_results <- do.call(rbind, dunn_rows)

# 9. Adjust for multiple testing
# Overall tests: one family of 30 genus-level Kruskal–Wallis tests
kw_results$p_BH <- p.adjust(
  kw_results$p_raw, method = "BH", n = nrow(kw_results)
)

# Treatment comparisons: one family of 120 planned Dunn comparisons
stopifnot(nrow(dunn_results) == 120)

dunn_results$p_BH <- p.adjust(
  dunn_results$p_raw, method = "BH", n = nrow(dunn_results)
)

dunn_results$Meets_threshold <- ifelse(
  is.na(dunn_results$p_BH), "Not testable",
  ifelse(dunn_results$p_BH <= 0.05, "Yes", "No")
)

# 10. Prepare the supplementary table
# The two abundance columns remain on the 0–1 scale.
supplement <- dunn_results[, c(
  "Genus", "Exposure", "Mean_CTL", "Mean_exposure",
  "Fold_change", "Dunn_Z", "p_raw", "p_BH", "Meets_threshold"
)]

names(supplement) <- c(
  "Genus-level taxon",
  "Exposure",
  "Mean relative abundance in CTL (0–1)",
  "Mean relative abundance in exposure (0–1)",
  "Fold change (exposure/CTL)",
  "Dunn Z (exposure vs CTL)",
  "Raw p",
  "BH-adjusted p",
  "Meets threshold"
)

# 11. Save the statistical results in Results/Taxonomy
stats_file <- file.path(
  taxonomy_output_dir,
  "Top30_genera_Kruskal_Wallis_Dunn_vs_CTL.xlsx"
)

writexl::write_xlsx(
  list(
    "Kruskal-Wallis" = kw_results,
    "Dunn vs CTL" = supplement
  ),
  path = stats_file
)

print(table(dunn_results$Meets_threshold))
message("Statistics workbook saved to: ", normalizePath(stats_file))