# load packages
library(dplyr) # grammar for data manipulation
library(tidyr) # create tidy data
library(stringr) # manipulate strings
library(ggplot2) # make plots
library(vegan) # diversity analyses
library(ulrb) # for some utils
library(readxl) # read excel files
library(gridExtra) # arrange ggplot2 plots
library(rstatix) # statistics tests

# verify your directory
getwd()
# verify the files present
list.files("")

asv_file <- "feature_table.tsv"
# Some BIOM exports have an introductory line before the actual header
first_line <- readLines(asv_file, n = 1)
skip_lines <- as.integer(startsWith(first_line, "# Constructed from biom"))

# Import the tab-separated table and preserve sample names
asv_table <- read.delim(asv_file, skip = skip_lines, check.names = FALSE)

# Check the result
dim(asv_table)
head(names(asv_table))


# 1. check total reads per sample to decide rarefaction
# threshold
# Select the 25 sample columns after the ASV-ID column
sample_counts <- asv_table[, 2:26, drop = FALSE]

# Calculate total reads per sample, from lowest to highest
reads_per_sample <- sort(colSums(sample_counts))
print(reads_per_sample)

# Plot the totals
barplot(reads_per_sample, col = "steelblue", las = 2,
        ylab = "Total reads per sample", cex.names = 0.7)

# 2. Compare: 20 000, 25 000, and 30 000
abline(h = c(20000, 25000, 30000))

## 3. Select the sample columns and check their names
sample_counts <- asv_table[, 2:26, drop = FALSE]
print(names(sample_counts))  # These should be your 25 sample IDs

# 4. Keep the ASV IDs as labels and put samples in rows
stopifnot(all(vapply(sample_counts, is.numeric, logical(1))))
counts <- as.matrix(sample_counts)
rownames(counts) <- asv_table[[1]]
counts <- t(counts)

# 5. Check that the values are complete, non-negative whole counts
stopifnot(all(is.finite(counts)), all(counts >= 0),
          all(counts == floor(counts)))

# 6. Check which samples, if any, have fewer than 20,000 reads
depth <- 20000
totals <- rowSums(counts)
print(sort(totals))
if (any(totals < depth)) {
  stop("Below 20,000 reads: ",
       paste(names(totals)[totals < depth], collapse = ", "))
}

# 7. Rarefy and verify the result
set.seed(123)
ASV_rarefied <- vegan::rrarefy(counts, sample = depth)
table(rowSums(ASV_rarefied))

# 8. Verify result
rowSums(ASV_rarefied) %>%
  barplot(col = "steelblue", las = 2)

# 9. Turn ASV_rarefied to data.frame format
ASV_rarefied_df <- ASV_rarefied %>%
  t() %>% # switch rows to columns
  as.data.frame() # transform into data.frame

head(rownames(ASV_rarefied))
dim(ASV_rarefied)
head(rownames(ASV_rarefied))
table(rowSums(ASV_rarefied))

# 10. export
output_dir <- path.expand("")
stopifnot(dir.exists(output_dir))

rarefied_file <- file.path(output_dir, "ASV_rarefied_20000.rds")

# Confirm that each of the 25 samples has 20,000 reads
stopifnot(nrow(ASV_rarefied) == 25L, all(rowSums(ASV_rarefied) == 20000L))

# Save once and verify that the file contains the current matrix
if (!file.exists(rarefied_file)) {
  saveRDS(ASV_rarefied, rarefied_file)
}

if (!identical(readRDS(rarefied_file), ASV_rarefied)) {
  stop("The file already contains a different subsample. The existing file was preserved.")
}

message("Verified rarefied matrix: ", normalizePath(rarefied_file))