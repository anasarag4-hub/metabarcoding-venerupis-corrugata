#ALPHA

# 1. Load the matrix saved by 01_rarefaction.R
data_dir <- path.expand("")
asv_file <- file.path(data_dir, "ASV_rarefied_20000.rds")
ASV_rarefied <- readRDS(asv_file)


# 2. Calculate Chao1 richness and Shannon diversity for each sample
richness <- vegan::estimateR(ASV_rarefied)

# Create one row per sample
alpha_diversity <- data.frame(
  SampleID = rownames(ASV_rarefied),
  Chao1    = as.numeric(richness["S.chao1", ]),
  Shannon  = as.numeric(vegan::diversity(ASV_rarefied, index = "shannon"))
)

head(alpha_diversity)

# 3. Save alpha-diversity results in a separate output folder
output_dir <- file.path(dirname(data_dir), "Results", "Alpha_diversity")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_file <- file.path(output_dir, "alpha_diversity.csv")
write.csv(alpha_diversity, output_file, row.names = FALSE)

message("CSV saved to: ", normalizePath(output_file))




## Alpha diversity: Kruskal–Wallis and Dunn comparisons against CTL

# 1. Match each sample to its condition
conditions <- c("CTL", "HA", "DOI", "GBA26", "PA")
treatments <- conditions[-1]
indices <- c("Chao1", "Shannon")

stopifnot(all(c("SampleID", indices) %in% names(alpha_diversity)))

alpha <- alpha_diversity
# Remove only the final replicate digit: GBA261 becomes GBA26
alpha$Condition <- factor(
  sub("[1-6]$", "", alpha$SampleID),
  levels = conditions
)

# Verify the expected design: five samples per condition
print(table(alpha$Condition, useNA = "ifany"))
stopifnot(
  !anyDuplicated(alpha$SampleID),
  !anyNA(alpha$Condition),
  all(table(alpha$Condition) == 5),
  all(vapply(alpha[indices], is.numeric, logical(1))),
  all(is.finite(as.matrix(alpha[indices])))
)

# 2. Run one Kruskal–Wallis test per index
kw_results <- do.call(rbind, lapply(indices, function(index) {
  fit <- kruskal.test(alpha[[index]], alpha$Condition)
  
  data.frame(
    Index = index,
    N = nrow(alpha),
    H = unname(fit$statistic),
    df = unname(fit$parameter),
    p_value = fit$p.value
  )
}))

# 3. Run Dunn's comparisons using ranks pooled across all five groups
# Average ranks and their variance account for tied observations.
dunn_results <- do.call(rbind, lapply(indices, function(index) {
  ranks <- rank(alpha[[index]], ties.method = "average")
  mean_rank <- tapply(ranks, alpha$Condition, mean)
  n <- table(alpha$Condition)
  
  # A positive Z means the exposure group has a higher mean rank than CTL
  difference <- as.numeric(mean_rank[treatments] - mean_rank["CTL"])
  se <- sqrt(var(ranks) * (1 / as.numeric(n[treatments]) + 1 / as.numeric(n["CTL"])))
  z <- difference / se
  p_raw <- 2 * pnorm(-abs(z))
  
  data.frame(
    Index = index,
    Comparison = paste(treatments, "vs CTL"),
    N_CTL = as.integer(n["CTL"]),
    N_treatment = as.integer(n[treatments]),
    Mean_rank_difference = difference,
    Z = z,
    p_raw = p_raw,
    p_Holm = p.adjust(p_raw, method = "holm")
  )
}))

# Significance symbols use the Holm-adjusted p-values
dunn_results$Significance <- cut(
  dunn_results$p_Holm,
  breaks = c(-Inf, 0.0001, 0.001, 0.01, 0.05, Inf),
  labels = c("****", "***", "**", "*", "ns"),
  right = TRUE
)

# 4. Display and save the alpha-diversity statistical results
print(kw_results, row.names = FALSE, digits = 5)
print(dunn_results, row.names = FALSE, digits = 5)

write.csv(kw_results,
          file.path(output_dir, "Alpha_Kruskal_Wallis.csv"),
          row.names = FALSE)

write.csv(dunn_results,
          file.path(output_dir, "Alpha_Dunn_vs_CTL_Holm.csv"),
          row.names = FALSE)

message("Results saved in: ", normalizePath(output_dir))







##BETA
# 1. Set your custom muted colors
muted_colors <- c(
  CTL   = "#B5694B",
  HA    = "#AF5071",
  DOI   = "#6F8A38",
  GBA26 = "#45927C",
  PA    = "#527EB0"
)

# Beta-diversity output folder
beta_output_dir <- file.path(dirname(data_dir), "Results", "Beta_diversity")
dir.create(beta_output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Calculate Bray–Curtis dissimilarity between samples
bray_dist <- vegan::vegdist(ASV_rarefied, method = "bray")

# Run two-dimensional NMDS on those distances
set.seed(123)
nmds_result <- vegan::metaMDS(bray_dist, k = 2, trymax = 100)

# Inspect the fit and plot the samples
nmds_result$stress
plot(nmds_result, display = "sites", type = "t")

# 3. Extract the NMDS coordinates of the clam samples
nmds_df <- as.data.frame(scores(nmds_result, display = "sites"))
nmds_df$SampleID <- rownames(nmds_df)

print(nmds_df$SampleID)
# Assign treatments by removing the final replicate number (1–5)
nmds_df$Condition <- factor(sub("[1-6]$", "", nmds_df$SampleID))

# Check the assignments
print(nmds_df[, c("SampleID", "Condition")])
table(nmds_df$Condition)


# 4. Plot the NMDS
p_nmds <- ggplot(nmds_df, aes(NMDS1, NMDS2, colour = Condition)) +
  stat_ellipse(type = "t", level = 0.95, linewidth = 0.5,
               show.legend = FALSE) +
  geom_point(aes(shape = Condition, fill = Condition), size = 3.5) +
  scale_colour_manual(
    name = "Condition",
    values = muted_colors,
    aesthetics = c("colour", "fill")
  ) +
  scale_shape_manual(
    name = "Condition",
    values = c(CTL = 16, HA = 15, DOI = 17, GBA26 = 25, PA = 18)
  ) +
  coord_equal() +
  labs(
    subtitle = sprintf("Bray–Curtis NMDS | Stress = %.3f", nmds_result$stress),
    x = "NMDS1",
    y = "NMDS2",
    colour = "Condition",
    shape = "Condition"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(p_nmds)

nmds_file <- file.path(beta_output_dir, "NMDS_Bray_Curtis.png")

ggplot2::ggsave(
  filename = nmds_file,
  plot = p_nmds,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300,
  bg = "white"
)

message("NMDS plot saved to: ", normalizePath(nmds_file))



##Statistical analysis
#1. Match the treatment labels to the Bray–Curtis sample order
sample_ids <- attr(bray_dist, "Labels")

stopifnot(!anyDuplicated(nmds_df$SampleID))
idx <- match(sample_ids, nmds_df$SampleID)
stopifnot(!anyNA(idx))

groups <- nmds_df[idx, c("SampleID", "Condition")]
stopifnot(identical(as.character(groups$SampleID), sample_ids))
table(groups$Condition, useNA = "ifany")

##2. Run the two statistical tests
# PERMANOVA: overall treatment effect on bacterial community composition
set.seed(123)
permanova <- vegan::adonis2(
  bray_dist ~ Condition,
  data = groups,
  permutations = 999
)
print(permanova)

# Keep the Model, Residual and Total labels in a column named Term
permanova_table <- as.data.frame(permanova)
permanova_table <- data.frame(
  Term = rownames(permanova_table),
  permanova_table,
  row.names = NULL,
  check.names = FALSE
)



# Pairwise PERMANOVA: each exposure versus CTL
treatments <- c("HA", "DOI", "GBA26", "PA")
bray_matrix <- as.matrix(bray_dist)

# Align the treatment labels with the Bray–Curtis sample order
sample_ids <- rownames(bray_matrix)
stopifnot(!anyDuplicated(groups$SampleID))
idx <- match(sample_ids, groups$SampleID)
stopifnot(!anyNA(idx))

metadata <- groups[idx, c("SampleID", "Condition"), drop = FALSE]
stopifnot(!anyNA(metadata$Condition))
stopifnot(all(c("CTL", treatments) %in% metadata$Condition))

# Run one PERMANOVA for each treatment–control pair
set.seed(123)

results <- lapply(treatments, function(treatment) {
  
  # Keep only the control and the current treatment
  keep <- metadata$Condition %in% c("CTL", treatment)
  pair_groups <- metadata[keep, , drop = FALSE]
  pair_groups$Condition <- factor(pair_groups$Condition,
                                  levels = c("CTL", treatment))
  
  # Select those same samples on BOTH axes of the distance matrix
  pair_dist <- as.dist(bray_matrix[keep, keep, drop = FALSE])
  
  fit <- vegan::adonis2(pair_dist ~ Condition,
                        data = pair_groups,
                        permutations = 999)
  
  data.frame(
    Comparison  = paste(treatment, "vs CTL"),
    N_CTL       = sum(pair_groups$Condition == "CTL"),
    N_treatment = sum(pair_groups$Condition == treatment),
    df_model    = fit$Df[1],
    df_residual = fit$Df[2],
    pseudo_F    = fit$F[1],
    R2          = fit$R2[1],
    p_raw       = fit[["Pr(>F)"]][1]
  )
})

# Adjust the four raw p-values together
pairwise_results <- do.call(rbind, results)
pairwise_results$p_Holm <- p.adjust(pairwise_results$p_raw, method = "holm")

print(pairwise_results, row.names = FALSE, digits = 4)

# Add significance symbols based on Holm-adjusted p-values
pairwise_results$Significance <- cut(
  pairwise_results$p_Holm,
  breaks = c(-Inf, 0.0001, 0.001, 0.01, 0.05, Inf),
  labels = c("****", "***", "**", "*", "ns"),
  right = TRUE
)


# Homogeneity of multivariate dispersion: within-treatment variability
dispersion <- vegan::betadisper(
  bray_dist,
  group = groups$Condition,
  type = "median"
)
dispersion_anova <- anova(dispersion)
print(dispersion_anova)

# Keep the ANOVA row labels in a column named Term
dispersion_table <- data.frame(
  Term = rownames(dispersion_anova),
  as.data.frame(dispersion_anova),
  row.names = NULL,
  check.names = FALSE
)



# NMDS coordinates for Table S6A
write.csv(nmds_df,
          file.path(beta_output_dir, "NMDS_sample_coordinates.csv"),
          row.names = FALSE)

# Overall PERMANOVA for Table S6B
write.csv(permanova_table,
          file.path(beta_output_dir, "PERMANOVA_overall.csv"),
          row.names = FALSE, na = "")

# Pairwise PERMANOVA for Table S6C
write.csv(pairwise_results,
          file.path(beta_output_dir, "PERMANOVA_exposures_vs_CTL.csv"),
          row.names = FALSE)

# Multivariate dispersion test for Table S6D
write.csv(dispersion_table,
          file.path(beta_output_dir, "betadisper_ANOVA.csv"),
          row.names = FALSE, na = "")

message("Beta-diversity results saved in: ", normalizePath(beta_output_dir))
