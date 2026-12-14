# Microbiota of juvenile clams exposed to antifouling compounds

This repository organizes the R analyses of bacterial communities in juvenile *Venerupis corrugata* exposed to hypoxanthine arabinoside (HA), 2’-deoxyinosine (DOI), N-(2-aminoethyl)-3,4,5-trihydroxybenzamide hydrochloride (GBA26) and cyanobacterial cyclic peptides portoamides (PA), alongside a negative control (CTL). The microbiome dataset contains five samples per condition.

## Files and analysis order

Script names 01–04 below are proposed names for the final scripts. The included pathway script covers the statistical tables and plotting code to reproduce the figures.

| Script | Starting files | Analysis and manuscript output |
| --- | --- | --- |
| 00_sessionInfo.txt
| 01_rarefaction.R | Denoised ASV counts (feature_table.tsv) and sample metadata | Plot Chao1 and Shannon rarefaction curves (Fig. S1). Generate one count matrix rarefied to 20,000 reads per sample, in documented sample order, with seed 123. |
| 02_diversity.R | Rarefied matrix from 01 and metadata | Calculate Chao1 and Shannon (Figure 3A). Kruskal–Wallis for each index and four Dunn comparisons with Holm adjustment per index (Table S5). |
| 02_diversity.R | Same rarefied matrix and metadata | Bray–Curtis, two-dimensional NMDS (Figure 3B), overall and four pairwise PERMANOVAs (999 permutations, Holm across four contrasts), betadisper with spatial medians and ANOVA (Table S6). Record NMDS stress and seeds. |
| 03_taxonomy.R | Novogene group phylum and genus tables and full genus-by-sample relative abundance table | Group profiles for Figure 4A, 4B, and Tables S7–S8. Select top 30 genera across 25 samples for Figure 4C and Table S9. Rank tests use replicate data. BH adjustment across 30 Kruskal–Wallis tests and separately across 120 Dunn contrasts. |
| 04_pathways.R | PICRUSt2 sample-by-pathway export (pathways in rows), samples.csv | TMM normalization, edgeR quasi-likelihood comparisons against CTL and BH within each contrast. Selected comparisons form Table S10, and top10 significant predicted pathways (Figure 5). |

