library(readxl)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(MSstatsTMT)
set.seed(10)  ## MUST SET A SEED FOR REPRODUCIBILITY

output_dir <- "../analysis_git/Notebook_Sharu/02_Proteomics/Outputs"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Read input files
psm <- read_tsv("../Human_data/totalonly_multiconsensus__PSMs.txt")
traits <- read_xlsx("../Human_data/sampletraits.xlsx", skip = 2)  #skipped first 2 lines of the file, the lines were empty


# Clean traits (keep only valid sample rows)
traits <- traits %>%
  transmute(
    ID = as.character(ID),
    Batch = as.integer(Batch),
    Channel = toupper(trimws(gsub("^ABUNDANCE:\\s*", "", as.character(Channel)))),  ## clean channel names, remove abundance and any whitespace
    Diagnosis = as.character(Diagnosis)
  ) %>%
  filter(!is.na(Batch), !is.na(Channel), !is.na(Diagnosis)) %>%
  mutate(Diagnosis = if_else(ID == "GIS", "Norm", Diagnosis))

table(traits$Batch)
table(traits$Diagnosis)

# Build Run and Batch from PSM
psm <- psm %>%
  mutate(
    Run = basename(`Spectrum File`),  # take only filename
    RunID = tolower(tools::file_path_sans_ext(Run)),  # remove ext, make lowercase
    Batch = as.integer(sub("^b([0-9]+)_.*", "\\1", RunID)) # extract digits
  )

if (any(is.na(psm$Batch))) {
  stop("Failed to parse Batch from some Spectrum File run names.")
}

# PSM channel labels
abund_cols <- names(psm)[grepl("^Abundance: ", names(psm))]
psm_channels <- toupper(trimws(sub("^Abundance:\\s*", "", abund_cols)))

# Keep only traits channels that exist in PSM
traits <- traits %>%
  mutate(Channel = toupper(sub("^ABUNDANCE:\\s*", "", Channel))) %>%
  filter(Channel %in% psm_channels)
rm(abund_cols)
invisible(gc())

# Annotation table for MSstatsTMT
annotation <- psm %>%
  distinct(Run, Batch) %>%
  inner_join(traits, by = "Batch", relationship = "many-to-many") %>%
  transmute(
    Run = Run,
    Channel = as.character(Channel),
    Condition = Diagnosis,    ## conditions to compare
    BioReplicate = ID,
    Mixture = Batch,
    TechRepMixture = 1,
    Fraction = 1
  ) %>%
  distinct()

# Basic checks
setdiff(
  c("Run", "Channel", "Condition", "BioReplicate", "Mixture", "TechRepMixture", "Fraction"),
  names(annotation)
)
setdiff(psm_channels, unique(annotation$Channel))
setdiff(unique(annotation$Channel), psm_channels)

dup_keys <- annotation %>% count(Run, Channel) %>% filter(n > 1)
dup_keys
if (nrow(dup_keys) > 0) {
  stop("Duplicate Run + Channel rows found in annotation.")
}

# Every Run + Channel must map to non-NA metadata before MSstatsTMT
expected_keys <- expand.grid(
  Run = sort(unique(psm$Run)),
  Channel = sort(unique(psm_channels)),
  stringsAsFactors = FALSE
)
preflight <- expected_keys %>%
  left_join(annotation, by = c("Run", "Channel"))

missing_keys <- preflight %>%
  filter(is.na(Condition) | is.na(BioReplicate) | is.na(Mixture) | is.na(TechRepMixture)) %>%
  select(Run, Channel, Condition, BioReplicate, Mixture, TechRepMixture)

extra_keys <- anti_join(annotation %>% distinct(Run, Channel), expected_keys, by = c("Run", "Channel"))

if (nrow(missing_keys) > 0 || nrow(extra_keys) > 0) {
  cat("Missing/incomplete Run+Channel keys in annotation (first 20):\n")
  print(head(missing_keys, 20))
  cat("Unexpected extra Run+Channel keys in annotation (first 20):\n")
  print(head(extra_keys, 20))
  stop("Annotation is not aligned with PSM Run+Channel keys.")
}
rm(expected_keys, preflight, missing_keys, extra_keys, dup_keys)
invisible(gc())

# Convert to MSstatsTMT format
msstats_input <- PDtoMSstatsTMTFormat(
  input = psm,
  annotation = annotation,
  protein_id_column = "Protein Accessions",
  peptide_id_column = "Sequence",
  charge_column = "Charge",
  run_column = "Run",
  intensity_columns_regexp = "Abundance"
)

# Validate MSstats input metadata before protein summarization
msi_df <- as.data.frame(msstats_input)
msi_na <- colSums(is.na(msi_df[, c("Condition", "BioReplicate", "Mixture", "TechRepMixture")]))
print(msi_na)
if (any(msi_na > 0)) {
  stop("PDtoMSstatsTMTFormat returned NA metadata. Fix annotation mapping before proteinSummarization.")
}
rm(msi_df, msi_na)
invisible(gc())

# Summarize to protein level
summ <- proteinSummarization(msstats_input)
rm(msstats_input, psm, annotation, traits)
invisible(gc())

colSums(is.na(summ$ProteinLevelData[, c("Condition", "BioReplicate", "Mixture", "TechRepMixture")]))
head(summ$ProteinLevelData)



## Comparisons

# AD vs AsymAD, AD vs control, AsymAD vs control
conds <- sort(unique(summ$ProteinLevelData$Condition))
print(conds)

if (!all(c("AD", "AsymAD", "control") %in% conds)) {
  stop("AD, AsymAD, and control are required for these contrasts but were not all found.")
}

contrast <- matrix(0, nrow = 3, ncol = length(conds))
colnames(contrast) <- conds
rownames(contrast) <- c("AD_vs_AsymAD", "AD_vs_control", "AsymAD_vs_control")
contrast[1, "AD"] <- 1
contrast[1, "AsymAD"] <- -1
contrast[2, "AD"] <- 1
contrast[2, "control"] <- -1
contrast[3, "AsymAD"] <- 1
contrast[3, "control"] <- -1

## Run group comparison model 
# (different versions of MSstatsTMT use either input or data argument)
gc_args <- names(formals(groupComparisonTMT))
if ("input" %in% gc_args) {
  res <- groupComparisonTMT(
    input = summ,
    contrast.matrix = contrast
  )
} else {
  res <- groupComparisonTMT(
    data = summ,
    contrast.matrix = contrast
  )
}
rm(gc_args, contrast, conds)
invisible(gc())


# Final QC checks
table(res$ComparisonResult$issue, useNA = "ifany")
summary(res$ComparisonResult$adj.pvalue)
sum(res$ComparisonResult$adj.pvalue < 0.05, na.rm = TRUE)


## Visualization
plot_df <- as.data.frame(res$ComparisonResult) %>%
  mutate(
    significant = adj.pvalue < 0.05,
    neg_log10_adj_p = -log10(pmax(adj.pvalue, 1e-300))
  )

# Export result subsets
sig_df <- plot_df %>% filter(adj.pvalue < 0.05)
up_df <- sig_df %>% filter(log2FC > 0)
down_df <- sig_df %>% filter(log2FC < 0)

write.csv(plot_df, file.path(output_dir, "02_proteome_all_results.csv"), row.names = FALSE)
write.csv(sig_df, file.path(output_dir, "02_proteome_significant_fdr0.05.csv"), row.names = FALSE)
write.csv(up_df, file.path(output_dir, "02_proteome_up_fdr0.05.csv"), row.names = FALSE)
write.csv(down_df, file.path(output_dir, "02_proteome_down_fdr0.05.csv"), row.names = FALSE)

# Volcano plots
labels_to_plot <- c("AD_vs_AsymAD", "AD_vs_control", "AsymAD_vs_control")
for (lbl in labels_to_plot) {
  df_lbl <- plot_df %>% filter(Label == lbl)
  if (nrow(df_lbl) == 0) next

  volcano_plot <- ggplot(df_lbl, aes(x = log2FC, y = neg_log10_adj_p, color = significant)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(
      title = paste("Volcano Plot:", lbl),
      x = "log2 Fold Change",
      y = "-log10(adj p-value)",
      color = "FDR < 0.05"
    ) +
    theme_minimal()
  ggsave(file.path(output_dir, paste0("02_proteome_volcano_", lbl, ".png")), volcano_plot, width = 8, height = 6, dpi = 300)
}
rm(labels_to_plot, df_lbl, volcano_plot)
invisible(gc())

# Adjusted p-value distribution
pval_hist <- ggplot(plot_df, aes(x = adj.pvalue)) +
  geom_histogram(bins = 50, fill = "steelblue", color = "white") +
  labs(title = "Adjusted p-value Distribution", x = "Adjusted p-value", y = "Count") +
  theme_minimal()
ggsave(file.path(output_dir, "02_proteome_adjP_histogram.png"), pval_hist, width = 8, height = 6, dpi = 300)

# Top significant proteins by absolute effect
top_n <- min(20, nrow(sig_df))
if (top_n > 0) {
  top_df <- sig_df %>%
    arrange(desc(abs(log2FC))) %>%
    slice_head(n = top_n) %>%
    mutate(
      ProteinLabel = if ("Label" %in% names(.)) {
        paste0(Protein, " | ", Label)
      } else {
        as.character(Protein)
      },
      ProteinLabel = factor(ProteinLabel, levels = rev(unique(ProteinLabel)))
    )

  top_plot <- ggplot(top_df, aes(x = ProteinLabel, y = log2FC, fill = log2FC > 0)) +
    geom_col() +
    coord_flip() +
    scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "royalblue")) +
    labs(
      title = "Top Differential Proteins (|log2FC|, FDR < 0.05)",
      x = "Protein | Contrast",
      y = "log2FC"
    ) +
    theme_minimal() +
    theme(legend.position = "none")
  ggsave(file.path(output_dir, "02_proteome_top20_log2FC.png"), top_plot, width = 8, height = 7, dpi = 300)
}
rm(top_n)
if (exists("top_df")) rm(top_df)
if (exists("top_plot")) rm(top_plot)
invisible(gc())


# PCA on protein abundances (sample-level)
protein_long <- as.data.frame(summ$ProteinLevelData) %>%
  select(Protein, BioReplicate, Condition, Abundance) %>%
  group_by(Protein, BioReplicate, Condition) %>%
  summarise(Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop")

protein_wide <- protein_long %>%
  pivot_wider(names_from = Protein, values_from = Abundance)

meta <- protein_wide %>% select(BioReplicate, Condition)
x <- protein_wide %>% select(-BioReplicate, -Condition)
x <- as.data.frame(x)

# Keep proteins with at least 80% observed values, then median-impute remaining NA.
keep_cols <- colMeans(!is.na(x)) >= 0.8
x <- x[, keep_cols, drop = FALSE]
for (j in seq_len(ncol(x))) {
  med <- median(x[[j]], na.rm = TRUE)
  x[[j]][is.na(x[[j]])] <- med
}

if (ncol(x) >= 2 && nrow(x) >= 3) {
  pca <- prcomp(x, center = TRUE, scale. = TRUE)
  pca_df <- data.frame(
    BioReplicate = meta$BioReplicate,
    Condition = meta$Condition,
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2]
  )

  pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition, label = BioReplicate)) +
    geom_point(size = 2.5, alpha = 0.9) +
    labs(title = "PCA of Protein Abundance", x = "PC1", y = "PC2") +
    theme_minimal()
  ggsave(file.path(output_dir, "02_proteome_pca_samples.png"), pca_plot, width = 8, height = 6, dpi = 300)
}
rm(protein_long, protein_wide, meta, x, keep_cols, pval_hist, sig_df, up_df, down_df, plot_df)
if (exists("pca")) rm(pca)
if (exists("pca_df")) rm(pca_df)
if (exists("pca_plot")) rm(pca_plot)
invisible(gc())


# View and save results
head(res$ComparisonResult)
write.csv(
  res$ComparisonResult,
  file.path(output_dir, "02_proteome_groupComparison_all_contrasts.csv"),
  row.names = FALSE
)


sessionInfo()   ## check versions of all libraries used