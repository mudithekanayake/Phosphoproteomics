library(readxl)
library(readr)
library(dplyr)
library(ggplot2)
library(MSstatsTMT)
library(MSstatsPTM)
set.seed(10)   ## MUST SET A SEED FOR REPRODUCIBILITY

output_dir <- "../analysis_git/Notebook_Sharu/03_Phosphoproteomics/Outputs"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

## Load data
psm_ptm <- read_tsv("../Human_data/imaconly_multiconsensus_-1_PSMs.txt")
psm_global <- read_tsv("../Human_data/totalonly_multiconsensus__PSMs.txt")
traits <- read_xlsx("../Human_data/sampletraits.xlsx", skip = 2) #skipped first 2 lines of the file, the lines were empty
## check headers of the input files
names(psm_ptm)
names(psm_global)
names(traits)

## Clean traits
traits <- traits %>%
  transmute(
    ID = as.character(ID),
    Batch = as.integer(Batch),
    Channel = toupper(trimws(gsub("^ABUNDANCE:\\s*", "", as.character(Channel)))), ## clean channel names, remove abundance and any whitespace
    Diagnosis = as.character(Diagnosis)
  ) %>%
  filter(!is.na(Batch), !is.na(Channel), !is.na(Diagnosis)) %>%
  mutate(Diagnosis = if_else(ID == "GIS", "Norm", Diagnosis))

table(traits$Batch)
table(traits$Diagnosis)

## Build run keys and batch for PTM
psm_ptm <- psm_ptm %>%
  mutate(
    Run = basename(`Spectrum File`),  # take only filename
    RunID = tolower(tools::file_path_sans_ext(Run)),  # remove ext, make lowercase
    Batch = as.integer(sub("^b([0-9]+)_.*", "\\1", RunID)) # extract digits
  )

if (any(is.na(psm_ptm$Batch))) {
  stop("Failed to parse Batch from some PTM Spectrum File run names.")
}

## Build run keys and batch for global proteome
psm_global <- psm_global %>%
  mutate(
    Run = basename(`Spectrum File`),  # take only filename
    RunID = tolower(tools::file_path_sans_ext(Run)),  # remove ext, make lowercase
    Batch = as.integer(sub("^b([0-9]+)_.*", "\\1", RunID)) # extract digits
  )
if (any(is.na(psm_global$Batch))) {
  stop("Failed to parse Batch from some global Spectrum File run names.")
}

## Match reporter channels between PTM and global datasets
# Channel labels in each dataset
ptm_abund_cols <- names(psm_ptm)[grepl("^Abundance: ", names(psm_ptm))]
global_abund_cols <- names(psm_global)[grepl("^Abundance: ", names(psm_global))]
ptm_channels <- toupper(trimws(sub("^Abundance:\\s*", "", ptm_abund_cols)))
global_channels <- toupper(trimws(sub("^Abundance:\\s*", "", global_abund_cols)))

if (!setequal(ptm_channels, global_channels)) {
  stop("PTM and global PSM files do not have matching TMT channel sets.")
}

## Keep only channels present in both datasets
shared_channels <- sort(intersect(ptm_channels, global_channels))
traits <- traits %>%
  mutate(Channel = toupper(sub("^ABUNDANCE:\\s*", "", Channel))) %>%
  filter(Channel %in% shared_channels)
rm(ptm_abund_cols, global_abund_cols, ptm_channels, global_channels, shared_channels)
invisible(gc())

## Build MSstats annotations (Run + Channel + sample metadata)
# Build annotation for PTM runs
annotation_ptm <- psm_ptm %>%
  distinct(Run, Batch) %>%
  inner_join(traits, by = "Batch", relationship = "many-to-many") %>%
  transmute(
    Run = Run,
    Channel = as.character(Channel),
    Condition = Diagnosis,
    BioReplicate = ID,
    Mixture = Batch,
    TechRepMixture = 1,
    Fraction = 1
  ) %>%
  distinct()

# Build annotation for global runs
annotation_global <- psm_global %>%
  distinct(Run, Batch) %>%
  inner_join(traits, by = "Batch", relationship = "many-to-many") %>%
  transmute(
    Run = Run,
    Channel = as.character(Channel),
    Condition = Diagnosis,
    BioReplicate = ID,
    Mixture = Batch,
    TechRepMixture = 1,
    Fraction = 1
  ) %>%
  distinct()


# Check annotations
req_cols <- c("Run", "Channel", "Condition", "BioReplicate", "Mixture", "TechRepMixture", "Fraction")
if (length(setdiff(req_cols, names(annotation_ptm))) > 0) {
  stop("PTM annotation is missing required columns.")
}
if (length(setdiff(req_cols, names(annotation_global))) > 0) {
  stop("Global annotation is missing required columns.")
}

dup_ptm <- annotation_ptm %>% count(Run, Channel) %>% filter(n > 1)
dup_global <- annotation_global %>% count(Run, Channel) %>% filter(n > 1)
if (nrow(dup_ptm) > 0) {
  stop("Duplicate Run + Channel rows found in PTM annotation.")
}
if (nrow(dup_global) > 0) {
  stop("Duplicate Run + Channel rows found in global annotation.")
}
rm(dup_ptm, dup_global, req_cols)
invisible(gc())

## Create PTM-specific feature IDs 
if (!all(c("Protein Accessions", "Annotated Sequence") %in% names(psm_ptm))) {
  stop("PTM PSM file must contain 'Protein Accessions' and 'Annotated Sequence'.")
}
psm_ptm <- psm_ptm %>%
  mutate(PTM_Protein = paste(`Protein Accessions`, `Annotated Sequence`, sep = "|"))

# Convert PTM and global to MSstatsTMT input format
ptm_input <- PDtoMSstatsTMTFormat(
  input = psm_ptm,
  annotation = annotation_ptm,
  protein_id_column = "PTM_Protein",
  peptide_id_column = "Sequence",
  charge_column = "Charge",
  run_column = "Run",
  intensity_columns_regexp = "Abundance"
)

global_input <- PDtoMSstatsTMTFormat(
  input = psm_global,
  annotation = annotation_global,
  protein_id_column = "Protein Accessions",
  peptide_id_column = "Sequence",
  charge_column = "Charge",
  run_column = "Run",
  intensity_columns_regexp = "Abundance"
)
rm(psm_ptm, psm_global, annotation_ptm, annotation_global, traits)
invisible(gc())

# Validate metadata before PTM summarization
ptm_meta_na <- colSums(is.na(as.data.frame(ptm_input)[, c("Condition", "BioReplicate", "Mixture", "TechRepMixture")]))
global_meta_na <- colSums(is.na(as.data.frame(global_input)[, c("Condition", "BioReplicate", "Mixture", "TechRepMixture")]))
print(ptm_meta_na)
print(global_meta_na)
if (any(ptm_meta_na > 0) || any(global_meta_na > 0)) {
  stop("Metadata NA found after conversion. Fix annotation mapping.")
}


# MSstatsPTM summarization (TMT)
## here the two (PTM and Global) are combined for MSstatsPTM
## In MSstats, Global protein abundance is used to adjust PTM effects
ptm_list <- list(PTM = ptm_input, PROTEIN = global_input)
ptm_summary <- dataSummarizationPTM_TMT(data = ptm_list)
rm(ptm_input, global_input, ptm_list)
invisible(gc())


# Contrasts: AD vs AsymAD, AD vs control, AsymAD vs control
conds <- sort(unique(ptm_summary$PTM$ProteinLevelData$Condition))
print(conds)
if (!all(c("AD", "AsymAD", "control") %in% conds)) {
  stop("AD, AsymAD, and control are required for the requested contrasts.")
}

contrast <- matrix(0, nrow = 3, ncol = length(conds))
colnames(contrast) <- conds
rownames(contrast) <- c("AD_vs_AsymAD", "AD_vs_control", "AsymAD_vs_control")
# AD - AsymAD
contrast[1, "AD"] <- 1
contrast[1, "AsymAD"] <- -1
# AD - control
contrast[2, "AD"] <- 1
contrast[2, "control"] <- -1
# AsymAD - control
contrast[3, "AsymAD"] <- 1
contrast[3, "control"] <- -1

# Group comparison using MSstatsPTM
ptm_gc_args <- names(formals(groupComparisonPTM))
if ("data.type" %in% ptm_gc_args) {
  ptm_res <- groupComparisonPTM(
    data = ptm_summary,   ### this was created above with combined PTM+global
    data.type = "TMT",
    contrast.matrix = contrast
  )
} else {
  ptm_res <- groupComparisonPTM(
    data = ptm_summary,
    contrast.matrix = contrast
  )
}
rm(ptm_summary, contrast, conds, ptm_gc_args)
invisible(gc())

## Extract adjusted PTM results and run QC summaries
if (!"ADJUSTED.Model" %in% names(ptm_res)) {
  stop("MSstatsPTM output does not contain ADJUSTED.Model.")
}
res_df <- as.data.frame(ptm_res$ADJUSTED.Model) ## using the protein adjusted model
## phospho differential results in ADJUSTED.Model are interpreted as phosphorylation changes beyond parent-protein abundance changes.
rm(ptm_res)
invisible(gc())

# QC checks
if ("issue" %in% names(res_df)) {
  table(res_df$issue, useNA = "ifany")
}
if ("adj.pvalue" %in% names(res_df)) {
  summary(res_df$adj.pvalue)
  sum(res_df$adj.pvalue < 0.05, na.rm = TRUE)
}

# Save output
write.csv(
  res_df,
  file.path(output_dir, "03_phospho_groupComparison_all_contrasts.csv"),
  row.names = FALSE
)

# Plot
if (all(c("log2FC", "adj.pvalue") %in% names(res_df))) {
  plot_df <- res_df %>%
    mutate(
      significant = adj.pvalue < 0.05,
      neg_log10_adj_p = -log10(pmax(adj.pvalue, 1e-300))
    )

  sig_df <- plot_df %>% filter(adj.pvalue < 0.05)
  up_df <- sig_df %>% filter(log2FC > 0)
  down_df <- sig_df %>% filter(log2FC < 0)

  write.csv(plot_df, file.path(output_dir, "03_phospho_all_results.csv"), row.names = FALSE)
  write.csv(sig_df, file.path(output_dir, "03_phospho_significant_fdr0.05.csv"), row.names = FALSE)
  write.csv(up_df, file.path(output_dir, "03_phospho_up_fdr0.05.csv"), row.names = FALSE)
  write.csv(down_df, file.path(output_dir, "03_phospho_down_fdr0.05.csv"), row.names = FALSE)

  labels_to_plot <- c("AD_vs_AsymAD", "AD_vs_control", "AsymAD_vs_control")
  for (lbl in labels_to_plot) {
    df_lbl <- plot_df %>% filter(Label == lbl)
    if (nrow(df_lbl) == 0) next

    volcano_plot <- ggplot(df_lbl, aes(x = log2FC, y = neg_log10_adj_p, color = significant)) +
      geom_point(alpha = 0.6, size = 1.2) +
      scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
      labs(
        title = paste("Phosphoproteomics:", lbl),
        x = "log2 Fold Change",
        y = "-log10(adj p-value)",
        color = "FDR < 0.05"
      ) +
      theme_minimal()

    ggsave(
      file.path(output_dir, paste0("03_phospho_volcano_", lbl, ".png")),
      volcano_plot,
      width = 8,
      height = 6,
      dpi = 300
    )
  }
  rm(plot_df, sig_df, up_df, down_df, volcano_plot)
  invisible(gc())
}

head(res_df)


sessionInfo() ## check versions of all libraries used
