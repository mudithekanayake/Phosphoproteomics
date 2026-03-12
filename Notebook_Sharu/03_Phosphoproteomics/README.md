# 03_Phosphoproteomics

## About the analysis
This folder contains the **phosphoproteomics** pipeline using `MSstatsPTM`.

### Main question:
- Which phosphorylation changes differ between diagnosis groups, after accounting for total protein abundance?

#### Script:
- `03_Phosphoproteomics.R`

### Inputs used:
- PTM-enriched data: `imaconly_multiconsensus_-1_PSMs.txt`
- Global proteome data: `totalonly_multiconsensus__PSMs.txt`
- Sample traits: `sampletraits.xlsx`

### Why Two Datasets Are Used
Phospho signal can change for two reasons:
1. True phosphorylation regulation changed
2. Total protein amount changed

`MSstatsPTM` uses both PTM and global protein data so PTM results are adjusted for protein-abundance effects.

## What The Script Does
1. Loads PTM/global PSM data and sample traits
2. Cleans traits and matches channels/runs to sample metadata
3. Converts PTM and global datasets to MSstats input format
4. Runs `dataSummarizationPTM_TMT`
5. Runs `groupComparisonPTM` for:
   - `AD_vs_AsymAD`
   - `AD_vs_control`
   - `AsymAD_vs_control`
6. Uses adjusted PTM model output and writes tables/plots

## How To Read Results
Main columns in comparison tables:
- `Label`: which contrast
- `log2FC`: adjusted PTM effect size
  - Positive means higher in first group.
  - Negative means lower in first group.
- `pvalue`: raw p-value
- `adj.pvalue`: FDR-adjusted p-value
- `issue`: model warning flag (if present)

Important interpretation note:
- These are **protein-adjusted phospho effects**
- Significant hits are typically fewer than total-proteome analysis because the model removes protein-abundance confounding

Practical interpretation:
- Start with `adj.pvalue < 0.05`
- Consider an effect-size threshold (example: `abs(log2FC) > 0.3`)
- Use per-contrast volcano plots for quick review and CSVs for final reporting

## Assumptions
- Run names in `Spectrum File` follow a batch pattern like `b1_...`, `b2_...`, `b3_...`.
- `sampletraits.xlsx` contains valid `Batch`, `Channel`, `Diagnosis`, and `ID`.
- PTM and global PSM files share compatible reporter channel sets.
- Trait channels map to reporter channels in both PTM/global `Abundance: ...` columns.
- `ID == GIS` is relabeled to `Norm`.

## Errors and Fixes
- Error: PTM and global channel sets do not match.
  - Compare `Abundance:` channel names in both files.
- Error: metadata NA after conversion.
  - Check annotation joins on `Run + Channel` and duplicate keys.
- Error: required conditions missing for contrasts.
  - Check `table(traits$Diagnosis)` and confirm `AD`, `AsymAD`, `control` exist.
- Error: `ADJUSTED.Model` missing.
  - Check `MSstatsPTM` version and function output structure.

## Contrast Direction
- `AD_vs_AsymAD` means `AD - AsymAD`.
- `AD_vs_control` means `AD - control`.
- `AsymAD_vs_control` means `AsymAD - control`.
- Positive `log2FC` means higher in the first group; negative means lower.

## Outputs
- `03_phospho_groupComparison_all_contrasts.csv`: primary protein-adjusted PTM result table acr03_oss contrasts.
- `03_phospho_all_results.csv`: modeled results used for plotting/filtering.
- `03_phospho_significant_fdr0.05.csv`: rows with `adj.pvalue < 0.05`.
- `03_phospho_up_fdr0.05.csv`: significant rows with positive `log2FC`.
- `03_phospho_down_fdr0.05.csv`: significant rows with negative `log2FC`.
- `03_phospho_volcano_*.png`: one volcano plot per contrast.

## Reproducibility Notes
- Use Seed: `set.seed(10)`
- Required packages include `MSstatsPTM`, `MSstatsTMT`, `dplyr`, `readr`, `readxl`, `ggplot2`
- Set correct Paths from within the script
