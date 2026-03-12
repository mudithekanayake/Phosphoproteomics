# About This Folder: 02_Proteomics

## About the analysis
This folder contains the **total proteomics** pipeline.

### Main question:
- Which proteins differ between diagnosis groups?

#### Script:
- `02_Proteomics.R`

### Inputs used:
- `totalonly_multiconsensus__PSMs.txt`
- `sampletraits.xlsx`

## What The Script Does
1. Loads total-proteome PSM data and sample traits.
2. Cleans sample traits and matches each TMT channel/run to sample metadata.
3. Converts PSM data to MSstatsTMT format.
4. Summarizes to protein-level abundances.
5. Runs group comparisons:
   - `AD_vs_AsymAD`
   - `AD_vs_control`
   - `AsymAD_vs_control`
6. Writes result tables and plots.

## How To Read Results
Main columns in comparison tables:
- `Label`: which contrast (example: `AD_vs_control`)
- `log2FC`: effect size
  - Positive means higher in the first group.
  - Negative means lower in the first group.
- `pvalue`: raw p-value
- `adj.pvalue`: FDR-adjusted p-value (use this for significance)
- `issue`: model warning flag (if present)

Practical interpretation:
- Start with `adj.pvalue < 0.05`.
- Add an effect-size filter (example: `abs(log2FC) > 0.5`) to focus on stronger changes.
- Use volcano plots for quick screening, and CSV tables for exact reporting.

## Assumptions
- Run names in `Spectrum File` follow a batch pattern like `b1_...`, `b2_...`, `b3_...`.
- `sampletraits.xlsx` contains valid `Batch`, `Channel`, `Diagnosis`, and `ID`.
- Trait channels map to reporter channels in PSM `Abundance: ...` columns.
- `ID == GIS` is relabeled to `Norm`.

## Errors and Fixes
- Error: channel names do not match.
  - Check `Channel` values in traits vs `Abundance:` channel names in PSM file.
- Error: NA metadata after conversion.
  - Check annotation joins on `Run + Channel` and duplicate keys.
- Error: required contrast conditions missing.
  - Check `table(traits$Diagnosis)` and confirm `AD`, `AsymAD`, `control` exist.

## Contrast Direction
- `AD_vs_AsymAD` means `AD - AsymAD`.
- `AD_vs_control` means `AD - control`.
- `AsymAD_vs_control` means `AsymAD - control`.
- Positive `log2FC` means higher in the first group; negative means lower.

## Outputs
- `02_proteome_groupComparison_all_contrasts.csv`: primary statistical result table across all02_ contrasts.
- `02_proteome_all_results.csv`: same modeled results used for plotting/filtering.
- `02_proteome_significant_fdr0.05.csv`: rows with `adj.pvalue < 0.05`.
- `02_proteome_up_fdr0.05.csv`: significant rows with positive `log2FC`.
- `02_proteome_down_fdr0.05.csv`: significant rows with negative `log2FC`.
- `02_proteome_volcano_*.png`: one volcano plot per contrast.
- `02_proteome_adjP_histogram.png`: global adjusted p-value distribution.
- `02_proteome_top20_log2FC.png`: strongest significant effects by absolute `log2FC`.
- `02_proteome_pca_samples.png`: sample-level PCA of summarized protein abundances.

## Reproducibility Notes
- Use Seed: `set.seed(10)`
- Required packages include `MSstatsTMT`, `dplyr`, `readr`, `readxl`, `ggplot2`, `tidyr`
- Set correct Paths from within the script
