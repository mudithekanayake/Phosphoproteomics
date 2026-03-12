# Methods

Written summary of methods performed in this repo. This is the methods write up for the paper.

## Sample Collection

## Data Analysis

The pipeline performs TMT-based differential proteomics and phosphoproteomics.

For total proteome, PSM-level reporter ion data are mapped to sample metadata, summarized to protein abundance with MSstatsTMT, and tested across predefined contrasts to estimate log2 fold-changes with BH-adjusted FDR.

For phosphoproteome, phospho-enriched PSMs are analyzed jointly with total proteome data using MSstatsPTM to derive protein-adjusted phosphosite effects, allowing inference of phosphorylation regulation beyond protein abundance shifts.

Outputs include contrast-wise statistical tables and core diagnostics/visualizations (volcano plots, NA/QC checks, and proteome PCA/histogram).



## Notes
* A README file should be added with deposited data with details about the files
* Note the version numbers of all the libraries used and R version



## Libraries

MSstatsTMT
```
https://www.bioconductor.org/packages/release/bioc/html/MSstatsTMT.html
```

MSstatsPTM
```
https://www.bioconductor.org/packages/release/bioc/html/MSstatsPTM.html
```

#### Version information

Versions of installed libraries:
```
R version 4.4.2
MSstatsPTM v. 2.8.1
MSstatsTMT v. 2.14.2
readxl v. 1.4.5
dplyr v. 1.2.0
readr v. 2.1.6
```