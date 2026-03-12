# Raw Data

## Training Dataset
* 1/27/26

We will be using a published dataset for training purpose. 

* Paper: Ping, L., Kundinger, S.R., Duong, D.M. et al. Global quantitative analysis of the human brain proteome and phosphoproteome in Alzheimer’s disease. Sci Data 7, 315 (2020). https://doi.org/10.1038/s41597-020-00650-8
* Synapse project data: [Synapse Project (syn20820053)](https://www.synapse.org/Synapse:syn20820053/wiki/596078)
    * Sample traits, mass spectrometry raw files (n = 108) from both total proteome and phosphoproteome, the FASTA database, search result, and the ANOVA analysis input and output result
* Raw proteomics dataset: [ProteomeXchange PXD020296](https://proteomecentral.proteomexchange.org/?pxid=PXD020296)
    * The mass spectrometry proteomics raw files and data analysis files



* 1/28/26

To get data from synapse, installing synapse on Nova (HPC).
Tried installing synapse using mamba environment, there are issues with the software package. It could not be used, working on alternative. Can Get files from ProteomeXchange instead.

## Data download

The raw data also included other files such as the raw MS outputs. We will use the following files that are similar to the post processing files expected from proteomics facility. We mainly need the abundance data. 

Download data on Windows directly from the ProteomeXchange server, or using this command on commandline:

```bash
wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/sampletraits.xlsx

wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/imaconly_multiconsensus_-1_PSMs.txt
wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/imaconly_multiconsensus_-1_PeptideGroups.txt
wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/imaconly_multiconsensus_-1_ProteinGroups.txt
wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/imaconly_multiconsensus_-1_Proteins.txt

wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/totalonly_multiconsensus__PSMs.txt
wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/totalonly_multiconsensus__PeptideGroups.txt
wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/totalonly_multiconsensus__ProteinGroups.txt
wget https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/09/PXD020296/totalonly_multiconsensus__Proteins.txt
```

Files downloaded:
```
sampletraits.xlsx  - Sample metadata / traits information

imaconly_multiconsensus_-1_PSMs.txt           totalonly_multiconsensus__PSMs.txt
imaconly_multiconsensus_-1_PeptideGroups.txt  totalonly_multiconsensus__PeptideGroups.txt
imaconly_multiconsensus_-1_ProteinGroups.txt  totalonly_multiconsensus__ProteinGroups.txt
imaconly_multiconsensus_-1_Proteins.txt       totalonly_multiconsensus__Proteins.txt

Filename meaning:
imaconly:  IMAC-enriched samples (phosphopeptide enrichment)
totalonly: total proteome (non-enriched)
multiconsensus: Identifications merged across multiple runs
```
