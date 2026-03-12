## Proteomics
* 2/4/26

MSstatsTMT test run.
```
MSstatsTMT package:
https://www.bioconductor.org/packages/release/bioc/html/MSstatsTMT.html
```

After exploring the data/files, I selected the traits and the PSMs files for working with MSstatsTMT.
The code in `02_proteomics.R` uses only the files needed for proteome analysis. 

Some details of the run:
```
# samples per batch
 1  2  3 
11 11 11 

## traits available
 "ID"        "sample"    "Batch"     "Channel"   "Diagnosis" "CERAD"    
 "Braak"     "PMI"       "Age"       "ApoE"      "Race"      "Sex"  


## MSstatsTMT annotation table 
This is the problematic step, names need to match 
```

Some issues faced:

* Files need to be loaded correctly, check data after loading
* Channel ID must match between annotation (sample traits) and the PSM data column names
* NAs in the data - some "Batches" became NA - caused program to fail - data loading issue
* Column names need to match
* Converting to MSstats input format, running PDtoMSstatsTMTFormat() can take a while

```
Error in .mergeAnnotation(input, annotation) : 
  ** Please check the annotation file. The channel name must be matched with that in input data.
```


* 2/5/26 - 2/13/26

Resolving issues.

NAs in Output columns.



* 2/16/26 - 2/26/26

```yaml
Debug code.
Add plots.
Pipeline complete.

Test run pipeline
Add README
```


* 3/2/26


Example dataset headers:

Sample traits file:
```R
[1] "ID"        "sample"    "Batch"     "Channel"   "Diagnosis" "CERAD"     "Braak"     "PMI"       "Age"       "ApoE"      "Race"      "Sex"  
```

Proteomics/Phosphoproteomics files:  (Some fields are just NAs)
```R
 [1] "Checked"                               "Confidence"                            "Identifying Node Type"                 "Identifying Node"                     
 [5] "Search ID"                             "Identifying Node No"                   "PSM Ambiguity"                         "Sequence"                             
 [9] "Annotated Sequence"                    "Modifications"                         "# Proteins"                            "Master Protein Accessions"            
[13] "Master Protein Descriptions"           "Protein Accessions"                    "Protein Descriptions"                  "# Missed Cleavages"                   
[17] "Charge"                                "Original Precursor Charge"             "DeltaScore"                            "DeltaCn"                              
[21] "Rank"                                  "Search Engine Rank"                    "Concatenated Rank"                     "m/z [Da]"                             
[25] "MH+ [Da]"                              "Theo. MH+ [Da]"                        "DeltaM [ppm]"                          "Deltam/z [Da]"                        
[29] "Ions Matched"                          "Matched Ions"                          "Total Ions"                            "Intensity"                            
[33] "Activation Type"                       "MS Order"                              "Isolation Interference [%]"            "Average Reporter S/N"                 
[37] "Ion Inject Time [ms]"                  "RT [min]"                              "First Scan"                            "Last Scan"                            
[41] "Master Scan(s)"                        "Spectrum File"                         "File ID"                               "Abundance: 126"                       
[45] "Abundance: 127N"                       "Abundance: 127C"                       "Abundance: 128N"                       "Abundance: 128C"                      
[49] "Abundance: 129N"                       "Abundance: 129C"                       "Abundance: 130N"                       "Abundance: 130C"                      
[53] "Abundance: 131N"                       "Abundance: 131C"                       "Quan Info"                             "Peptides Matched"                     
[57] "XCorr"                                 "# Protein Groups"                      "Percolator q-Value"                    "Percolator PEP"                       
[61] "Percolator SVMScore"                   "ptmRS: Binomial Peptide Score"         "ptmRS: Isoform Confidence Probability" "ptmRS: Isoform Group Report"          
[65] "ptmRS: Best Site Probabilities"        "ptmRS: Phospho Site Probabilities"   
```

