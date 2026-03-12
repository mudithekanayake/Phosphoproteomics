## Set up R environment

Clean step by step guide to setting up your environment.

### Install R
Install R and Rstudio locally on your machine.
Download the correct files for your OS:
```
https://posit.co/download/rstudio-desktop/
```

### Make R project

* RStudio: File -> New Project -> New Directory -> New Project
* Select a folder location
* Recommended: Click "Use renv with this project" to make the project self contained

### Install libraries

In the "Console" window of RStudio, enter:
```R
install.packages("BiocManager")
BiocManager::install(c("MSstatsTMT", "MSstatsPTM"))
install.packages(c("readxl","dplyr", "readr"))  
```

Installations successful.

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


### Clone Repository
Make a local copy of the git repo. Assuming a git repo exists for the project (otherwise, initiate a git repo first). Using a terminal, enter:

```bash
 git clone https://github.com/ISUgenomics/2026_Phosphoproteomics_Swamy_Training.git
```

Take notes, push all documentation and code to git. Avoid large files.