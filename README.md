# Patric-to-heatmap

A bioinformatics tool developed by Jacob Sues at Purdue University Northwest that automates the retrieval, alignment, and visualization of DNA sequences from the BV-BRC (PATRIC) database. Given a list of PATRIC IDs organized in an Excel file, this tool automatically downloads sequence data, performs multiple sequence alignment, and generates sequence identity heatmaps alongside a variety of other informational output files.


## Features
- Authenticates with the BV-BRC API and retrieves sequence metadata and FASTA files
- Organizes sequences by gene across multiple strains
- Performs multiple sequence alignment using MUSCLE
- Generates PDF alignment visualization plots
- Calculates pairwise sequence identity and outputs CSV files
- Produces sequence identity heatmaps as PDF files


## Requirements
- R (version 4.0 or higher recommended)
- A free BV-BRC account (register at https://www.bv-brc.org)

### R Packages
Install all required packages by running the following in R:
```r
install.packages(c("tidyverse", "httr2", "jsonlite", "openxlsx2", "ggpubr"))

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("Biostrings", "ggmsa", "msa"))

install.packages("seqinr")
install.packages("bio3d")
```

## Input Format
Prepare an Excel file (.xlsx) 
- **Row 1:** Strain names (e.g. UMH9, ALV1)
- **Each subsequent row:** PATRIC IDs for one gene across all strains
- Each row of IDs will produce one heatmap


## Usage
1. Create a free account at https://www.bv-brc.org
2. Open the script and fill in the following fields at the top:
```r
BVBRC_username <- ""   # Your BV-BRC username
BVBRC_password <- ""   # Your BV-BRC password
input_file     <- ""   # Full path to your Excel file
```
3. Run the script in R or RStudio

## Output
The tool creates the following folders in your working directory:

( Folder - Contents )
( `fasta_flat/` - Individual FASTA files for each PATRIC ID )
( `fasta_by_gene/` - Combined FASTA files grouped by gene row )
( `fasta_aligned/` - Aligned FASTA files, alignment plots, and identity CSV files )
( `fasta_aligned/heatmaps/` - Sequence identity heatmaps as PDF files )


## Citation
If you use this tool in your research, please cite:

Sues J (2025). *Patric-to-heatmap*. GitHub. https://github.com/JacobSues/Patric-to-heatmap


## Dependencies & Citations
If you use this tool in a publication, please also cite the following R packages:

**tidyverse**
Wickham H, et al. (2019). Welcome to the tidyverse. *Journal of Open Source Software*, 4(43), 1686. https://doi.org/10.21105/joss.01686

**httr2**
Wickham H (2025). *httr2: Perform HTTP Requests and Process the Responses*. R package version 1.2.2. https://CRAN.R-project.org/package=httr2

**jsonlite**
Ooms J (2014). The jsonlite Package: A Practical and Consistent Mapping Between JSON Data and R Objects. *arXiv:1403.2805 [stat.CO]*. https://arxiv.org/abs/1403.2805

**openxlsx2**
Barbone JM, Garbuszus JM (2026). *openxlsx2: Read, Write and Edit 'xlsx' Files*. R package version 1.26. https://janmarvin.github.io/openxlsx2/

**Biostrings**
Pagès H, Aboyoun P, Gentleman R, DebRoy S (2026). *Biostrings: Efficient manipulation of biological strings*. Bioconductor. https://doi.org/10.18129/B9.bioc.Biostrings

**ggmsa**
Zhou L, et al. (2022). ggmsa: a visual exploration tool for multiple sequence alignment and associated data. *Briefings in Bioinformatics*, 23(4), bbac222. https://doi.org/10.1093/bib/bbac222

**ggpubr**
Kassambara A (2026). *ggpubr: 'ggplot2' Based Publication Ready Plots*. R package version 0.6.3. https://doi.org/10.32614/CRAN.package.ggpubr

**msa**
Bodenhofer U, Bonatesta E, Horejs-Kainrath C, Hochreiter S (2015). msa: an R package for multiple sequence alignment. *Bioinformatics*, 31(24), 3997-3999. https://doi.org/10.1093/bioinformatics/btv494

**seqinr**
Charif D, Lobry JR (2007). SeqinR 1.0-2: a contributed package to the R project for statistical computing devoted to biological sequences retrieval and analysis. In *Structural approaches to sequence evolution*. Springer Verlag, New York. ISBN: 978-3-540-35305-8.

**bio3d**
Grant BJ, et al. (2006). Bio3D: An R package for the comparative analysis of protein structures. *Bioinformatics*, 22, 2695-2696. http://thegrantlab.org/bio3d/


## License
This project is licensed under the GNU General Public License v3.0 — see the LICENSE file for details.


## Contact
Jacob Sues — Purdue University Northwest
