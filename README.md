# biom5350-Final-Project-Fibroblasts-Activation-analysis
Author: Jane Thompson

Date created: 12/02/2026

Last modified: 12/09/2026

Purpose: Integration of RNA-seq and H3K27ac ChIP-seq during fibroblast activation to determine the association of promoter H3K27ac and gene
expression in all and fibrosis-assosicated genes. 

Figure of merit: Can be found /results/figures/combined_figure.png

### Packages used
The analysis requires R and the following packages.

#### CRAN packages
	install.packages(c("ggplot2", "ggrepel", "msigdbr", "patchwork"))
#### Bioconductor packages
	install.packages("BiocManager")

	BiocManager::install(c(
	    "AnnotationHub",
	    "ensembldb",
	    "tximport",
	    "DESeq2",
	    "GenomicRanges",
	    "GenomeInfoDb",
	    "rtracklayer"
	))

### Running the analysis
From the repository root, execute:  
 
        Rscript run_all.R

To rerun analysis, execute:

        Rscript run_all.R --force

### Repository structure

```text
fibroblast-activation-analysis/
├── README.md
├── run_all.R
├── scripts/
├── data/
│   ├── raw/
│   ├── metadata/
│   └── processed/
└── results/
    ├── figures/
    └── tables/
```

- `scripts/`: Sequential R analysis scripts.
- `data/raw/`: Downloaded RNA-seq and ChIP-seq data.
- `data/metadata/`: Sample information, gene annotations, promoter coordinates and gene-set memberships.
- `data/processed/`: Intermediate analysis objects.
- `results/figures/`: Generated figures.
- `results/tables/`: Differential expression, H3K27ac quantification, integrated data and statistical results.
- `results/`: R session information.
- `run_all.R`: Main pipeline execution script.

### Data sources
Publicly available RNA-seq and H3K27ac ChIP-seq data were obtained from NCBI Gene Expression Omnibus (GEO).

| Dataset | Accession | Samples |
|---|---|---|
| RNA-seq | [GSE305412](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305412) | Three unactivated and three activated replicates |
| H3K27ac ChIP-seq | [GSE305411](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305411) | Two replicate-merged CPM-normalized bigWig files |

Only wild-type IMR90 fibroblasts were included.

Gene and transcript annotations were obtained from Ensembl release 109 (GRCh38) through AnnotationHub (AH109606).

Fibrosis-associated gene sets were obtained from MSigDB Hallmark and Gene Ontology Biological Process collections using `msigdbr`.

All experimental data are downloaded automatically by `01_download_data.R`.

