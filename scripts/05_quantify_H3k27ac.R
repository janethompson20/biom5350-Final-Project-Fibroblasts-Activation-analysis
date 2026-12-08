###Calculating the mean H3K27ac signal across canonical promoters
#loading libraries and data
library(GenomicRanges)
library(rtracklayer) #functions for accessing genomic data formats like bigWig files

#promoter coordinates
promoter_ranges <- readRDS("data/processed/promoter_ranges.rds")
#Chip-seq metadata
chip_samples <- read.delim("data/metadata/chipseq_samples.tsv")
#reference for bigwig files
bw_unactivated <- BigWigFile(chip_samples$filepath[1])
bw_activated <- BigWigFile(chip_samples$filepath[2])

##Calculating coverage of signal
#unactivated 
coverage_unactivated <- summary( #summary() summarizes bw file within specified genomic intervals (here promoter_ranges)
    bw_unactivated, #file being analyzed
    promoter_ranges, #genomic regions to examine
    type = "coverage", #calculates proportion of bases represented by bigWig entries
    size = 1, #treats each promoter as a single window
    defaultValue = 0,
    as = "matrix" #returns a matrix
)
#activated
coverage_activated <- summary(
    bw_activated,
    promoter_ranges,
    type = "coverage",
    size = 1,
    defaultValue = 0,
    as = "matrix"
)

##Excluding promoters with incomplete signal coverage (n = 12)
#Identify promoters with complete coverage in both conditions
keep <- as.vector(coverage_unactivated == 1 & #identify promoters with 100% signal coverage
                  coverage_activated == 1)

# Retain fully covered promoters
promoter_ranges_filtered <- promoter_ranges[keep] 

# Verify number of retained promoters
length(promoter_ranges_filtered)

##calculated H3K27ac signal mean
#unactivated fibroblasts 
signal_unactivated <- summary(
    bw_unactivated,
    promoter_ranges_filtered,
    type = "mean", #calculates average signal intentisy across the genomic interval
    size = 1, #one mean value per promoter
    as = "matrix"
)

#activated fibroblasts
signal_activated <- summary(
    bw_activated,
    promoter_ranges_filtered,
    type = "mean",
    size = 1,
    as = "matrix"
)

#Calculating log2 fold change
h3k27ac_log2FC <- log2(signal_activated / signal_unactivated)

#generating results table 
h3k27ac_df <- data.frame(
    gene_id = promoter_ranges_filtered$gene_id,
    gene_name = promoter_ranges_filtered$gene_name,
    unactivated_CPM = as.vector(signal_unactivated),
    activated_CPM = as.vector(signal_activated),
    h3k27ac_log2FC = as.vector(h3k27ac_log2FC)
)

stopifnot(anyDuplicated(h3k27ac_df$gene_id) == 0)
stopifnot(all(is.finite(h3k27ac_df$h3k27ac_log2FC)))

#writing out results table
write.table(
    h3k27ac_df,
    "results/tables/h3k27ac_results.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

saveRDS(h3k27ac_df, "data/processed/h3k27ac_results.rds")

#session info
writeLines(
    capture.output(sessionInfo()),
    "results/05_session_info.txt"
)
