###Defining promoter regions for ChIP-seq analysis 
##loading libraries and annotations
library(AnnotationHub)
library(ensembldb)
library(GenomicRanges)
library(GenomeInfoDb)

# Retrieve Ensembl 109 annotation
ah <- AnnotationHub()
edb109 <- ah[["AH109606"]]

##Extracting genomic coordinates
tx_ranges <- transcripts( #retrieving annotation from ensembl
    edb109, #using ensembl 109
    columns = c("tx_id", "gene_id", "gene_name"), #additional information to retain
    return.type = "GRanges" #returning genomic coordinates for annotated transcripts
)

# Retain canonical transcripts only
tx_annotation <- transcripts(
    edb109,
    columns = c("tx_id", "gene_id", "tx_is_canonical"),
    return.type = "data.frame"
)
table(tx_annotation$tx_is_canonical, useNA = "ifany")
canonical_tx <- subset(tx_annotation, tx_is_canonical == 1)
canonical_ranges <- tx_ranges[
    tx_ranges$tx_id %in% canonical_tx$tx_id
]

##filtering chromosomes
res_df <- read.delim("results/tables/deseq2_results.tsv")
#retaines canonical transcripts that are expressed in the RNA-seq 
expressed_ranges <- canonical_ranges[
    canonical_ranges$gene_id %in% res_df$gene_id
]


#retaining nuclear chromosomes
nuclear_chr <- c(1:22, "X", "Y") #decided to exclude non-standard chromosomes

expressed_ranges <- expressed_ranges[
    seqnames(expressed_ranges) %in% nuclear_chr
]

length(expressed_ranges)

#removing unused chromosomes
expressed_ranges <- keepSeqlevels(
    expressed_ranges,
    nuclear_chr,
    pruning.mode = "coarse"
)

#converting chromosome names to match bigwig files
seqlevelsStyle(expressed_ranges) <- "UCSC"

seqlevels(expressed_ranges)

##defining promoter regions +/- 2000 from TSS
promoter_ranges <- promoters( #identifies TSS for each transcript
    expressed_ranges,
    upstream = 2000,
    downstream = 2000
)

head(promoter_ranges)

#saving R object - promoter coordinates
saveRDS(promoter_ranges, "data/processed/promoter_ranges.rds")

#saving promoter coordinate table
promoter_df <- as.data.frame(promoter_ranges)

write.table(
    promoter_df,
    "data/metadata/promoter_ranges.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

#session info
writeLines(
    capture.output(sessionInfo()),
    "results/04_session_info.txt"
)
