###Gene annotation of RNA-seq data
##loading ensembl version 109
#loading libraries
library(AnnotationHub) #provides access to public genomic annotation resources
library(ensembldb) #functions for accessing and extracting Ensembl gene and transcript annotations

# Ensembl 109 provided 100% exact transcript ID coverage
ah <- AnnotationHub() #initializes access to ah
edb109 <- ah[["AH109606"]] #retrieves Ensembl version 109 annotation resource

# Verify annotation metadata
metadata(edb109)

#extracting annotation information
annotation109 <- transcripts( #transcripts() gets annotations from Ensembl database
    edb109,
    columns = c("tx_id", "tx_id_version",
                "gene_id", "gene_name"),
    return.type = "data.frame"
)

#constructing mapping tables
tx2gene <- annotation109[, c("tx_id_version", "gene_id")]

gene_annotation <- unique(
    annotation109[, c("gene_id", "gene_name")]
)

#saving tables
write.table(
    tx2gene,
    "data/metadata/tx2gene.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    gene_annotation,
    "data/metadata/gene_annotation.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

#session info
writeLines(
    capture.output(sessionInfo()),
    "results/02_session_info.txt"
)