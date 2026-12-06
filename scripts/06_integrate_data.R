###Integration of RNA-seq and ChIP-seq datasets
##load results
rna <- read.delim("results/tables/deseq2_results.tsv")

chip <- read.delim("results/tables/h3k27ac_results.tsv")

##merging tables
integrated_df <- merge(
    rna,
    chip[, c("gene_id", "unactivated_CPM",
             "activated_CPM", "h3k27ac_log2FC")],
    by = "gene_id", #matches genes using Ensembl IDs
    all = FALSE #inner join retaining genes present only in both sets
)

# Save integrated results table
write.table(
    integrated_df,
    "results/tables/integrated_results.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# Save R object
saveRDS(integrated_df,
        "data/processed/integrated_results.rds")

#session info
writeLines(
    capture.output(sessionInfo()),
    "results/06_session_info.txt"
)

