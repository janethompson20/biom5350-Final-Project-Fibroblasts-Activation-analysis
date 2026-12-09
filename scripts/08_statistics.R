###testing our hypotheses
# Load integrated RNA-seq and ChIP-seq results
integrated_df <- read.delim(
    "results/tables/integrated_results.tsv"
)

# Load fibrosis gene-set memberships
gene_sets <- read.delim(
    "data/metadata/fibrosis_gene_sets.tsv"
)

#------------------------------------------------------------------------------
#combined gene sets
#------------------------------------------------------------------------------

##hypothesis 1 - All genes H3K27ac and RNA-seq positive correlation
#calculating overall Spearman correlation
overall_cor <- cor.test( #calcs correlation coefficient and tests its stat sig
    integrated_df$h3k27ac_log2FC,
    integrated_df$log2FoldChange,
    method = "spearman", #assesses rank based association
    alternative = "two.sided", #tests for positive and negative correlation
    exact = FALSE
)

overall_cor

##hypothesis 2 - Fibrosis-associated genes H3K27ac and RNA-seq positive correlation
# Extract the combined fibrosis gene IDs
fibrosis_ids <- gene_sets$ensembl_gene[
    gene_sets$analysis_set == "COMBINED_FIBROSIS"
]

# Subset the integrated dataset
fibrosis_df <- integrated_df[
    integrated_df$gene_id %in% fibrosis_ids, ]

dim(fibrosis_df)

# Calculate Spearman correlation
fibrosis_cor <- cor.test(
    fibrosis_df$h3k27ac_log2FC,
    fibrosis_df$log2FoldChange,
    method = "spearman",
    alternative = "two.sided",
    exact = FALSE
)

fibrosis_cor

##testing whether difference is statistically unusual
#initialize random test
set.seed(123) #makes random sampling reproducible
n_iterations <- 10000
n_genes <- nrow(fibrosis_df)

random_correlations <- numeric(n_iterations)

#generate null distribution
for (i in seq_len(n_iterations)) { #length 10000

    random_indices <- sample( #random selection of 499 genes within our eligible gene list
        seq_len(nrow(integrated_df)),
        size = n_genes,
        replace = FALSE
    )

    random_df <- integrated_df[random_indices, ]  

    random_correlations[i] <- cor(
        random_df$h3k27ac_log2FC,
        random_df$log2FoldChange,
        method = "spearman"
    )
}

#calculating observed deviation 
observed_rho <- as.numeric(fibrosis_cor$estimate)
null_mean <- mean(random_correlations)

observed_distance <- abs(observed_rho - null_mean)
random_distances <- abs(random_correlations - null_mean)

#calculating the proportion of random gene sets with correlations at least as extreme as the observed fibrosis correlation
empirical_p <- (sum(random_distances >= observed_distance) + 1) /
               (n_iterations + 1)

empirical_p # = 0.00009999 - lowest possible value

#------------------------------------------------------------------------------
#combining results 
#------------------------------------------------------------------------------
final_results <- data.frame(
    gene_set = "COMBINED_FIBROSIS",
    n_genes = nrow(fibrosis_df),
    observed_rho = as.numeric(fibrosis_cor$estimate),
    null_mean = mean(random_correlations),
    empirical_p = empirical_p
)

#writing out results table
write.table(
    final_results,
    "results/tables/correlation_results.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

#combining and saving null distributions
all_null <- c(
    list(COMBINED_FIBROSIS = random_correlations)
)

saveRDS(all_null, "data/processed/null_distributions.rds")

#session info
writeLines(
    capture.output(sessionInfo()),
    "results/08_session_info.txt"
)
