###Obtaining fibrosis-associated gene sets
#loading libraries and data
library(msigdbr) #provides access to Molecular Signatures Database (MSigDB)
integrated_df <- read.delim("results/tables/integrated_results.tsv")

# Retrieve human Hallmark gene sets
hallmark <- msigdbr( #retrieves gene-set membership information from MSigDB
    species = "Homo sapiens",
    collection = "H" #specifies hallmark collection
)

# Retrieve Gene Ontology Biological Process gene sets
go_bp <- msigdbr(
    species = "Homo sapiens",
    collection = "C5", #specifies ontology gene sets
    subcollection = "GO:BP" #restricts to biological processes only
)

# Define selected fibrosis-associated gene sets
selected_sets <- c(
    "GOBP_EXTRACELLULAR_MATRIX_ASSEMBLY",
    "GOBP_EXTRACELLULAR_MATRIX_DISASSEMBLY",
    "GOBP_COLLAGEN_FIBRIL_ORGANIZATION",
    "GOBP_RESPONSE_TO_TRANSFORMING_GROWTH_FACTOR_BETA",
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
)

all_sets <- rbind(hallmark, go_bp) #combines hallmark and go tables

fibrosis_sets <- subset(
    all_sets,
    gs_name %in% selected_sets #retains only selected sets in gene set names
)


#combining ECM sets 
fibrosis_sets$analysis_set <- fibrosis_sets$gs_name

fibrosis_sets$analysis_set[
    fibrosis_sets$gs_name %in% c(
        "GOBP_EXTRACELLULAR_MATRIX_ASSEMBLY",
        "GOBP_EXTRACELLULAR_MATRIX_DISASSEMBLY"
    )
] <- "ECM_REMODELING"

##removing duplicates from the gene sets
# Retain gene-set names and Ensembl gene IDs
gene_sets <- unique( #removes duplicates within each gene set
    fibrosis_sets[, c("analysis_set", "ensembl_gene")]
)

# Count unique genes per category
table(gene_sets$analysis_set)

# Retain genes present in the integrated dataset
gene_sets_filtered <- gene_sets[
    gene_sets$ensembl_gene %in% integrated_df$gene_id, ]

table(gene_sets_filtered$analysis_set)

#combining fibrosis gene sets
combined_fibrosis <- unique(gene_sets_filtered$ensembl_gene)

#add combined set
combined_set <- data.frame(
    analysis_set = "COMBINED_FIBROSIS",
    ensembl_gene = combined_fibrosis
)

final_gene_sets <- rbind(
    gene_sets_filtered,
    combined_set
)

table(final_gene_sets$analysis_set)

#write out gene set table
write.table(
    final_gene_sets,
    "data/metadata/fibrosis_gene_sets.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

unique(fibrosis_sets$db_version)

#session info
writeLines(
    capture.output(sessionInfo()),
    "results/07_session_info.txt"
)



