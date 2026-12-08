###RNA-seq differential expression analysis 
##Loading libraries and tables
#libraries 
library(tximport) #imports transcript level quant and summarizes them at the gene level
library(DESeq2) 
library(ggplot2)

#load sample metadata
samples <- read.delim("data/metadata/rnaseq_samples.tsv")

#load gene mapping table
tx2gene <- read.delim("data/metadata/tx2gene.tsv")

head(samples)
head(tx2gene)

##prepare files for tximport
files <- samples$filepath #creates vector of filenames
names(files) <-samples$accession #assigns GEO accession to each name 

# Verify that all files exist
stopifnot(all(file.exists(files)))

print(files)

##Importing RNAseq data
txi <- tximport(
    files, #named vector containing file names
    type = "kallisto", #quantification software used
    tx2gene = tx2gene, #maps transcripts to corresponding genes
    countsFromAbundance = "no") #retains estimated counts


##DESEq2
#preparing metadata
rownames(samples) <- samples$accession

samples$condition <- factor(samples$condition, levels = c("Unactivated", "Activated")) #defining experimental groups; putting unactivated first sets it as the reference

#constructing DESeq2 object
dds <- DESeqDataSetFromTximport(
    txi, #RNA quantifications form tximport
    colData = samples, #sample metadata
    design = ~ condition 
)

dds

##Quality control
# Identify sufficiently expressed genes
keep <- rowSums(counts(dds) >= 10) >= 3

# Filter DESeq2 dataset
dds <- dds[keep, ] #removed 64.2% of genes which is reasonable for bulk

dim(dds)

#Run differential expression analysis
dds <- DESeq(dds)

#Obtaining results
res <- results( #extracts differential exp results between unactivated and activated fibroblasts
    dds,
    contrast = c("condition", "Activated", "Unactivated"), 
    alpha = 0.05 #FDR significance threshold
)

head(res)
summary(res)

##transformation and PCA
# Variance-stabilizing transformation
vsd <- vst(dds, blind = FALSE) 

# PCA using all retained genes
pca_vst <- prcomp(t(assay(vsd)))

# Calculate percentage of variance explained
percentVar <- pca_vst$sdev^2 / sum(pca_vst$sdev^2) * 100

# Create output directory
dir.create("results/figures", recursive = TRUE,
           showWarnings = FALSE)

# Save PCA plot
png("results/figures/PCA_VST.png",
    width = 6, height = 5, units = "in", res = 300)

plot(pca_vst$x[, 1], pca_vst$x[, 2],
     col = samples$condition,
     pch = 19,
     xlab = paste0("PC1 (", round(percentVar[1], 1), "%)"),
     ylab = paste0("PC2 (", round(percentVar[2], 1), "%)"))

legend("topright",
       legend = levels(samples$condition),
       col = 1:2,
       pch = 19)

dev.off()

##DESeq2 results
#preparing table
res_df <- as.data.frame(res)

# Store Ensembl gene IDs as a column
res_df$gene_id <- rownames(res_df)

head(res_df)
dim(res_df)

#importing gene annotation 
gene_annotation <- read.delim("data/metadata/gene_annotation.tsv")

#merging annotation with DESeq2 results
res_df <- merge(
    res_df,
    gene_annotation,
    by = "gene_id", #matches tables using Ensembl gene IDs
    all.x = TRUE #retains all genes even if there is no ID
)

head(res_df)
dim(res_df)

#saving res_df
write.table(
    res_df,
    "results/tables/deseq2_results.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
#saving dds object
saveRDS(dds, "data/processed/dds.rds")

##generating volcano plot
#classifying by status
res_df$status <- "Not significant" #initially classifies every gene as non-sig

res_df$status[which(res_df$padj < 0.05 & 
                    res_df$log2FoldChange > 0)] <- "Upregulated"

res_df$status[which(res_df$padj < 0.05 &
                    res_df$log2FoldChange < 0)] <- "Downregulated"

#only including genes with padj
volcano_df <- res_df[!is.na(res_df$padj), ]

#limiting y axis to 50 for visualization 
volcano_df$log_padj <- pmin(-log10(volcano_df$padj), 50)

#plotting
volcano <- ggplot(volcano_df,
                  aes(x = log2FoldChange,
                      y = log_padj,
                      color = status)) +
    geom_point(alpha = 0.5, size = 1) +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed") +
scale_color_manual(values = c(
    "Downregulated" = "steelblue",
    "Not significant" = "grey70",
    "Upregulated" = "firebrick"
)) +
labs(
    x = "Log2 fold change",
    y = "-Log10 adjusted p-value",
    color = "Expression",
    caption = "Adjusted p-value significance capped at 50"
) +
    theme_classic()

#saving plot
ggsave(
    filename = "results/figures/volcano_plot.png",
    plot = volcano,
    width = 7,
    height = 6,
    dpi = 300
)

#session info
writeLines(
    capture.output(sessionInfo()),
    "results/03_session_info.txt"
)