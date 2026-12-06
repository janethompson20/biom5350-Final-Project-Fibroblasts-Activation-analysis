###making figuressss!!!
#loading libraries and data
library(ggplot2)
library(ggrepel)
library(patchwork)

integrated_df <- read.delim("results/tables/integrated_results.tsv")

gene_sets <- read.delim("data/metadata/fibrosis_gene_sets.tsv")

correlation_results <- read.delim("results/tables/correlation_results.tsv")

all_null <- readRDS("data/processed/null_distributions.rds")

#----------------------------------------------------------------------------------------

# Extract combined fibrosis-associated genes
fibrosis_ids <- gene_sets$ensembl_gene[
    gene_sets$analysis_set == "COMBINED_FIBROSIS"
]

fibrosis_df <- integrated_df[
    integrated_df$gene_id %in% fibrosis_ids, ]

# Calculate overall correlation
overall_rho <- cor(
    integrated_df$h3k27ac_log2FC,
    integrated_df$log2FoldChange,
    method = "spearman"
)

# Retrieve previously calculated fibrosis statistics
fibrosis_stats <- subset(
    correlation_results,
    gene_set == "COMBINED_FIBROSIS"
)

### generating all genes combined + all fibrosis gene set scatter plots
label_genes <- c(
    "ACTA2", "COL1A1", "FN1", "TGFB1", "CCN2",
    "ELN", "ADAM12", "PPARG", "COMP", "CILP"
)

label_df <- fibrosis_df[
    fibrosis_df$gene_name %in% label_genes, ]

overall_scatterplot <- ggplot(
    integrated_df,
    aes(x = h3k27ac_log2FC, y = log2FoldChange)
) +
    geom_point(alpha = 0.08, size = 0.6) +
    geom_point(
        data = fibrosis_df,
        color = "firebrick",
        alpha = 0.6,
        size = 1
    ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_text_repel(
        data = label_df,
        aes(x = h3k27ac_log2FC,
            y = log2FoldChange,
            label = gene_name),
        size = 3,
        box.padding = 0.5,
        point.padding = 0.3,
        max.overlaps = Inf,
        seed = 123
    ) +
    labs(
        title = "All eligible genes",
        subtitle = paste0("Spearman rho = ",
                          round(overall_rho, 3),
                          "; n = ", nrow(integrated_df)),
        x = "H3K27ac log2 fold change",
        y = "RNA-seq log2 fold change"
    ) +
    theme_classic()


fibrosis_plot <- ggplot(
    fibrosis_df,
    aes(x = h3k27ac_log2FC, y = log2FoldChange)
) +
    geom_point(color = "firebrick", alpha = 0.7, size = 1.4) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    labs(
        title = "Combined fibrosis-associated genes",
        subtitle = paste0("Spearman rho = ",
                          round(as.numeric(fibrosis_stats$observed_rho), 3),
                          "; n = ", nrow(fibrosis_df),
                          "; empirical p = ", signif(fibrosis_stats$empirical_p, 3)),
        x = "H3K27ac log2 fold change",
        y = "RNA-seq log2 fold change"
    ) +
    theme_classic()

fibrosis_scatterplot <- fibrosis_plot +
    geom_text_repel(
        data = label_df,
        aes(label = gene_name),
        size = 3,
        box.padding = 0.5,
        point.padding = 0.3,
        max.overlaps = Inf,
        seed = 123
    )

x_limits <- range(integrated_df$h3k27ac_log2FC)
y_limits <- range(integrated_df$log2FoldChange)

overall_scatterplot <- overall_scatterplot +
    coord_cartesian(xlim = x_limits, ylim = y_limits)

fibrosis_scatterplot <- fibrosis_scatterplot +
    coord_cartesian(xlim = x_limits, ylim = y_limits)

#----------------------------------------------------------------------------------------
###Generating individual fibrosis gene set scatter plot figure 

individual_membership <- subset(
    gene_sets,
    analysis_set != "COMBINED_FIBROSIS"
)

individual_df <- merge(
    individual_membership,
    integrated_df,
    by.x = "ensembl_gene",
    by.y = "gene_id"
)

set_labels <- c(
    "ECM_REMODELING" = "ECM\nremodeling",
    "GOBP_COLLAGEN_FIBRIL_ORGANIZATION" = "Collagen\norganization",
    "GOBP_RESPONSE_TO_TRANSFORMING_GROWTH_FACTOR_BETA" = "Response to\nTGF-beta",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION" = "EMT",
    "HALLMARK_TGF_BETA_SIGNALING" = "TGF-beta\nsignaling"
)

individual_scatterplots <- ggplot(
    individual_df,
    aes(x = h3k27ac_log2FC, y = log2FoldChange)
) +
    geom_point(color = "firebrick", alpha = 0.7, size = 1) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    facet_wrap(
        ~ analysis_set,
        ncol = 3,
        labeller = labeller(analysis_set = set_labels)
    ) +
    theme_classic() +
    theme(
        strip.background = element_rect(fill = "grey95", color = "black"),
        strip.text = element_text(face = "bold", size = 10),
        aspect.ratio = 0.75
    )

# Extract individual gene-set statistics
panel_stats <- subset(
    correlation_results,
    gene_set != "COMBINED_FIBROSIS"
)

panel_stats$analysis_set <- panel_stats$gene_set

# Construct statistical labels
panel_stats$label <- paste0(
    "rho = ", round(panel_stats$observed_rho, 3),
    "\nn = ", panel_stats$n_genes,
    "\nFDR = ", signif(panel_stats$padj, 2)
)

# Add statistics to each panel
individual_scatterplots <- individual_scatterplots +
    geom_text(
        data = panel_stats,
        aes(x = -Inf, y = Inf, label = label),
        inherit.aes = FALSE,
        hjust = -0.1,
        vjust = 1.2,
        size = 3.5
    )

#--------------------------------------------------------------------------
###Random distribution plot 
# Extract combined fibrosis null distribution
null_df <- data.frame(
    random_rho = all_null[["COMBINED_FIBROSIS"]]
)

# Get histogram counts so we can place the red-line label nicely
hist_info <- hist(null_df$random_rho, breaks = 50, plot = FALSE)
label_y <- max(hist_info$counts) * 0.92

null_plot <- ggplot(null_df, aes(x = random_rho)) +
    geom_histogram(
        bins = 50,
        fill = "grey70",
        color = "white"
    ) +
    geom_vline(
        xintercept = fibrosis_stats$observed_rho,
        color = "firebrick",
        linewidth = 1
    ) +
    geom_vline(
        xintercept = fibrosis_stats$null_mean,
        linetype = "dashed"
    ) +
    scale_y_continuous(
        expand = expansion(mult = c(0, 0.05))
    ) +
    labs(
        title = "Combined fibrosis gene-set randomization",
        subtitle = paste0(
            "Empirical p = ",
            signif(fibrosis_stats$empirical_p, 3)
        ),
        x = "Spearman correlation",
        y = "Frequency"
    ) +
    theme_classic()

#--------------------------------------------------------------------------
###making combined figure

combined_figure <- wrap_plots(
    A = overall_scatterplot,
    B = null_plot,
    C = fibrosis_scatterplot,
    D = individual_scatterplots,
    design = "ABC
              DDD",
    heights = c(1, 1.7)
) +
    plot_annotation(tag_levels = "A") &
    theme(
        plot.tag = element_text(face = "bold", size = 16)
    )

#--------------------------------------------------------------------------
#saving figures

ggsave("results/figures/overall_scatterplot.png",
       overall_scatterplot,
       width = 7, height = 6, dpi = 300)

ggsave("results/figures/fibrosis_scatterplot.png",
       fibrosis_scatterplot,
       width = 7, height = 6, dpi = 300)

ggsave("results/figures/individual_scatterplots.png",
       individual_scatterplots,
       width = 12, height = 8, dpi = 300)

ggsave(
    "results/figures/fibrosis_null_distribution.png",
    plot = null_plot,
    width = 7, height = 5, dpi = 300
)

ggsave(
    "results/figures/combined_figure.png",
    plot = combined_figure,
    width = 16,
    height = 12,
    dpi = 300
)

#session info
writeLines(
    capture.output(sessionInfo()),
    "results/09_session_info.txt"
)
