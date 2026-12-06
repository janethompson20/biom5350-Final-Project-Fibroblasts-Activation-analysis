###Script which runs all code to produce the figure of merit
# Define scripts in execution order
scripts <- c(
    "01_download_data.R",
    "02_build_annotation.R",
    "03_rnaseq_deseq2.R",
    "04_define_promoters.R",
    "05_quantify_H3k27ac.R",
    "06_integrate_data.R",
    "07_gene_sets.R",
    "08_statistics.R",
    "09_make_figures.R"
)

# Construct relative file paths
script_paths <- file.path("scripts", scripts)

# Verify all scripts exist
stopifnot(all(file.exists(script_paths)))

print(script_paths)

#Verification of successful run - list of files that indicate each step has been completed successfully
expected_outputs <- list(
    "01_download_data.R" = c(
        "data/metadata/rnaseq_samples.tsv",
        "data/metadata/chipseq_samples.tsv"
    ),
    "02_build_annotation.R" = c(
        "data/metadata/tx2gene.tsv",
        "data/metadata/gene_annotation.tsv"
    ),
    "03_rnaseq_deseq2.R" = c(
        "data/processed/dds.rds",
        "results/tables/deseq2_results.tsv",
        "results/figures/PCA_VST.png",
        "results/figures/volcano_plot.png"
    ),
    "04_define_promoters.R" = c(
        "data/processed/promoter_ranges.rds",
        "data/metadata/promoter_ranges.tsv"
    ),
    "05_quantify_H3k27ac.R" = c(
        "data/processed/h3k27ac_results.rds",
        "results/tables/h3k27ac_results.tsv"
    ),
    "06_integrate_data.R" = c(
        "data/processed/integrated_results.rds",
        "results/tables/integrated_results.tsv"
    ),
    "07_gene_sets.R" = "data/metadata/fibrosis_gene_sets.tsv",
    "08_statistics.R" = c(
        "results/tables/correlation_results.tsv",
        "data/processed/null_distributions.rds"
    ),
    "09_make_figures.R" = c(
        "results/figures/overall_scatterplot.png",
        "results/figures/fibrosis_scatterplot.png",
        "results/figures/individual_scatterplots.png",
        "results/figures/fibrosis_null_distribution.png"
    )
)

#Executing scripts sequentially
directories <- c(
    "data/raw",
    "data/metadata",
    "data/processed",
    "results/tables",
    "results/figures"
)

for (directory in directories) {
    dir.create(directory,
               recursive = TRUE,
               showWarnings = FALSE)
}

force_rerun <- "--force" %in% commandArgs(trailingOnly = TRUE)
rerun_downstream <- force_rerun

for (script in script_paths) {

    outputs <- expected_outputs[[basename(script)]]
    complete <- all(file.exists(outputs))
  
  if (basename(script) == "01_download_data.R" && complete) {

    rna_samples <- read.delim("data/metadata/rnaseq_samples.tsv")
    chip_samples <- read.delim("data/metadata/chipseq_samples.tsv")

    raw_files <- c(rna_samples$filepath, chip_samples$filepath)

    complete <- length(raw_files) == 8 &&
                all(file.exists(raw_files))
}

    if (complete && !rerun_downstream) {
        message("Skipping: ", script)
        next
    }

    message("Running: ", script)

    status <- system2("Rscript", script)

    if (status != 0) {
        stop("Pipeline failed at: ", script)
    }

    rerun_downstream <- TRUE
}

message("Pipeline completed successfully.")

#recording package versions
writeLines(
    capture.output(sessionInfo()),
    "results/session_info.txt"
)

