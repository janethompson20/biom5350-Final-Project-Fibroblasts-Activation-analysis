### Automatically download 6 RNA-seq files and two H3K27ac bigWig files from GEO

###Downloading RNA-seq data (GEONNNNN)
##Creating directory
raw_dir <- "data/raw" #defining directory
dir.create(raw_dir, recursive = T, showWarnings = F) #creating directory if it doesn't exist 
dir.exists(raw_dir) #verify (returns TRUE if directory is present)

##Defining RNA-seq samples
#Define RNA-seq sample metadata
samples <- data.frame(
    accession = paste0("GSM", 9176710:9176715), 
    condition = rep(c("Unactivated", "Activated"), each = 3),
    replicate = rep(1:3, times = 2))

print(samples)

##Constructing filenames
samples$filename <- paste0(
    samples$accession, "_WT_",
    samples$condition, "_Rep",
    samples$replicate, "_abundance.tsv.gz")

print(samples$filename)

##Contruct URLs
# Define GEO base URL
base_url <- "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9176nnn/"

# Construct download URLs
samples$url <- paste0(
    base_url,
    samples$accession,
    "/suppl/",
    samples$filename)

# Define local destination paths
samples$filepath <- file.path(raw_dir, samples$filename) #combines directory and filenames 

print(samples$url)
print(samples$filepath)

##Download RNA-seq files if they do not already exist
for (i in seq_len(nrow(samples))) {
    if (!file.exists(samples$filepath[i])) {
        download.file(
            url = samples$url[i],
            destfile = samples$filepath[i],
            mode = "wb")
    } else {
        message("Skipping existing file: ", samples$filename[i])
    }
}

##Verifying RNA-seq content
# Inspect column names in each RNA-seq file
for (file in samples$filepath) {
    print(basename(file)) #extracts file name from full path
    print(colnames(read.delim(file, nrows = 1))) #read.delim decompressed files - no need to use gunzip
}


###Downloading H3K27ac ChIP-seq data (GSE305411)
##Defining ChIP-seq files
# Define ChIP-seq metadata
chip_samples <- data.frame(
    condition = c("Unactivated", "Activated")) #BigWig files are merged replicates so you only need one file per condition

chip_samples$filename <- paste0(
    "GSE305411_WT_",
    chip_samples$condition,
    "_H3K27ac_RepsMerged_CPM.bw")

print(chip_samples)

##Constructing URLs
# Define GEO series supplementary directory
chip_base_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305411/suppl/"

# Construct download URLs
chip_samples$url <- paste0(
    chip_base_url,
    chip_samples$filename
)

# Define local destination paths
chip_samples$filepath <- file.path(raw_dir, chip_samples$filename)

print(chip_samples$url)
print(chip_samples$filepath)

##Download the ChIP-seq files if they do not exist 
for (i in seq_len(nrow(chip_samples))) {
    if (!file.exists(chip_samples$filepath[i])) {
        download.file(
            url = chip_samples$url[i],
            destfile = chip_samples$filepath[i],
            mode = "wb"
        )
    } else {
        message("Skipping existing file: ", chip_samples$filename[i])
    }
}

##Saving sample metadata 
#saves RNA-seq metadata for use in scripts
write.table(
    samples,
    "data/metadata/rnaseq_samples.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

#saving ChIP-seq sample metadata
write.table(
    chip_samples,
    "data/metadata/chipseq_samples.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)