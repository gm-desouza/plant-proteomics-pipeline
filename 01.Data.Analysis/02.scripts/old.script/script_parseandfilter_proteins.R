#instalando biostrings package
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("Biostrings")

# Load required library
library(Biostrings)

# Step 1: Define your directories
# Database directory
setwd("C:/Users/Guilherme/Desktop/Doutorado_ESALQ-USP/Diretorio_processamento")

# Step 2: Define file paths
# Full path to the original FASTA file
fasta_file <- "Egrandis.fasta"  # Replace with the actual file name
# Full path to your protein list file (assuming it's a text file with one accession per line)
protein_list_file <- "eggnog1.txt"  # Replace with the actual file name

# Step 3: Read the original FASTA file
fasta_sequences <- readAAStringSet(fasta_file)

# Step 4: Load your identified protein accessions
# Assuming the protein list is a text file with one accession per line
identified_accessions <- readLines("eggnog1.txt")
head(identified_accessions)

# Step 5: Filter the sequences based on the accessions
# Extract the headers from the FASTA file
headers <- names(fasta_sequences)

# Check if any header contains one of the identified accessions
matching_indices <- sapply(identified_accessions, function(accession) {
  grep(paste0("\\b", accession, "\\b"), headers)
})
matching_indices <- unique(unlist(matching_indices))

# Subset the FASTA sequences
filtered_sequences <- fasta_sequences[matching_indices]

# Step 6: Write the filtered sequences to a new FASTA file
# Define the output file path
output_file <- file.path(protein_list_dir, "cloroplasto_one.fasta")
writeXStringSet(filtered_sequences, filepath = output_file)

# Inform the user
cat("Filtered FASTA file created with", length(filtered_sequences), "sequences:", output_file, "\n")
