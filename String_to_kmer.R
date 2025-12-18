string_to_kmer <- function(Dna, k) {
  j <- nchar(Dna)
  
  kmer <- character(0)
  for (i in 1:(j - k + 1)) {
    new_kmer <- substr(Dna, i, i + k - 1)
    kmer <- c(kmer, new_kmer)
  }
  return(kmer)
}

# Read input from file
input <- readLines("dataset_30153_3.txt")

# Parse k and Dna
k <- as.integer(input[1])
Dna <- gsub("\\s+", "", input[2])  # Clean whitespace/newlines

# Generate kmers
result <- string_to_kmer(Dna, k)

# Optional: sanity check
#cat("Expected:", nchar(Dna) - k + 1, " | Generated:", length(result), "\n")

# Write to file
writeLines(result, "kmer_output.txt")

# Print small sample
print(head(result, k))
