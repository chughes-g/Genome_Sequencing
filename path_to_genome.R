library(tidyverse)

path_to_genome <- function(kmers) {
  k <- nchar(kmers[1])
  unused <- kmers
  contigs <- list()
  
  # Build contigs by extension
  while (length(unused) > 0) {
    current <- unused[1]
    unused <- unused[-1]
    
    repeat {
      match_found <- FALSE
      suffix <- substr(current, nchar(current) - (k - 2), nchar(current))
      for (j in seq_along(unused)) {
        prefix <- substr(unused[j], 1, k - 1)
        if (suffix == prefix) {
          current <- paste0(current, substr(unused[j], k, k))
          unused <- unused[-j]
          match_found <- TRUE
          break
        }
      }
      if (!match_found) break
    }
    
    contigs <- append(contigs, list(current))
  }
  
  # Merge contigs based on k-1 overlap
  repeat {
    merge_made <- FALSE
    new_contigs <- list()
    used_indices <- integer(0)
    
    for (i in seq_along(contigs)) {
      if (i %in% used_indices) next
      merged <- FALSE
      contig_i <- contigs[[i]]
      suffix_i <- substr(contig_i, nchar(contig_i) - (k - 2), nchar(contig_i))
      
      for (j in seq_along(contigs)) {
        if (i == j || j %in% used_indices) next
        contig_j <- contigs[[j]]
        prefix_j <- substr(contig_j, 1, k - 1)
        
        if (suffix_i == prefix_j) {
          merged_string <- paste0(contig_i, substr(contig_j, k, nchar(contig_j)))
          new_contigs <- append(new_contigs, list(merged_string))
          used_indices <- c(used_indices, i, j)
          merged <- TRUE
          merge_made <- TRUE
          break
        }
      }
      
      if (!merged) {
        new_contigs <- append(new_contigs, list(contig_i))
        used_indices <- c(used_indices, i)
      }
    }
    
    contigs <- new_contigs
    if (!merge_made) break
  }
  
  return(contigs)
}

# === Run ===

# Step 1: Read and clean input
kmers <- read_lines("dataset_30187_7.txt") %>%
  str_split(" ") %>%     # split by spaces
  unlist() %>%           # flatten list into vector
  str_trim()             # clean up any extra spaces


# Step 2: Call the function
result <- path_to_genome(kmers)

# Step 3: Save result
final_genome <- paste(result, collapse = "")  # combine contigs (should just be 1)
writeLines(final_genome, "string.txt")
