adjacency_list <- function(kmer_str) {
  kmers <- unlist(strsplit(kmer_str, "\\s+")) 
  k <- nchar(kmers[1])  # Get k-mer length
  
  graph <- list()
  for (kmer in kmers) {
    prefix <- substr(kmer, 1, k - 1)
    suffix <- substr(kmer, 2, k)
    
    if (is.null(graph[[prefix]])) {
      graph[[prefix]] <- c(suffix)
    } else {
      graph[[prefix]] <- c(graph[[prefix]], suffix)
    }
  }
  return(graph)
}

# Read input from file
input <- readLines("dataset_30184_8.txt")

graph <- adjacency_list(input)

# Format output
output_lines <- c()
for (node in sort(names(graph))) {
  neighbors <- sort(graph[[node]])
  line <- paste(node, ":", paste(neighbors, collapse = " "))
  output_lines <- c(output_lines, line)
}

writeLines(output_lines, "debrujin.txt")
