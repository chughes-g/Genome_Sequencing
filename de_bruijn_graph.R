debruijn_graph <- function(text, k) {
  kmers <- character(0)
  n <- nchar(text)
  
  # Step 1: Generate all k-mers
  for (i in 1:(n - k + 1)) {
    kmers <- c(kmers, substr(text, i, i + k - 1))
  }
  
  # Step 2: Build the graph using prefix and suffix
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
input <- readLines("input_1.txt")
k <- as.integer(input[1])
text <- gsub("\\s+", "", input[2])

# Build graph
graph <- debruijn_graph(text, k)
output_lines <- c()  # initialize empty vector

for (Dna in sort(names(graph))) {
  neighbors <- graph[[Dna]]
  if (!is.null(neighbors)) {
    line <- paste(Dna, ":", paste(neighbors, collapse = " "))
    output_lines <- c(output_lines, line)
  }
}

# Step 4: Write to file
writeLines(output_lines, "adjacency_list.txt")

