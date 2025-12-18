library(tidyverse)

adjacency_list<-function(kmers) {
  k <- nchar(kmers[1])
  graph <- list()
  for (i in seq_along(kmers)) {
  kmer_str <- as.character(kmers[i])
    suffix <- substr(kmers [i], 2, k)
    string <- NULL
    for (j in seq_along(kmers)){
    prefix <- substr(kmers[j], 1, k-1)
    if ( i != j && suffix == prefix) {
      new <- kmers[[j]]
      string <- c (string, new)
    }
   
  }
    graph[[kmers[i]]] <- string
  }
  return (graph)
}
    

  
  

# === Run ===

# Step 1: Read and clean input
kmers <- read_lines("dataset_30182_10.txt") %>%
  str_split(" ") %>%     # split by spaces
  unlist() %>%           # flatten list into vector
  str_trim()             # clean up any extra spaces
#print(adjacency_list(kmers))
# Step 2: Call the function
result <- adjacency_list(kmers)

# Step 3: Format the output
# Step 3: Format the output
output_lines <- c()  # initialize empty vector

for (kmer in names(result)) {
  neighbors <- result[[kmer]]
  if (!is.null(neighbors)) {
    line <- paste(kmer, ":", paste(neighbors, collapse = " "))
    output_lines <- c(output_lines, line)
  }
}

# Step 4: Write to file
writeLines(output_lines, "adjacency_list.txt")


