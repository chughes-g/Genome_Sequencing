debruijn_graph <- function(kmers, k) {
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


parse_graph <- function(lines) {
  graph <- list()
  for (line in lines) {
    parts <- strsplit(line, ":")[[1]]
    if (length(parts) < 2) {
      # skip malformed line or continue to next iteration
      next
    }
    node <- trimws(parts[1])
    neighbors <- trimws(parts[2])
    
    if (nchar(neighbors) > 0) {
      graph[[node]] <- strsplit(neighbors, "\\s+")[[1]]
    } else {
      graph[[node]] <- character(0)
    }
  }
  
  # Add missing keys for nodes that only appear as neighbors
  all_neighbors <- unique(unlist(graph))
  for (n in all_neighbors) {
    if (!n %in% names(graph)) {
      graph[[n]] <- character(0)
    }
  }
  
  return(graph)
}


# Find Eulerian path in the graph
find_eulerian_path <- function(graph) {
  unused_edges <- lapply(graph, function(x) x)
  
  # Compute in-degree and out-degree for each node
  all_nodes <- unique(c(names(graph), unlist(graph)))
  in_deg <- setNames(rep(0, length(all_nodes)), all_nodes)
  out_deg <- setNames(rep(0, length(all_nodes)), all_nodes)
  
  for (node in names(graph)) {
    neighbors <- graph[[node]]
    out_deg[node] <- length(neighbors)
    for (n in neighbors) {
      in_deg[n] <- in_deg[n] + 1
    }
  }
  
  # Find the start node: out-degree = in-degree + 1
  start <- NULL
  for (node in all_nodes) {
    if (out_deg[node] == in_deg[node] + 1) {
      start <- node
      break
    }
  }
  
  # If no such node, start at any node with outgoing edges
  if (is.null(start)) {
    start <- names(graph)[which(sapply(unused_edges, length) > 0)[1]]
  }
  
  # Sanity check: Eulerian path conditions
  start_nodes <- sum(out_deg - in_deg == 1)
  end_nodes <- sum(in_deg - out_deg == 1)
  if (!((start_nodes == 1 && end_nodes == 1) || (start_nodes == 0 && end_nodes == 0))) {
    stop("Graph does not have an Eulerian path or cycle")
  }
  
  stack <- c(start)
  path <- character()
  
  while (length(stack) > 0) {
    current <- tail(stack, 1)
    if (length(unused_edges[[current]]) > 0) {
      next_node <- unused_edges[[current]][1]
      unused_edges[[current]] <- unused_edges[[current]][-1]
      stack <- c(stack, next_node)
    } else {
      path <- c(current, path)
      stack <- stack[-length(stack)]
    }
  }
  
  return(path)
}


reconstruct_genome_from_path <- function(path) {
  genome <- path[1]
  k_minus_1 <- nchar(path[1])
  for (i in 2:length(path)) {
    genome <- paste0(genome, substr(path[i], k_minus_1, k_minus_1))
  }
  return(genome)
}




# Read input from file
input <- readLines("input_1.txt")
k <- as.integer(input[1])
text <- strsplit(input[2], "\\s+")[[1]]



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

# Step 4: Write to fil
DB_graph <- output_lines
parsed_graph <- parse_graph (DB_graph)
kmers <- find_eulerian_path(parsed_graph)
result <- reconstruct_genome_from_path(kmers)

writeLines(result, "outputs.txt")



