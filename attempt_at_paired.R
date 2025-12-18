debruijn_graph_paired <- function(paired_kmers, k) {
  graph <- list()
  for (pair in paired_kmers) {
    parts <- strsplit(pair, "\\|")[[1]]
    prefix <- paste0(substr(parts[1], 1, k - 1), "|", substr(parts[2], 1, k - 1))
    suffix <- paste0(substr(parts[1], 2, k), "|", substr(parts[2], 2, k))
    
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




generate_all_eulerian_paths <- function(graph) {
  # Prepare edge counts for each node
  edge_count <- lapply(graph, length)
  
  # Compute in-degree and out-degree to find start nodes (same logic as before)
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
  
  # Candidate start nodes: out_deg == in_deg + 1 or any node with out_deg > 0
  start_nodes <- names(out_deg)[out_deg - in_deg == 1]
  if (length(start_nodes) == 0) {
    start_nodes <- names(out_deg)[out_deg > 0]
  }
  
  results <- list()
  
  dfs <- function(path, unused_edges) {
    current <- tail(path, 1)
    if (length(unused_edges[[current]]) == 0) {
      # No more edges from current node; save this path
      results[[length(results) + 1]] <<- path
      return()
    }
    
    # Explore each outgoing edge
    neighbors <- unused_edges[[current]]
    for (i in seq_along(neighbors)) {
      next_node <- neighbors[i]
      # Remove edge i temporarily
      new_unused_edges <- unused_edges
      new_unused_edges[[current]] <- new_unused_edges[[current]][-i]
      
      dfs(c(path, next_node), new_unused_edges)
    }
  }
  
  # Run DFS from each candidate start node
  for (start in start_nodes) {
    dfs(c(start), graph)
  }
  
  return(results)
}

# Try all Eulerian paths and reconstruct genome
try_all_paths <- function(graph, k, d) {
  all_paths <- generate_all_eulerian_paths(graph)
  cat("Total paths found:", length(all_paths), "\n")
  
  for (path in all_paths) {
    result <- tryCatch({
      reconstruct_genome_from_paired_path(path, k, d)
    }, error = function(e) NULL)
    
    if (!is.null(result)) {
      cat("Valid genome found!\n")
      return(list(path = path, genome = result))
    }
  }
  stop("No valid genome found for given k and d")
}


# Function to build string from list of k-mers (normal de Bruijn walk)
string_spelled_by_patterns <- function(patterns, k) {
  prefix_string <- patterns[1]
  for (i in 2:length(patterns)) {
    prefix_string <- paste0(prefix_string, substr(patterns[i], k, k))
  }
  return(prefix_string)
}

reconstruct_genome_from_paired_path <- function(path, k, d) {
  # Split pairs into left and right parts
  left_parts <- sapply(strsplit(path, "\\|"), function(x) x[1])
  right_parts <- sapply(strsplit(path, "\\|"), function(x) x[2])
  
  # Build prefix and suffix strings separately
  prefix_string <- string_spelled_by_patterns(left_parts, k)
  suffix_string <- string_spelled_by_patterns(right_parts, k)
  
  # Validate overlaps based on pseudocode
  for (i in (k + d + 1):nchar(prefix_string)) {
    if (substr(prefix_string, i, i) != substr(suffix_string, i - k - d, i - k - d)) {
      stop("There is no string spelled by the gapped patterns: prefix and suffix mismatch")
    }
  }
  
  # Concatenate prefix string with last k+d symbols of suffix string
  result <- paste0(prefix_string, substr(suffix_string, nchar(suffix_string) - k - d + 1, nchar(suffix_string)))
  return(result)
}



# Read input
input <- readLines("input_1.txt")
header <- strsplit(input[1], " ")[[1]]
k <- as.integer(header[1])
d <- as.integer(header[2])
paired_kmers <- strsplit(input[2], "\\s+")[[1]]

# Build graph
graph <- debruijn_graph_paired(paired_kmers, k)

# Convert to adjacency list format for parsing
output_lines <- c()
for (node in sort(names(graph))) {
  neighbors <- graph[[node]]
  if (!is.null(neighbors)) {
    line <- paste(node, ":", paste(neighbors, collapse = " "))
    output_lines <- c(output_lines, line)
  }
}

parsed_graph <- parse_graph(output_lines)
res <- try_all_paths(parsed_graph, k, d)  # run all Eulerian paths and reconstruct genome
result <- res$genome                       # extract genome string
writeLines(result, "outputs.txt")         # write output
