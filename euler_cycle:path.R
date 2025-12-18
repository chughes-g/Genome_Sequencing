# Parse adjacency list from text lines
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

# Main execution
lines <- readLines("dataset_30187_6.txt")
lines <- lines[nzchar(lines)]  # remove empty lines
graph <- parse_graph(lines)
result <- find_eulerian_path(graph)

# Output result as space-separated node sequence
cat(paste(result, collapse = " "), "\n")
