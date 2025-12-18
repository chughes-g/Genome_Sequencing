library(gtools)  # for permutations/combinations
de_bruijn <- function(k) {
  alphabet <- c("0", "1")
  
  # Build nodes: all (k-1)-mers
  nodes <- apply(expand.grid(rep(list(alphabet), k-1)), 1, paste0, collapse = "")
  
  # Build adjacency list
  graph <- list()
  for (node in nodes) {
    graph[[node]] <- c(paste0(substring(node, 2, k-1), "0"),
                       paste0(substring(node, 2, k-1), "1"))
  }
  
  # Eulerian cycle using Hierholzer's algorithm
  find_eulerian_cycle <- function(graph) {
    stack <- c(nodes[1])
    path <- character()
    
    while (length(stack) > 0) {
      u <- tail(stack, 1)
      if (length(graph[[u]]) > 0) {
        v <- graph[[u]][1]
        graph[[u]] <- graph[[u]][-1]
        stack <- c(stack, v)
      } else {
        path <- c(path, u)
        stack <- head(stack, -1)
      }
    }
    rev(path)
  }
  
  cycle <- find_eulerian_cycle(graph)
  
  # Reconstruct string from cycle nodes
  result <- cycle[1]
  for (i in 2:length(cycle)) {
    result <- paste0(result, substring(cycle[i], nchar(cycle[i]), nchar(cycle[i])))
  }
  
  # Trim to length 2^k (since the string is circular)
  substr(result, 1, 2^k)
}


k <- 9
cat(de_bruijn(k), "\n")

