cyclicSpectrum <- function(peptide, AAMass) {
  n <- nchar(peptide)
  
  # Build vector of amino acid masses
  masses <- numeric(n)
  for (i in 1:n) {
    aa <- substr(peptide, i, i)
    masses[i] <- AAMass[[aa]]
  }
  
  # Compute prefix sums (prefixMass)
  prefixMass <- c(0, cumsum(masses))
  peptideMass <- prefixMass[n + 1]
  
  spectrum <- c(0)
  
  # For each subpeptide length l (1 to n-1)
  for (l in 1:(n - 1)) {
    # For each start position i (1 to n)
    for (i in 1:n) {
      # Calculate end position j with wrap-around using modulo
      j <- (i + l - 1) %% n
      if (j == 0) j <- n  # adjust zero to n for R indexing
      
      if (j >= i) {
        # Subpeptide does NOT wrap around the end
        subMass <- prefixMass[j + 1] - prefixMass[i]
      } else {
        # Subpeptide wraps around the end
        subMass <- peptideMass - (prefixMass[i] - prefixMass[j + 1])
      }
      
      spectrum <- c(spectrum, subMass)
    }
  }
  
  # Add the mass of the entire peptide
  spectrum <- c(spectrum, peptideMass)
  
  return(sort(spectrum))
}

# Amino acid mass table (define outside)
AAMass <- c(G=57, A=71, S=87, P=97, V=99, T=101, C=103, I=113, L=113, N=114, D=115, 
            K=128, Q=128, E=129, M=131, H=137, F=147, R=156, Y=163, W=186)

# Test call (also outside)
peptide <- "MTAL"
result<-cyclicSpectrum(peptide, AAMass)

cat(result, file = "outputs.txt", sep = " ")
