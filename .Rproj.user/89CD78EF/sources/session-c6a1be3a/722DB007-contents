linearSpectrum <- function(peptide, AAMass) {
  n <- nchar(peptide)
  prefixMass <- numeric(n + 1)
  prefixMass[1] <- 0
  
  for (i in 1:n) {
    aa <- substr(peptide, i, i)
    prefixMass[i + 1] <- prefixMass[i] + AAMass[[aa]]
  }
  
  spectrum <- c(0)
  
  for (i in 1:n) {
    for (j in (i + 1):(n + 1)) {
      mass <- prefixMass[j] - prefixMass[i]
      spectrum <- c(spectrum, mass)
    }
  }
  
  return(sort(spectrum))
}

# Amino acid mass table (define outside)
AAMass <- c(G=57, A=71, S=87, P=97, V=99, T=101, C=103, I=113, L=113, N=114, D=115, 
            K=128, Q=128, E=129, M=131, H=137, F=147, R=156, Y=163, W=186)

# Test call (also outside)
peptide <- "QCV"
result<-linearSpectrum(peptide, AAMass)

cat(result, file = "outputs.txt", sep = " ")
