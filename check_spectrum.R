#cyclopeptide sequencing input- spectrum output possible spectrum
mass_peptide <- function(peptide){
  return(sum(peptide))
}
ParentMass<- function(spectrum){
  maximum_mass <- max(spectrum)
  return (maximum_mass)
}
Expand <- function(peptides,AAMass) {
  # Use only the unique integer masses (not letters)
  mass_values <- unique(AAMass)
  
  new_peptides <- list()
  
  for (peptide in peptides) {
    for (mass in mass_values) {
      # Append the mass to the current peptide
      new_peptide <- c(peptide, mass)
      # Add to the new peptide list
      new_peptides <- append(new_peptides, list(new_peptide))
    }
  }
  
  return(new_peptides)
}

linearSpectrum <- function(peptide) {
  n <- length(peptide)
  prefixMass <- c(0, cumsum(peptide))
  spectrum <- c(0)
  
  for (i in 1:n) {
    for (j in (i+1):(n+1)) {
      mass <- prefixMass[j] - prefixMass[i]
      spectrum <- c(spectrum, mass)
    }
  }
  
  return(sort(spectrum))
}

cyclicSpectrum <- function(peptide) {
  n <- length(peptide)
  peptideMass <- sum(peptide)
  prefixMass <- c(0, cumsum(peptide))
  spectrum <- c(0)
  
  for (i in 1:n) {
    for (j in (i+1):(n+1)) {
      spectrum <- c(spectrum, prefixMass[j] - prefixMass[i])
      if (i > 1 && j <= n) {
        # Cyclic part
        spectrum <- c(spectrum, peptideMass - (prefixMass[j] - prefixMass[i]))
      }
    }
  }
  
  return(sort(spectrum))
}
is_consistent <- function(peptide, spectrum) {
  lin_spec <- linearSpectrum(peptide)
  lin_table <- table(lin_spec)
  spec_table <- table(spectrum)
  
  for (mass in names(lin_table)) {
    if (!(mass %in% names(spec_table)) || lin_table[[mass]] > spec_table[[mass]]) {
      return(FALSE)
    }
  }
  return(TRUE)
}

CyclopeptideSequencing <- function(spectrum, AAMass) {
  parent_mass <- max(spectrum)
  peptides <- list(c())
  final_peptides <- list()
  
  while (length(peptides) > 0) {
    peptides <- Expand(peptides, AAMass)
    next_round <- list()
    
    for (peptide in peptides) {
      pep_mass <- mass_peptide(peptide)
      
      if (pep_mass == parent_mass) {
        if (identical(cyclicSpectrum(peptide), sort(spectrum))) {
          final_peptides <- append(final_peptides, list(peptide))
        }
        # Do not include this peptide for expansion
      } else if (is_consistent(peptide, spectrum)) {
        next_round <- append(next_round, list(peptide))
      }
    }
    
    peptides <- next_round
  }
  
  return(final_peptides)
}

format_peptides <- function(peptides) {
  sapply(peptides, function(p) paste(p, collapse = "-"))
}

score_peptides <- function(peptides){
  
}
# Amino acid mass table (define outside)
AAMass <- c(57, 71, 87, 97, 99, 101, 103, 113, 114, 115, 128, 129, 131, 137, 147, 156, 163, 186)
input <- as.numeric(unlist(strsplit("0 71 71 87 97 99 103 114 137 142 147 147 186 200 201 208 211 218 240 246 279 289 294 298 300 311 314 333 337 365 382 393 397 401 408 426 436 447 451 464 479 480 500 522 529 535 538 544 551 573 593 594 609 622 626 637 647 665 672 676 680 691 708 736 740 759 762 773 775 779 784 794 827 833 855 862 865 872 873 887 926 926 931 936 959 970 974 976 986 1002 1002 1073", " ")))

results <- CyclopeptideSequencing(input, AAMass)
formatted <- format_peptides(results)
cat(formatted, sep = " ")
