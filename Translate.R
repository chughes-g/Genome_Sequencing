# Translate RNA to amino acid sequence
translation <- function(string, codon_array) {
  k <- nchar(string)
  sequence <- c()
  
  for (i in seq(1, k - 2, by = 3)) {
    codon_RNA <- substr(string, i, i + 2)
    
    # Find the matching amino acid
    match <- codon_array$AminoAcid[codon_array$codon == codon_RNA]
    
    if (length(match) == 0 || is.na(match)) {
      break  # Stop if codon is unknown or a stop codon
    } else if (match == "STOP") {
      break  # Optional: handle explicit "STOP" codon
    } else {
      sequence <- c(sequence, match)  # Append amino acid
    }
  }
  
  return(paste(sequence, collapse = ""))
}

codon_array <- read.table("RNA_codon_table_1.txt",  
                          header = FALSE, 
                          stringsAsFactors = FALSE, 
                          fill = TRUE, 
                          na.strings = "")
colnames(codon_array) <- c ("codon", "AminoAcid")
#RNA <- readLines("input_1.txt")
RNA<-"CCGAGGACCGAAAUCAAC"
result <- translation(RNA, codon_array)
print(result)
  