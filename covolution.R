convolution <- function(input, n){
  list <- c()
  for (i in 1:(n - 1)){
    for (j in (i + 1):n){
      k <- input[j] - input[i]
      if (k > 0){
        list <- c(list, k)
      }
    }
  }
  return(list)
}

# Example input
input <- "0 99 103 103 113 113 113 128 131 147 206 212 216 231 241 244 244 246 260 315 319 334 344 357 359 359 372 391 418 447 447 462 472 475 485 490 504 546 560 565 575 578 588 603 603 632 659 678 691 691 693 706 716 731 735 790 804 806 806 809 819 834 838 844 903 919 922 937 937 937 947 947 951 1050
"
input <- as.numeric(unlist(strsplit(input, " ")))
n <- length(input)
result <- convolution(input, n)
write(result, file = "output.txt")
