# Linear spectrum for integer-mass peptide
linearSpectrum <- function(peptide) {
  prefixMass <- c(0, cumsum(peptide))
  spectrum <- c(0)
  n <- length(peptide)
  
  for (i in 1:n) {
    for (j in (i + 1):(n + 1)) {
      spectrum <- c(spectrum, prefixMass[j] - prefixMass[i])
    }
  }
  return(sort(spectrum))
}

# Cyclic spectrum for integer-mass peptide
cyclicSpectrum <- function(peptide) {
  n <- length(peptide)
  prefixMass <- c(0, cumsum(peptide))
  totalMass <- prefixMass[n + 1]
  spectrum <- c(0)
  
  for (i in 1:n) {
    for (j in (i + 1):(n + 1)) {
      mass <- prefixMass[j] - prefixMass[i]
      spectrum <- c(spectrum, mass)
      if (i > 1 && j <= n) {
        spectrum <- c(spectrum, totalMass - mass)
      }
    }
  }
  
  return(sort(spectrum))
}

# Score function using multiset comparison
scoring <- function(theoretical, experimental) {
  theo_counts <- table(theoretical)
  exp_counts <- table(experimental)
  
  masses <- intersect(as.numeric(names(theo_counts)), as.numeric(names(exp_counts)))
  score <- sum(pmin(theo_counts[as.character(masses)], exp_counts[as.character(masses)]))
  
  return(score)
}

# Expand each peptide by appending each mass from massList
expandPeptides <- function(peptides, massList) {
  newPeptides <- list()
  for (peptide in peptides) {
    for (mass in massList) {
      newPeptides <- append(newPeptides, list(c(peptide, mass)))
    }
  }
  return(newPeptides)
}

# Trim leaderboard to top N scoring peptides (including ties)
trim <- function(leaderboard, spectrum, N) {
  scores <- sapply(leaderboard, function(peptide) scoring(linearSpectrum(peptide), spectrum))
  sorted_indices <- order(scores, decreasing = TRUE)
  leaderboard <- leaderboard[sorted_indices]
  scores <- scores[sorted_indices]
  
  if (length(scores) <= N) return(leaderboard)
  
  cutoff <- scores[N]
  trimmed <- leaderboard[scores >= cutoff]
  return(trimmed)
}

# Leaderboard Cyclopeptide Sequencing main algorithm
LeaderboardCyclopeptideSequencing <- function(spectrum, N, massList) {
  leaderboard <- list(c())
  leaderPeptide <- c()
  parentMass <- max(spectrum)
  
  while (length(leaderboard) > 0) {
    leaderboard <- expandPeptides(leaderboard, massList)
    newLeaderboard <- list()
    
    for (peptide in leaderboard) {
      mass <- sum(peptide)
      if (mass == parentMass) {
        if (scoring(cyclicSpectrum(peptide), spectrum) > scoring(cyclicSpectrum(leaderPeptide), spectrum)) {
          leaderPeptide <- peptide
        }
      }
      if (mass <= parentMass) {
        newLeaderboard <- append(newLeaderboard, list(peptide))
      }
    }
    
    leaderboard <- trim(newLeaderboard, spectrum, N)
  }
  
  return(paste(leaderPeptide, collapse = "-"))
}

# === Example run ===
N <- 195
spectrum <- "0 87 87 99 99 101 101 113 113 113 114 128 128 128 128 129 131 137 137 147 147 156 156 156 200 200 200 212 215 216 227 232 236 241 243 243 250 256 256 257 260 284 284 284 284 287 303 314 328 329 330 337 337 340 344 344 355 356 359 369 383 388 388 397 397 412 412 412 431 434 440 443 443 451 456 457 466 468 475 484 484 484 487 496 510 511 525 530 535 539 540 540 544 544 571 580 580 585 588 597 598 609 612 612 613 615 624 624 631 639 640 643 653 667 668 670 672 681 691 696 713 716 726 727 727 737 740 744 752 752 754 767 768 771 771 771 778 780 780 781 814 824 825 828 828 840 844 865 868 869 872 872 880 880 883 885 891 896 899 908 915 917 927 927 927 939 941 952 953 967 970 986 993 997 1000 1000 1014 1014 1019 1021 1024 1027 1028 1028 1036 1040 1040 1064 1064 1067 1080 1081 1083 1101 1108 1115 1115 1123 1125 1127 1128 1139 1140 1142 1147 1149 1156 1156 1164 1168 1177 1195 1202 1211 1214 1220 1224 1227 1228 1229 1236 1236 1237 1255 1256 1267 1271 1276 1277 1277 1284 1284 1296 1303 1315 1324 1337 1342 1351 1351 1355 1356 1358 1358 1364 1364 1365 1367 1383 1383 1390 1395 1404 1412 1423 1431 1440 1445 1452 1452 1468 1470 1471 1471 1477 1477 1479 1480 1484 1484 1493 1498 1511 1520 1532 1539 1551 1551 1558 1558 1559 1564 1568 1579 1580 1598 1599 1599 1606 1607 1608 1611 1615 1621 1624 1633 1640 1658 1667 1671 1679 1679 1686 1688 1693 1695 1696 1707 1708 1710 1712 1720 1720 1727 1734 1752 1754 1755 1768 1771 1771 1795 1795 1799 1807 1807 1808 1811 1814 1816 1821 1821 1835 1835 1838 1842 1849 1865 1868 1882 1883 1894 1896 1908 1908 1908 1918 1920 1927 1936 1939 1944 1950 1952 1955 
1955 1963 1963 1966 1967 1970 1991 1995 2007 2007 2010 2011 2021 2054 2055 2055 2057 2064 2064 2064 2067 2068 2081 2083 2083 2091 2095 2098 2108 2108 2109 2119 2122 2139 2144 2154 2163 2165 2167 2168 2182 2192 2195 2196 2204 2211 2211 2220 2222 2223 2223 2226 2237 2238 2247 2250 2255 2255 2291 2291 2295 2295 2296 2300 2305 2310 2324 2325 2339 2348 2351 2351 2351 2360 2367 2369 2378 2379 2384 2392 2392 2395 2401 2404 2423 2423 2423 2438 2438 2447 2447 2452 2466 2476 2479 2480 2491 2491 2495 2498 2498 2505 2506 2507 2521 2532 2548 2551 2551 2551 2551 2575 2578 2579 2579 2585 2592 2592 2594 2599 2603 2608 2619 2620 2623 2635 2635 2635 2679 2679 2679 2688 2688 2698 2698 2704 2706 2707 2707 2707 2707 2721 2722 2722 2722 2734 2734 2736 2736 2748 2748 2835"
spectrum <- as.numeric(unlist(strsplit(spectrum, " ")))
massList <- c(57, 71, 87, 97, 99, 101, 103, 113, 114, 115, 128, 129, 131, 137, 147, 156, 163, 186)

result <- LeaderboardCyclopeptideSequencing(spectrum, N, massList)
cat(result, "\n")  
