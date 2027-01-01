# Weights of laws by the package loo (GPL, run only) from the table of ln densities that scaling_law prints.
# Usage: Rscript weights.R OUTPUT_OF_SCALING_LAW
library(loo)
lines <- readLines(commandArgs(TRUE)[1])
first <- grep("^ln density of each device", lines)
rows <- lines[(first + 3):length(lines)]
rows <- rows[seq_len(which(!startsWith(rows, "|"))[1] - 1)]
p <- t(sapply(strsplit(rows, "|", fixed = TRUE), function(v) as.numeric(v[-(1:2)])))
p <- p[, colSums(is.na(p)) == 0]
set.seed(1)
print(round(rbind(stacking = as.numeric(stacking_weights(p)),
                  pseudo = as.numeric(pseudobma_weights(p, BB = TRUE, BB_n = 20000))), 3))
