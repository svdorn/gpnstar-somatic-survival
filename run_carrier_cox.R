# Usage (from this folder): Rscript run_carrier_cox.R carriers.tsv results.tsv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript run_carrier_cox.R carriers.tsv results.tsv")

source("carrier_cox.R")
carriers <- read.delim(args[1], stringsAsFactors = FALSE)
res <- carrier_cox(carriers)
num <- vapply(res, is.numeric, logical(1))
res[num] <- lapply(res[num], signif, digits = 4)
write.table(res, args[2], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat(sprintf("%d gene-cancer pairs tested, %d at FDR < 0.05\n", nrow(res), sum(res$ACAT_FDR < 0.05)))
