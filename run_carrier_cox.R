# Usage (from this folder):
#   Rscript run_carrier_cox.R mutations.tsv clinical.tsv results.tsv [coding|missense|splice]
# mutations.tsv needs GPN-Star score columns (m447, p243, v100): your own, or added by score_mutations.py.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:4) stop("usage: Rscript run_carrier_cox.R mutations.tsv clinical.tsv results.tsv [coding|missense|splice]")

source("carrier_cox.R")
mutations <- read.delim(args[1], stringsAsFactors = FALSE)
clinical <- read.delim(args[2], stringsAsFactors = FALSE)
carriers <- mutations_to_carriers(mutations, clinical, if (length(args) == 4) args[4] else "coding")
res <- carrier_cox(carriers)
num <- vapply(res, is.numeric, logical(1))
res[num] <- lapply(res[num], signif, digits = 4)
write.table(res, args[3], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat(sprintf("%d carriers; %d gene-cancer pairs tested, %d at FDR < 0.05\n",
            nrow(carriers), nrow(res), sum(res$ACAT_FDR < 0.05)))
