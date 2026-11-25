# Usage (from this folder):
#   Rscript run_carrier_cox.R mutations.tsv clinical.tsv results.tsv
#           [--set coding|missense|splice] [--covariates COL,COL] [--strata COL,COL] [--fdr-by COL,COL]
# mutations.tsv needs GPN-Star score columns (m447, p243, v100): your own, or added by score_mutations.py.
# It can be a MAF (Tumor_Sample_Barcode, Hugo_Symbol, Variant_Classification).
# --covariates / --strata take comma-separated column names from clinical.tsv; variant_class (created from
# the mutations) can also be used. --fdr-by takes columns with one value per gene-cancer pair (e.g. cancer)
# and computes the FDR separately within each group. Default: no covariates or strata, FDR over all pairs.
# The paper used
#   --covariates age,sex --strata center,variant_class --fdr-by cancer
args <- commandArgs(trailingOnly = TRUE)
opt <- list(set = "coding", covariates = "none", strata = "none", "fdr-by" = "none")
files <- character(0)
i <- 1
while (i <= length(args)) {
  if (startsWith(args[i], "--")) {
    key <- sub("^--", "", args[i])
    if (!key %in% names(opt) || i == length(args)) stop("unknown or incomplete option: ", args[i])
    opt[[key]] <- args[i + 1]
    i <- i + 2
  } else {
    files <- c(files, args[i])
    i <- i + 1
  }
}
if (length(files) != 3) stop("usage: Rscript run_carrier_cox.R mutations.tsv clinical.tsv results.tsv [options]")
cols <- function(x) if (x %in% c("", "none")) character(0) else trimws(strsplit(x, ",")[[1]])

source("carrier_cox.R")
read_tsv <- function(f) {   # skips leading "#" lines, e.g. a MAF's "#version" header
  top <- readLines(f, n = 100)
  read.delim(f, skip = match(FALSE, startsWith(top, "#"), nomatch = 1) - 1, stringsAsFactors = FALSE,
             check.names = FALSE)
}
mutations <- read_tsv(files[1])
clinical <- read_tsv(files[2])
carriers <- mutations_to_carriers(mutations, clinical, opt$set)
res <- carrier_cox(carriers, covariates = cols(opt$covariates), strata = cols(opt$strata),
                   fdr_by = cols(opt[["fdr-by"]]))
num <- vapply(res, is.numeric, logical(1)) & !names(res) %in% c("n_carriers", "n_deaths")
res[num] <- lapply(res[num], signif, digits = 4)
write.table(res, files[3], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat(sprintf(paste0("%s set; covariates: %s; strata: %s; FDR by: %s\n",
                   "%d carriers; %d gene-cancer pairs tested, %d at FDR < 0.05\n"),
            opt$set, opt$covariates, opt$strata, if (opt[["fdr-by"]] == "none") "none (all pairs)" else opt[["fdr-by"]],
            nrow(carriers), nrow(res), sum(res$ACAT_FDR < 0.05)))
