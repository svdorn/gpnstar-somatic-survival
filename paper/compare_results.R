# Compare OUT_DIR/results_{coding,missense,splice}.tsv with the paper's results in paper/expected/.
#   Rscript paper/compare_results.R OUT_DIR
source("test/same_results.R")
out <- commandArgs(trailingOnly = TRUE)[1]
ok <- TRUE
for (set in c("coding", "missense", "splice")) {
  got <- read.delim(file.path(out, sprintf("results_%s.tsv", set)), stringsAsFactors = FALSE)
  want <- read.delim(sprintf("paper/expected/results_%s.tsv", set), stringsAsFactors = FALSE)
  same <- same_results(got, want)
  cat(sprintf("%-8s %d pairs (paper %d), %d at FDR < 0.05 (paper %d): %s\n", set, nrow(got), nrow(want),
              sum(got$ACAT_FDR < 0.05), sum(want$ACAT_FDR < 0.05), if (same) "same" else "DIFFERENT"))
  ok <- ok && same
}
cat(if (ok) "PASS: reproduces the paper's results\n" else "FAIL: results differ from the paper\n")
quit(status = if (ok) 0 else 1)
