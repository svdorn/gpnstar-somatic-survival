# Quick test of the model: reruns the example (the paper's model on simulated data) and compares the result
# with example/results.tsv. Takes a few seconds. Run from the repository folder:
#
#   Rscript test/test_model.R
if (!file.exists("run_carrier_cox.R")) stop("run from the repository folder: Rscript test/test_model.R")
out <- tempfile(fileext = ".tsv")
status <- system2(file.path(R.home("bin"), "Rscript"),
                  c("run_carrier_cox.R", "example/mutations.tsv", "example/clinical.tsv", out,
                    "--covariates", "age,sex", "--strata", "center,variant_class"))
if (status != 0) stop("run_carrier_cox.R failed")

got <- read.delim(out, stringsAsFactors = FALSE)
want <- read.delim("example/results.tsv", stringsAsFactors = FALSE)
m <- merge(want, got, by = c("gene", "cancer"), suffixes = c("", "_got"))
cols <- setdiff(names(want), c("gene", "cancer"))
same <- vapply(cols, function(k) isTRUE(all.equal(m[[k]], m[[paste0(k, "_got")]], tolerance = 1e-3)), logical(1))
ok <- nrow(got) == nrow(want) && nrow(m) == nrow(want) && all(same)

cat(sprintf("\nR %s, survival %s: %d gene-cancer pairs, %d expected\n",
            getRversion(), packageVersion("survival"), nrow(got), nrow(want)))
if (!all(same)) cat("different:", paste(cols[!same], collapse = ", "), "\n")
cat(if (ok) "PASS: model reproduces example/results.tsv\n" else "FAIL: results differ from example/results.tsv\n")
quit(status = if (ok) 0 else 1)
