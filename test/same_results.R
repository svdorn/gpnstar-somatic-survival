# TRUE when two results tables have the same gene-cancer pairs and every number agrees to the 4 significant
# figures run_carrier_cox.R writes (relative difference at most 0.2%; NA where the other is NA).
same_results <- function(got, want) {
  m <- merge(want, got, by = c("gene", "cancer"), suffixes = c("", "_got"))
  if (nrow(m) != nrow(want) || nrow(got) != nrow(want)) return(FALSE)
  cols <- setdiff(names(want), c("gene", "cancer"))
  all(vapply(cols, function(k) {
    a <- m[[k]]
    b <- m[[paste0(k, "_got")]]
    isTRUE(all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) <= 2e-3 * abs(a))))
  }, logical(1)))
}
