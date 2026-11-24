# Carrier-only Cox model.
#
# Within each gene-cancer pair, among patients who carry a mutation in the gene, does a more
# deleterious GPN-Star score predict overall survival?
#
#   Surv(os_time, os_status) ~ z + age [+ sex] + strata(center, variant_class)
#
# z is the patient's most deleterious GPN-Star log-likelihood ratio (LLR) in the gene, multiplied by -1
# and standardized within the pair, so HR > 1 means more deleterious variants go with worse survival.
# Each GPN-Star model (m447, p243, v100) is fit separately, the three P values are combined with ACAT,
# and the Benjamini-Hochberg FDR is computed within each cancer type.

library(survival)

# Fit one gene-cancer pair with one score column. Returns NULL when the pair is not testable.
fit_pair <- function(d, score, min_carriers = 20, min_deaths = 10) {
  d <- d[is.finite(d[[score]]), ]
  if (nrow(d) < min_carriers || sum(d$os_status) < min_deaths) return(NULL)

  d$z <- as.numeric(scale(-d[[score]]))
  if (length(unique(d$z)) < 3 || !all(is.finite(d$z))) return(NULL)

  # Sex only when it varies; stratify by whichever of center and variant class varies.
  terms <- c("z", "age", if (length(unique(d$sex)) > 1) "sex")
  strata <- c(if (length(unique(d$center)) > 1) "center",
              if (length(unique(d$variant_class)) > 1) "variant_class")
  if (length(strata)) terms <- c(terms, sprintf("strata(%s)", paste(strata, collapse = ", ")))
  formula <- as.formula(paste("Surv(os_time, os_status) ~", paste(terms, collapse = " + ")))

  fit <- tryCatch(suppressWarnings(coxph(formula, data = d)), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  b <- unname(coef(fit)["z"])
  se <- sqrt(vcov(fit)["z", "z"])
  if (!is.finite(b) || !is.finite(se) || abs(b) > 5 || se > 10) return(NULL)  # non-estimable fit

  data.frame(n_carriers = nrow(d), n_deaths = sum(d$os_status), HR = exp(b),
             L95 = exp(b - qnorm(0.975) * se), U95 = exp(b + qnorm(0.975) * se),
             P = 2 * pnorm(-abs(b / se)))
}

# Aggregated Cauchy association test (Liu & Xie 2020): combines correlated P values.
acat <- function(p) {
  p <- p[!is.na(p)]
  if (!length(p)) return(NA_real_)
  p <- pmax(pmin(p, 1 - 1e-15), 1e-300)
  t <- ifelse(p < 1e-15, 1 / (p * pi), tan((0.5 - p) * pi))
  s <- mean(t)
  if (s > 1e15) return(1 / (s * pi))
  0.5 - atan(s) / pi
}

# Run every gene-cancer pair in `carriers` (one row per patient and gene; see README for the columns).
carrier_cox <- function(carriers, scores = c(M = "m447", P = "p243", V = "v100"),
                        min_carriers = 20, min_deaths = 10) {
  pair <- paste(carriers$gene, carriers$cancer, sep = "\t")
  big <- names(which(table(pair) >= min_carriers))
  groups <- split(carriers[pair %in% big, ], pair[pair %in% big])

  rows <- lapply(groups, function(d) {
    fits <- lapply(scores, function(s) fit_pair(d, s, min_carriers, min_deaths))
    fits <- fits[!vapply(fits, is.null, logical(1))]
    if (!length(fits)) return(NULL)
    out <- data.frame(gene = d$gene[1], cancer = d$cancer[1],
                      n_carriers = max(sapply(fits, `[[`, "n_carriers")),
                      n_deaths = max(sapply(fits, `[[`, "n_deaths")))
    for (m in names(scores)) {
      f <- fits[[m]]
      for (k in c("HR", "L95", "U95", "P")) out[[paste0(k, "_", m)]] <- if (is.null(f)) NA else f[[k]]
    }
    out$ACAT_P <- acat(sapply(fits, `[[`, "P"))
    out
  })

  res <- do.call(rbind, rows)
  res$ACAT_FDR <- ave(res$ACAT_P, res$cancer, FUN = function(p) p.adjust(p, method = "BH"))
  rownames(res) <- NULL
  res[order(res$ACAT_P), ]
}
