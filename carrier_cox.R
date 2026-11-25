# Carrier-only Cox model.
#
# Within each gene-cancer pair, among patients who carry a mutation in the gene, does a more
# deleterious GPN-Star score predict overall survival?
#
#   Surv(os_time, os_status) ~ z + <covariates> + strata(<strata>)
#
# By default there are no covariates or strata, and the FDR is over all tested pairs. The paper used
#   covariates = c("age", "sex"), strata = c("center", "variant_class"), fdr_by = "cancer"   (see the README example).
# z is the patient's most deleterious GPN-Star log-likelihood ratio (LLR) in the gene, multiplied by -1
# and standardized within the pair, so HR > 1 means more deleterious variants go with worse survival
# (HR per standard deviation of the score).
# Covariates and strata are column names; each is used in a pair only if it varies within that pair.
# Each GPN-Star model (m447, p243, v100) is fit separately and the P values are combined with ACAT. The
# Benjamini-Hochberg FDR is computed over all tested pairs, or separately within each group of fdr_by.

library(survival)

SCORES <- c(M = "m447", P = "p243", V = "v100")

# MAF Variant_Classification, VEP consequence or short name -> variant class.
# Other classes (silent, intron, UTR, ...) are ignored.
CLASS <- c(Missense_Mutation = "missense", Splice_Site = "splice", Splice_Region = "splice",
           Nonsense_Mutation = "lof", Nonstop_Mutation = "lof", Translation_Start_Site = "lof",
           Frame_Shift_Del = "indel", Frame_Shift_Ins = "indel", In_Frame_Del = "indel", In_Frame_Ins = "indel",
           missense_variant = "missense", splice_acceptor_variant = "splice", splice_donor_variant = "splice",
           splice_region_variant = "splice", stop_gained = "lof", stop_lost = "lof", start_lost = "lof",
           frameshift_variant = "indel", inframe_deletion = "indel", inframe_insertion = "indel",
           missense = "missense", splice = "splice", lof = "lof", indel = "indel")

# Standard MAF column names, used when patient_id / gene / variant_class are absent.
MAF_NAMES <- c(patient_id = "Tumor_Sample_Barcode", gene = "Hugo_Symbol", variant_class = "Variant_Classification")

require_columns <- function(d, cols, what) {
  missing <- setdiff(cols, names(d))
  if (length(missing)) stop(what, "missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
}

# 0/1; also accepts TRUE/FALSE and cBioPortal's "1:DECEASED" / "0:LIVING".
os_status_01 <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  y <- if (is.character(x)) suppressWarnings(as.numeric(sub(":.*", "", x))) else as.numeric(x)
  bad <- !is.na(x) & !x %in% "" & !y %in% c(0, 1)
  if (any(bad)) stop("os_status must be 1 (died) or 0 (censored), or cBioPortal's 1:DECEASED / 0:LIVING; found '",
                     x[bad][1], "'", call. = FALSE)
  y
}

# Mutations (one row per mutation) + clinical (one row per patient) -> one row per patient and gene.
#   variant_set = "coding":   carriers of any scored coding SNV; class = lof > splice > missense
#   variant_set = "missense": carriers of scored missense SNVs with no other coding mutation in the gene
#   variant_set = "splice":   carriers of scored splice SNVs with no other coding mutation in the gene
mutations_to_carriers <- function(mutations, clinical, variant_set = c("coding", "missense", "splice")) {
  variant_set <- match.arg(variant_set)
  m <- mutations
  for (k in names(MAF_NAMES)) if (!k %in% names(m)) names(m)[names(m) == MAF_NAMES[[k]]] <- k
  require_columns(m, c("patient_id", "gene", "variant_class"), "mutations: ")
  require_columns(clinical, "patient_id", "clinical: ")
  dup <- unique(clinical$patient_id[duplicated(clinical$patient_id)])
  if (length(dup)) stop(sprintf("clinical has more than one row for %d patients (e.g. %s); keep one row per patient",
                                length(dup), dup[1]), call. = FALSE)
  scores <- SCORES[SCORES %in% names(m)]
  if (!length(scores)) stop("mutations need at least one score column: m447, p243 or v100", call. = FALSE)

  m$cls <- unname(CLASS[sub("[&,].*", "", m$variant_class)])   # VEP lists the most severe consequence first
  if (all(is.na(m$cls))) stop("no variant_class is a coding class (MAF Variant_Classification, VEP consequence ",
                              "or missense / splice / lof / indel)", call. = FALSE)
  if (anyNA(m$cls)) {
    n <- sort(table(m$variant_class[is.na(m$cls)], useNA = "ifany"), decreasing = TRUE)
    top <- head(n, 5)
    message(sprintf("ignored %d non-coding or unrecognised mutations (%s%s)", sum(n),
                    paste(names(top), top, collapse = ", "), if (length(n) > 5) ", ..." else ""))
  }
  m <- m[!is.na(m$cls), ]
  key <- paste(m$patient_id, m$gene, sep = "\r")
  scored <- m$cls != "indel" & is.finite(m[[scores[1]]])

  keep_cls <- switch(variant_set, coding = c("missense", "splice", "lof"), missense = "missense", splice = "splice")
  use <- scored & m$cls %in% keep_cls
  if (variant_set != "coding") {
    other <- unique(key[!m$cls %in% keep_cls])            # any other coding mutation in the gene
    use <- use & !key %in% other
  }
  m <- m[use, ]
  key <- key[use]
  first <- !duplicated(key)
  car <- m[first, c("patient_id", "gene")]
  for (s in scores) car[[s]] <- as.numeric(tapply(m[[s]], key, min)[key[first]])
  car$variant_class <- if (variant_set != "coding") variant_set else {
    lof <- tapply(m$cls == "lof", key, any)[key[first]]
    spl <- tapply(m$cls == "splice", key, any)[key[first]]
    ifelse(lof, "lof", ifelse(spl, "splice", "missense"))
  }

  ids <- unique(car$patient_id)
  n_out <- sum(!ids %in% clinical$patient_id)
  if (length(ids) && n_out == length(ids)) stop("no carrier's patient_id is in clinical", call. = FALSE)
  if (n_out) message(sprintf("%d of %d carrier patients are not in clinical and are left out", n_out, length(ids)))
  merge(car, clinical, by = "patient_id")
}

# Fit one gene-cancer pair with one score column. Returns NULL when the pair is not testable.
fit_pair <- function(d, score, covariates, strata, min_carriers = 20, min_deaths = 10) {
  d <- d[is.finite(d[[score]]) & complete.cases(d[, c("os_time", "os_status", covariates, strata)]), ]
  if (nrow(d) < min_carriers || sum(d$os_status) < min_deaths) return(NULL)

  d$z <- as.numeric(scale(-d[[score]]))
  if (length(unique(d$z)) < 3 || !all(is.finite(d$z))) return(NULL)

  # Use each covariate and stratum only when it varies within the pair.
  varies <- function(cols) cols[vapply(cols, function(v) length(unique(d[[v]])) > 1, logical(1))]
  q <- function(cols) sprintf("`%s`", cols)
  terms <- c("z", q(varies(covariates)))
  s <- varies(strata)
  if (length(s)) terms <- c(terms, sprintf("strata(%s)", paste(q(s), collapse = ", ")))
  formula <- as.formula(paste("Surv(os_time, os_status) ~", paste(terms, collapse = " + ")))

  fit <- tryCatch(suppressWarnings(coxph(formula, data = d)), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  b <- unname(coef(fit)["z"])
  se <- suppressWarnings(sqrt(vcov(fit)["z", "z"]))   # NaN for degenerate fits, dropped below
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

# Run every gene-cancer pair in `carriers` (one row per patient and gene).
# covariates / strata: column names (character vectors; character(0) for none).
# fdr_by: column names that split the pairs into separate FDR families, e.g. "cancer" (character(0): all pairs
#   together). Each must have one value per gene-cancer pair; columns other than gene and cancer are added to the
#   output.
carrier_cox <- function(carriers, covariates = character(0), strata = character(0), fdr_by = character(0),
                        min_carriers = 20, min_deaths = 10) {
  require_columns(carriers, c("gene", "cancer", "os_time", "os_status", covariates, strata, fdr_by), "")
  carriers$os_status <- os_status_01(carriers$os_status)
  if (!is.numeric(carriers$os_time)) stop("os_time must be numeric", call. = FALSE)
  scores <- SCORES[SCORES %in% names(carriers)]
  pair <- paste(carriers$gene, carriers$cancer, sep = "\t")
  extra <- setdiff(fdr_by, c("gene", "cancer"))
  for (k in extra) {
    n <- tapply(carriers[[k]], pair, function(v) length(unique(v)))
    if (any(n > 1)) stop(sprintf("fdr_by column '%s' must have one value per gene-cancer pair; it varies in %d pairs ",
                                 k, sum(n > 1)), sprintf("(e.g. %s)", sub("\t", " / ", names(n)[n > 1][1])),
                         call. = FALSE)
  }
  big <- names(which(table(pair) >= min_carriers))
  groups <- split(carriers[pair %in% big, ], pair[pair %in% big])

  rows <- lapply(groups, function(d) {
    fits <- lapply(scores, function(s) fit_pair(d, s, covariates, strata, min_carriers, min_deaths))
    fits <- fits[!vapply(fits, is.null, logical(1))]
    if (!length(fits)) return(NULL)
    out <- data.frame(gene = d$gene[1], cancer = d$cancer[1])
    for (k in extra) out[[k]] <- d[[k]][1]
    out$n_carriers <- max(sapply(fits, `[[`, "n_carriers"))
    out$n_deaths <- max(sapply(fits, `[[`, "n_deaths"))
    for (m in names(scores)) {
      f <- fits[[m]]
      for (k in c("HR", "L95", "U95", "P")) out[[paste0(k, "_", m)]] <- if (is.null(f)) NA else f[[k]]
    }
    out$ACAT_P <- acat(sapply(fits, `[[`, "P"))
    out
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) stop(sprintf("no gene-cancer pair could be tested (each needs %d carriers, %d deaths and an ",
                                  min_carriers, min_deaths), "estimable fit)", call. = FALSE)

  res <- do.call(rbind, rows)
  family <- if (length(fdr_by)) do.call(paste, c(res[fdr_by], sep = "\t")) else rep("all", nrow(res))
  res$ACAT_FDR <- ave(res$ACAT_P, family, FUN = function(p) p.adjust(p, method = "BH"))
  rownames(res) <- NULL
  res[order(res$ACAT_P), ]
}
