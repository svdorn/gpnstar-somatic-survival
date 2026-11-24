# Simulated input in the format run_carrier_cox.R expects (no real patients):
#   example/mutations.tsv  one row per mutation, with GPN-Star scores already filled in
#   example/clinical.tsv   one row per patient
# GENE1 is simulated with an effect (more deleterious score -> shorter survival); the other genes have none.
set.seed(1)
n <- 3000
clinical <- data.frame(
  patient_id = sprintf("P%04d", seq_len(n)),
  cancer = sample(c("Cancer A", "Cancer B"), n, replace = TRUE),
  center = sample(c("Center 1", "Center 2", "Center 3"), n, replace = TRUE),
  age = round(rnorm(n, 62, 11)),
  sex = rbinom(n, 1, 0.5))

# one mutated gene per patient, 1-3 mutations in it
gene <- sample(c("GENE1", "GENE2", "GENE3", "GENE4"), n, replace = TRUE)
k <- sample(1:3, n, replace = TRUE, prob = c(0.8, 0.15, 0.05))
mutations <- data.frame(patient_id = rep(clinical$patient_id, k), gene = rep(gene, k))
nm <- nrow(mutations)
mutations$variant_class <- sample(c("Missense_Mutation", "Splice_Site", "Nonsense_Mutation"), nm,
                                  replace = TRUE, prob = c(0.8, 0.08, 0.12))
llr <- rnorm(nm, -7, 2.5)                        # GPN-Star LLR: lower = more deleterious
mutations$m447 <- round(llr + rnorm(nm, 0, 1), 3)
mutations$p243 <- round(llr + rnorm(nm, 0, 1.5), 3)
mutations$v100 <- round(llr, 3)

worst <- tapply(mutations$v100, mutations$patient_id, min)[clinical$patient_id]
risk <- ifelse(gene == "GENE1", -0.12 * worst, 0) + 0.02 * (clinical$age - 62)
event_time <- rexp(n, rate = 0.02 * exp(risk - mean(risk)))
censor_time <- runif(n, 6, 96)
clinical$os_time <- round(pmin(event_time, censor_time), 1)   # months
clinical$os_status <- as.integer(event_time <= censor_time)  # 1 = died

write.table(mutations, "example/mutations.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(clinical, "example/clinical.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
