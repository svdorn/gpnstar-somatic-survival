# Simulated input in the format run_carrier_cox.R expects. No real patients.
# GENE1 is simulated with an effect (more deleterious score -> shorter survival); the other genes have none.
set.seed(3)
n <- 3000
d <- data.frame(
  patient_id = sprintf("P%04d", seq_len(n)),
  gene = sample(c("GENE1", "GENE2", "GENE3", "GENE4"), n, replace = TRUE),
  cancer = sample(c("Cancer A", "Cancer B"), n, replace = TRUE),
  center = sample(c("Center 1", "Center 2", "Center 3"), n, replace = TRUE),
  age = round(rnorm(n, 62, 11)),
  sex = rbinom(n, 1, 0.5),
  variant_class = sample(c("missense", "splice", "lof"), n, replace = TRUE, prob = c(0.8, 0.08, 0.12)))

llr <- rnorm(n, -7, 2.5)                        # GPN-Star LLR: lower = more deleterious
d$m447 <- round(llr + rnorm(n, 0, 1), 3)
d$p243 <- round(llr + rnorm(n, 0, 1.5), 3)
d$v100 <- round(llr, 3)

risk <- ifelse(d$gene == "GENE1", -0.12 * llr, 0) + 0.02 * (d$age - 62)
event_time <- rexp(n, rate = 0.02 * exp(risk - mean(risk)))
censor_time <- runif(n, 6, 96)
d$os_time <- round(pmin(event_time, censor_time), 1)   # months
d$os_status <- as.integer(event_time <= censor_time)  # 1 = died

write.table(d, "example/example_carriers.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
