# Build the paper's input files from AACR Project GENIE 19.0-public. Run from the repository folder:
#
#   Rscript paper/prepare_genie.R GENIE_DIR OUT_DIR
#
# GENIE_DIR holds data_clinical_patient.txt, data_clinical_sample.txt and data_mutations_extended.txt.
# Writes OUT_DIR/clinical.tsv (one row per patient) and OUT_DIR/mutations.tsv (hg19), the inputs of
# score_mutations.py --hg19 and run_carrier_cox.R. Needs the data.table package.
#
# Cohort:
#   - one sample per patient: tumor before cfDNA, then the earliest sequenced
#   - age at sequencing in years (GENIE's ">89" = 90, "<18" = 17)
#   - overall survival from sequencing, in days, from GENIE's intervals from birth to death or last contact
#   - patients without age, sex, cancer type or a survival time above 0 are dropped
#   - UMIAMI is excluded (tumor-only sequencing reports germline variants as somatic)
#   - cancer types need at least 50 patients and 20 deaths
# Mutations: coding classes in the 633 IntOGen Compendium genes (paper/intogen_compendium_genes.txt).
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript paper/prepare_genie.R GENIE_DIR OUT_DIR")
genie <- args[1]
out <- args[2]
genes <- readLines("paper/intogen_compendium_genes.txt")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

patients <- fread(file.path(genie, "data_clinical_patient.txt"), skip = 4)
samples <- fread(file.path(genie, "data_clinical_sample.txt"), skip = 4)
if (nrow(patients) != 227696 || nrow(samples) != 271837)
  warning("this is not GENIE 19.0-public (227,696 patients, 271,837 samples); results will differ from the paper")

d <- merge(samples, patients, by = "PATIENT_ID", all.x = TRUE)
age_text <- as.character(d$AGE_AT_SEQ_REPORT)
d[, age := suppressWarnings(as.numeric(age_text))]
d[age_text == ">89", age := 90]
d[age_text == "<18", age := 17]
d <- d[!is.na(age) & age > 0 & !is.na(CANCER_TYPE) & !CANCER_TYPE %in% c("", "UNKNOWN")]

d[, dead := DEAD %in% c("True", "TRUE", "Yes", "1")]
d[, os_time := fifelse(dead, suppressWarnings(as.numeric(INT_DOD)), suppressWarnings(as.numeric(INT_CONTACT))) -
      age * 365.25]
d[, sex := fifelse(SEX == "Male", 1L, fifelse(SEX == "Female", 0L, NA_integer_))]

d[, sample_rank := fifelse(SAMPLE_CLASS == "Tumor", 0L, 1L)]
setorder(d, PATIENT_ID, sample_rank, age)
d <- d[!duplicated(PATIENT_ID)]

d <- d[!is.na(os_time) & os_time > 0 & !is.na(sex) & CENTER != "UMIAMI"]
keep <- d[, .(n = .N, deaths = sum(dead)), by = CANCER_TYPE][n >= 50 & deaths >= 20, CANCER_TYPE]
d <- d[CANCER_TYPE %in% keep]

clinical <- d[, .(patient_id = PATIENT_ID, sample_id = SAMPLE_ID, cancer = CANCER_TYPE, center = CENTER,
                  age, sex, os_time, os_status = as.integer(dead))]
fwrite(clinical, file.path(out, "clinical.tsv"), sep = "\t")

classes <- c("Missense_Mutation", "Splice_Site", "Splice_Region", "Nonsense_Mutation", "Nonstop_Mutation",
             "Translation_Start_Site", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins")
maf <- fread(file.path(genie, "data_mutations_extended.txt"), sep = "\t", quote = "", colClasses = "character",
             select = c("Tumor_Sample_Barcode", "Hugo_Symbol", "Variant_Classification", "Chromosome",
                        "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2"))
maf <- maf[Tumor_Sample_Barcode %in% clinical$sample_id & Hugo_Symbol %in% genes & Variant_Classification %in% classes]
mutations <- maf[, .(patient_id = clinical$patient_id[match(Tumor_Sample_Barcode, clinical$sample_id)],
                     gene = Hugo_Symbol, variant_class = Variant_Classification, chrom = Chromosome,
                     pos = Start_Position, ref = Reference_Allele, alt = Tumor_Seq_Allele2)]
fwrite(mutations, file.path(out, "mutations.tsv"), sep = "\t")

cat(sprintf("clinical.tsv: %s patients, %s deaths, %d cancer types, %d centers\nmutations.tsv: %s mutations\n",
            format(nrow(clinical), big.mark = ","), format(sum(clinical$os_status), big.mark = ","),
            uniqueN(clinical$cancer), uniqueN(clinical$center), format(nrow(mutations), big.mark = ",")))
