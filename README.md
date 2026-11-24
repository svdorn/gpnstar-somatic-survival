# Carrier-only survival model for GPN-Star scores

Code for the carrier-only Cox model in *Genomic language model scores of somatic mutations stratify survival and
track real-world treatment decisions* (Dorn et al.).

For each gene-cancer pair, the model asks whether, among patients who carry a mutation in that gene, a more
deleterious GPN-Star score predicts overall survival.

    Surv(os_time, os_status) ~ z + age [+ sex] + strata(center, variant_class)

- **Score:** `z` is the patient's most deleterious GPN-Star log-likelihood ratio (LLR) in the gene, multiplied by -1
  and standardized within the pair. An HR above 1 means more deleterious variants go with worse survival.
- **Sex:** included only when both sexes are present in the pair.
- **Strata:** center and variant class, each used when it varies within the pair.
- **Testable pairs:** at least 20 carriers and 10 deaths. A fit is dropped when |log HR| > 5 or SE > 10.
- **Models and testing:** the three GPN-Star models (m447, p243, v100) are fit separately. Their P values are
  combined with ACAT, and the FDR is Benjamini-Hochberg within each cancer type.

## Run

Requires R and the `survival` package. From this folder:

    Rscript run_carrier_cox.R carriers.tsv results.tsv

To try it on simulated data (no real patients), where GENE1 has a built-in effect:

    Rscript example/make_example_data.R
    Rscript run_carrier_cox.R example/example_carriers.tsv example/example_results.tsv

## Input: one row per patient and gene

| Column | Meaning |
|---|---|
| `patient_id` | Patient (one tumor sample per patient) |
| `gene`, `cancer` | Gene and cancer type; each gene-cancer pair is tested separately |
| `center` | Sequencing center (stratum) |
| `age`, `sex` | Age at sequencing; sex (e.g. 1 = male, 0 = female) |
| `os_time`, `os_status` | Overall survival from sequencing; status 1 = died, 0 = censored |
| `variant_class` | The patient's variant class in the gene (stratum); use a constant for single-class analyses |
| `m447`, `p243`, `v100` | Most deleterious (lowest) GPN-Star LLR among the patient's SNVs in the gene, one column per model |

## Output: one row per tested gene-cancer pair

`n_carriers`, `n_deaths`, then `HR_*`, `L95_*`, `U95_*` and `P_*` for each model (M = m447, P = p243, V = v100),
`ACAT_P` and `ACAT_FDR`. The paper reports HRs from GPN-Star (V).

## How the paper built the input

- **Cohort:** AACR Project GENIE v19.0, one sample per patient. UMIAMI was excluded. Cancer types needed at least 50
  patients and 20 deaths. Genes were the 633 genes of the IntOGen Compendium of cancer driver genes.
- **Scores:** GENIE SNVs were lifted from hg19 to hg38 and matched to the precomputed GPN-Star LLRs
  (huggingface.co/songlab/gpn-star-hg38-{m447,p243,v100}-200m).
- **All coding SNVs:** missense, splice, nonsense, nonstop and start-loss SNVs. `variant_class` is LoF if the patient
  has any LoF SNV in the gene, otherwise splice if any splice SNV, otherwise missense.
- **Missense-only and splice-only:** carriers with only that class of variant in the gene, with `variant_class`
  constant.

GENIE data are available from AACR Project GENIE under its terms of access and are not redistributed here.

## License

MIT (see `LICENSE`).
