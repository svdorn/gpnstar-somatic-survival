# Carrier-only survival model for GPN-Star scores

Code for the carrier-only Cox model in *Genomic language model scores of somatic mutations stratify survival and
track real-world treatment decisions* (Dorn et al.).

For each gene-cancer pair, the model asks whether, among patients who carry a mutation in that gene, a more
deleterious GPN-Star score predicts overall survival.

    Surv(os_time, os_status) ~ z + <covariates> + strata(<strata>)

- **Score:** `z` is the patient's most deleterious GPN-Star log-likelihood ratio (LLR) in the gene, multiplied by -1
  and standardized within the pair. An HR above 1 means more deleterious variants go with worse survival.
- **Covariates and strata:** any columns of the clinical table, chosen by name. `variant_class` is created from the
  mutations and can also be used. Each is used in a pair only when it varies within that pair. There are none by
  default.
- **Missing values:** patients missing any chosen column are dropped from the pair.
- **The paper's model:** `--covariates age,sex --strata center,variant_class`, used in the example below.
- **Testable pairs:** at least 20 carriers and 10 deaths. A fit is dropped when |log HR| > 5 or SE > 10.
- **Models and testing:** the three GPN-Star models (m447, p243, v100) are fit separately. Their P values are
  combined with ACAT, and the FDR is Benjamini-Hochberg within each cancer type.

## Requirements

- **R** with the `survival` package, for the model.
- **Python 3** with `polars`, for the score lookup (`pip install polars`). Add `pyliftover` if your coordinates are
  hg19.

## Run

From this folder:

**1. Test the GPN-Star lookup.** Do this before scoring a full mutation list. It fetches six known variants from the
public GPN-Star release (a minute or two) and checks the scores:

    python test/test_lookup.py            # add --hg19 to also test the hg19 -> hg38 liftover

**2. Add GPN-Star scores to your mutations.** Skip this step if your mutation file already has `m447`, `p243` and
`v100` columns.

    python score_mutations.py mutations.tsv mutations_scored.tsv [--hg19]

Scores are read from https://huggingface.co/datasets/songlab/gpn-star-scores (hg38, pinned release). Remote reads are
fine for small lists. For a whole cohort, first download the three `data/gpn-star-hg38-*-200m/llr` folders (about
59 GB each), then add `--scores <local data folder>`.

**3. Run the model.**

    Rscript run_carrier_cox.R mutations_scored.tsv clinical.tsv results.tsv \
        [--set coding|missense|splice] [--covariates COL,COL,...] [--strata COL,COL,...]

`--covariates` and `--strata` take comma-separated column names. Without them the model has no covariates and no
strata.

**Example.** This runs the paper's model on simulated data with scores already filled in (no real patients; GENE1
has a built-in effect):

    Rscript example/make_example_data.R
    Rscript run_carrier_cox.R example/mutations.tsv example/clinical.tsv example/results.tsv \
        --covariates age,sex --strata center,variant_class

## Inputs

**mutations.tsv**, one row per mutation:

| Column | Meaning |
|---|---|
| `patient_id`, `gene` | Patient (one tumor sample per patient) and gene |
| `variant_class` | MAF `Variant_Classification`, or `missense` / `splice` / `lof` / `indel` |
| `chrom`, `pos`, `ref`, `alt` | Needed for step 2 only; hg38, or hg19 with `--hg19` |
| `m447`, `p243`, `v100` | GPN-Star LLRs, from step 2 or your own source (any subset of the three works) |

Only single-nucleotide variants are scored. Keep indels in the file anyway: the missense-only and splice-only
analyses use them to exclude patients with other mutations in the gene.

**clinical.tsv**, one row per patient:

| Column | Meaning |
|---|---|
| `patient_id` | Patient, as in mutations.tsv |
| `cancer` | Cancer type; each gene-cancer pair is tested separately |
| `os_time`, `os_status` | Overall survival from sequencing; status 1 = died, 0 = censored |
| any others | Available as `--covariates` or `--strata` (the example has `age`, `sex`, `center`) |

## Variant sets

| Set | Carriers | `variant_class` |
|---|---|---|
| `coding` (default) | Any scored missense, splice, nonsense, nonstop or start-loss SNV in the gene | LoF if any LoF SNV, else splice if any, else missense |
| `missense` | Scored missense SNVs, and no other coding mutation in the gene | Constant |
| `splice` | Scored splice SNVs, and no other coding mutation in the gene | Constant |

Each patient's score in a gene is the minimum (most deleterious) LLR over their qualifying SNVs, taken separately
for each model.

## Output: one row per tested gene-cancer pair

`n_carriers`, `n_deaths`, then `HR_*`, `L95_*`, `U95_*` and `P_*` for each model (M = m447, P = p243, V = v100),
`ACAT_P` and `ACAT_FDR`. The paper reports HRs from GPN-Star (V).

## The paper's analysis

- **Cohort:** AACR Project GENIE v19.0, one sample per patient. UMIAMI was excluded. Cancer types needed at least 50
  patients and 20 deaths. Genes were the 633 genes of the IntOGen Compendium of cancer driver genes.
- **Scores:** GENIE mutations (hg19) were scored with `score_mutations.py --hg19`.
- **Model:** `--covariates age,sex --strata center,variant_class`, run separately with `--set coding`, `missense` and
  `splice`.

GENIE data are available from AACR Project GENIE under its terms of access and are not redistributed here.
GPN-Star scores: Ye, Benegas et al., *Nature* (2026), released under Apache-2.0.

## License

MIT (see `LICENSE`).
