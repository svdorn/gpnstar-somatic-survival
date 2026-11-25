# Carrier-only survival model for GPN-Star scores

Code for the carrier-only Cox model in *Genomic language model scores of somatic mutations stratify survival and
track real-world treatment decisions* (Dorn et al.).

For each gene-cancer pair, the model asks whether, among patients who carry a mutation in that gene, a more
deleterious GPN-Star score predicts overall survival.

    Surv(os_time, os_status) ~ z + <covariates> + strata(<strata>)

- **Score:** `z` is the patient's most deleterious GPN-Star log-likelihood ratio (LLR) in the gene, multiplied by -1
  and standardized within the pair. HRs are per standard deviation of the score within the pair. An HR above 1 means
  more deleterious variants go with worse survival.
- **Covariates and strata:** any columns of the clinical table, chosen by name. `variant_class` is created from the
  mutations and can also be used. Each is used in a pair only when it varies within that pair. There are none by
  default.
- **Missing values:** patients missing any chosen column are dropped from the pair.
- **The paper's model:** `--covariates age,sex --strata center,variant_class --fdr-by cancer`, used in the example
  below.
- **Testable pairs:** at least 20 carriers and 10 deaths. A fit is dropped when |log HR| > 5 or SE > 10.
- **Models and testing:** each GPN-Star model in the input (m447, p243, v100) is fit separately. Their P values are
  combined with ACAT. The FDR is Benjamini-Hochberg over all tested pairs by default, or within the groups chosen
  with `--fdr-by` (the paper: within each cancer type).

## Requirements

- **R** with the `survival` package, for the model.
- **Python 3** with `polars` (`pip install polars`), only if you need to look up GPN-Star scores. Add `pyliftover`
  if your coordinates are hg19.
- **R's `data.table` package**, only for reproducing the paper from GENIE (`paper/prepare_genie.R`).

Tested with R 4.3.1 and 4.5.1 (survival 3.8-3), and Python 3.11 with polars 1.31 and 2.1 and pyliftover 0.4.1.

## Run

Run everything from this folder. First check that the model gives the expected results on your R installation.
This takes a few seconds and should print `PASS: model reproduces example/results.tsv`:

    Rscript test/test_model.R

Which path you take next depends on whether your mutation file already has GPN-Star scores, i.e. columns named
`m447`, `p243` and/or `v100`.

### A. Your mutations already have GPN-Star scores

Run the model directly:

    Rscript run_carrier_cox.R mutations.tsv clinical.tsv results.tsv [options]

Any subset of the three score columns works; the model is fit for each column present.

### B. Your mutations do not have GPN-Star scores

Look the scores up first. You need `chrom`, `pos`, `ref` and `alt` for each mutation.

**1. Test the lookup.** This fetches six known variants from the public GPN-Star release (a minute or two) and checks
the scores against expected values. It should print `PASS: GPN-Star lookup works`.

    python test/test_lookup.py            # add --hg19 if your coordinates are hg19

**2. Add the scores.**

    python score_mutations.py mutations.tsv mutations_scored.tsv [--hg19]

The output is your file with `m447`, `p243` and `v100` added:
- Rows that are not single-nucleotide variants (e.g. indels), or have no score, are left empty.
- If the file already has score columns, they are replaced.
- The script reports how many SNVs were scored.

Scores are read from https://huggingface.co/datasets/songlab/gpn-star-scores (hg38, pinned release). Reading remotely
is fine for small lists but slow for a whole cohort. In that case, download the scores once (about 59 GB per model):

    huggingface-cli download songlab/gpn-star-scores --repo-type dataset \
        --revision 5c799b2ec6aa089f0caa8294ae72adb4510f81ae \
        --include "data/gpn-star-hg38-*-200m/llr/*" --local-dir gpn_star_scores

and add `--scores gpn_star_scores/data`.

**3. Run the model** on the scored file:

    Rscript run_carrier_cox.R mutations_scored.tsv clinical.tsv results.tsv [options]

Running the model on a file without score columns stops with `mutations need at least one score column`.

### Example

This runs the paper's model on simulated data with scores already filled in (path A; no real patients; GENE1 has a
built-in effect):

    Rscript example/make_example_data.R
    Rscript run_carrier_cox.R example/mutations.tsv example/clinical.tsv example/results.tsv \
        --covariates age,sex --strata center,variant_class --fdr-by cancer

## Options

**`run_carrier_cox.R mutations.tsv clinical.tsv results.tsv [options]`**

| Option | Default | Meaning |
|---|---|---|
| `--set` | `coding` | Which carriers to test: `coding`, `missense` or `splice` (see Variant sets) |
| `--covariates` | none | Comma-separated column names, e.g. `age,sex` |
| `--strata` | none | Comma-separated column names, e.g. `center,variant_class` |
| `--fdr-by` | none (all pairs) | Comma-separated column names; the FDR is computed separately within each group, e.g. `cancer` |

Column names that don't exist stop the run with `missing columns: ...`. An `--fdr-by` column must have one value per
gene-cancer pair: `gene`, `cancer`, or a clinical column that is constant within each cancer type, such as a
lineage grouping.

**`score_mutations.py mutations.tsv output.tsv [options]`**

| Option | Default | Meaning |
|---|---|---|
| `--hg19` | off (hg38) | Input coordinates are hg19; lift them to hg38 first (needs `pyliftover`) |
| `--chain FILE` | downloaded by `pyliftover` | Local hg19ToHg38 chain file for `--hg19`, e.g. on a machine without internet |
| `--scores DIR` | Hugging Face release | Folder holding `gpn-star-hg38-<model>-200m/llr/llr_chr*.parquet`, e.g. a local download |

**`test/test_lookup.py [options]`** takes `--hg19` (also test the liftover) and `--scores DIR` (test a local download
instead of the remote release).

## Inputs

**mutations.tsv**, one row per mutation. A MAF works as it is: its standard column names are used when the short
names are absent.

| Column | MAF name | Required | Meaning |
|---|---|---|---|
| `patient_id` | `Tumor_Sample_Barcode` | always | Patient (one tumor sample per patient) |
| `gene` | `Hugo_Symbol` | always | Gene |
| `variant_class` | `Variant_Classification` | always | MAF classification, VEP consequence (e.g. `missense_variant`), or `missense` / `splice` / `lof` / `indel` |
| `chrom`, `pos`, `ref`, `alt` | `Chromosome`, `Start_Position`, `Reference_Allele`, `Tumor_Seq_Allele2` | path B | Genomic position and alleles; hg38, or hg19 with `--hg19` |
| `m447`, `p243`, `v100` | | path A | GPN-Star LLRs (lower = more deleterious); any subset of the three |

- **MAF names:** `patient_id` is then the sample barcode, so `patient_id` in clinical.tsv must hold the same barcodes.
- **VEP terms:** where several are joined by `&` or `,`, the first (most severe) is used.
- **Other classes** (silent, intron, UTR, ...) are ignored, and the run reports how many rows it ignored.
- **Indels:** keep them in the file even though they are not scored. The missense-only and splice-only analyses use
  them to exclude patients with other mutations in the gene.

**clinical.tsv**, one row per patient:

| Column | Meaning |
|---|---|
| `patient_id` | Patient, as in mutations.tsv |
| `cancer` | Cancer type; each gene-cancer pair is tested separately |
| `os_time` | Overall survival from sequencing, in any unit |
| `os_status` | 1 = died, 0 = censored (cBioPortal's `1:DECEASED` / `0:LIVING` also work) |
| any others | Available as `--covariates` or `--strata` (the example has `age`, `sex`, `center`) |

- **The cohort** is the patients in clinical.tsv. Carriers without a row are left out, and the run reports how many.
- **Repeated patients** stop the run; keep one row (one tumor sample) per patient.

Lines starting with `#` at the top of either file, such as a MAF's `#version` line, are skipped.

## Variant sets

| Set | Carriers | `variant_class` |
|---|---|---|
| `coding` (default) | Any scored missense, splice, nonsense, nonstop or start-loss SNV in the gene | LoF if any LoF SNV, else splice if any, else missense |
| `missense` | Scored missense SNVs, and no other coding mutation in the gene | Constant |
| `splice` | Scored splice SNVs, and no other coding mutation in the gene | Constant |

Each patient's score in a gene is the minimum (most deleterious) LLR over their qualifying SNVs, taken separately
for each model.

## Output: one row per tested gene-cancer pair

`gene`, `cancer`, any other `--fdr-by` columns, `n_carriers`, `n_deaths`, then `HR_*`, `L95_*`, `U95_*` and `P_*` for
each model (M = m447, P = p243, V = v100), `ACAT_P` and `ACAT_FDR`. The paper reports HRs from GPN-Star (V).

## Reproducing the paper

The paper's results can be rebuilt from the raw AACR Project GENIE 19.0-public release (Synapse syn72382128). GENIE
data are available under AACR's terms of access and are not redistributed here. You need three files from the
release, in one folder: `data_clinical_patient.txt`, `data_clinical_sample.txt` and `data_mutations_extended.txt`.
You also need R's `data.table` package and a local copy of the GPN-Star scores (see path B).

    bash paper/reproduce.sh genie-19.0-public paper_out gpn_star_scores/data

It should end with `PASS: reproduces the paper's results`. Most of the time goes into reading the GPN-Star scores:
about 15 minutes from a fast local disk, several hours from a busy network file system. The steps:

1. **`paper/prepare_genie.R`** builds `paper_out/clinical.tsv` and `paper_out/mutations.tsv`:
   - one sample per patient: a tumor sample before cfDNA, then the earliest sequenced;
   - age at sequencing, with GENIE's `>89` as 90 and `<18` as 17;
   - overall survival from sequencing, from GENIE's intervals from birth to death or last contact;
   - patients without age, sex, cancer type or a survival time above 0 are dropped;
   - UMIAMI is excluded, because its tumor-only sequencing reports germline variants as somatic;
   - cancer types need at least 50 patients and 20 deaths;
   - mutations are the coding classes in the 633 genes of the IntOGen Compendium of cancer driver genes
     (Martínez-Jiménez et al., *Nat Rev Cancer* 2020; `paper/intogen_compendium_genes.txt`).
2. **`score_mutations.py --hg19`** adds the GPN-Star scores.
3. **`run_carrier_cox.R`** runs the paper's model, `--covariates age,sex --strata center,variant_class --fdr-by cancer`,
   once each with `--set coding`, `missense` and `splice`.
4. **`paper/compare_results.R`** compares the three results files with `paper/expected/`, the paper's results
   (Supplementary Tables 2, 4 and 5). Values must agree to 0.2%.

`clinical.tsv` holds 187,781 patients in 59 cancer types. The paper reports 186,185 patients in 53 cancer types:
those with at least one gene-cancer pair that could be tested. The other six types contribute no tested pairs, so
they don't change the results.

GPN-Star scores: Ye et al., *Nature* (2026), released under Apache-2.0.

## License

MIT (see `LICENSE`).
