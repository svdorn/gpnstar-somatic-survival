#!/usr/bin/env python3
"""Add GPN-Star scores (columns m447, p243, v100) to a table of mutations.

Usage:
    python score_mutations.py mutations.tsv scored.tsv [--hg19 [--chain FILE]] [--scores DIR]

mutations.tsv is tab-separated with columns chrom, pos, ref, alt, or a MAF (Chromosome, Start_Position,
Reference_Allele, Tumor_Seq_Allele2); all other columns are kept. Only single-nucleotide variants are scored;
other rows (e.g. indels) are kept with empty scores.

Scores are the GPN-Star calibrated log-likelihood ratios (llr_calibrated, hg38; lower = more deleterious)
from the public release https://huggingface.co/datasets/songlab/gpn-star-scores, read over HTTPS by default.
Remote reads suit small lists (test/test_lookup.py); for a whole cohort, download the three
data/gpn-star-hg38-*-200m/llr folders (about 59 GB each) and pass the local data/ folder with --scores.

--hg19 lifts coordinates to hg38 first (pyliftover; --chain for a local hg19ToHg38 chain file). Where the
lifted reference base is the complement (strand flip), the complemented allele is scored.
"""
import argparse
import sys

import polars as pl

HF_SCORES = ("https://huggingface.co/datasets/songlab/gpn-star-scores/resolve/"
             "5c799b2ec6aa089f0caa8294ae72adb4510f81ae/data")   # pinned release revision
MODELS = ["m447", "p243", "v100"]
CHROMS = {str(c) for c in range(1, 23)} | {"X", "Y"}
BASES = {"A", "C", "G", "T"}
COMP = str.maketrans("ACGT", "TGCA")
MAF_NAMES = {"chrom": "Chromosome", "pos": "Start_Position", "ref": "Reference_Allele", "alt": "Tumor_Seq_Allele2"}

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("mutations")
ap.add_argument("output")
ap.add_argument("--hg19", action="store_true", help="input coordinates are hg19; lift to hg38")
ap.add_argument("--chain", default=None, help="local hg19ToHg38 chain file for --hg19")
ap.add_argument("--scores", default=HF_SCORES, help="folder holding gpn-star-hg38-<model>-200m/llr/")
args = ap.parse_args()

# every column read as text; "#" lines (a MAF's "#version" header) skipped
mut = pl.read_csv(args.mutations, separator="\t", infer_schema_length=0, comment_prefix="#")
col = {c: c if c in mut.columns else maf for c, maf in MAF_NAMES.items()}
if any(c not in mut.columns for c in col.values()):
    sys.exit("missing columns: need chrom, pos, ref, alt (or MAF Chromosome, Start_Position, Reference_Allele, "
             "Tumor_Seq_Allele2)")
mut = mut.with_row_index("_row")

# single-nucleotide variants, chromosome names without "chr"
snv = (mut.select("_row", *[pl.col(col[c]).alias(c) for c in MAF_NAMES])
       .with_columns(pl.col("chrom").str.replace("^chr", ""), pl.col("pos").cast(pl.Int64, strict=False))
       .filter(pl.col("ref").is_in(BASES) & pl.col("alt").is_in(BASES) & pl.col("pos").is_not_null()))

if args.hg19:
    from pyliftover import LiftOver
    lifter = LiftOver(args.chain) if args.chain else LiftOver("hg19", "hg38")
    lifted = {}
    for c, p in snv.select("chrom", "pos").unique().iter_rows():
        hit = lifter.convert_coordinate("chr" + c, p - 1)
        lifted[(c, p)] = (hit[0][0].replace("chr", ""), hit[0][1] + 1) if hit else (None, None)
    snv = snv.with_columns(
        pl.Series("chrom38", [lifted[k][0] for k in zip(snv["chrom"], snv["pos"])], dtype=pl.Utf8),
        pl.Series("pos38", [lifted[k][1] for k in zip(snv["chrom"], snv["pos"])], dtype=pl.Int64))
else:
    snv = snv.with_columns(pl.col("chrom").alias("chrom38"), pl.col("pos").alias("pos38"))
snv = snv.filter(pl.col("pos38").is_not_null())

# read the scores at the needed positions, one chromosome at a time
score = {}       # (chrom, pos, ref, alt) -> (m447, p243, v100)
ref_at = {}      # (chrom, pos) -> hg38 reference base
for chrom in snv["chrom38"].unique().to_list():
    if chrom not in CHROMS:
        print(f"[skip] no GPN-Star scores for chromosome {chrom}", file=sys.stderr)
        continue
    positions = snv.filter(pl.col("chrom38") == chrom)["pos38"].unique().to_list()
    tables = []
    for m in MODELS:
        path = f"{args.scores}/gpn-star-hg38-{m}-200m/llr/llr_chr{chrom}.parquet"
        t = (pl.scan_parquet(path).select("pos", "ref", "alt", "llr_calibrated")
             .filter(pl.col("pos").is_in(positions)).collect())
        tables.append(t.rename({"llr_calibrated": m}))
    t = tables[0].join(tables[1], on=["pos", "ref", "alt"], how="left").join(tables[2], on=["pos", "ref", "alt"], how="left")
    for pos, ref, alt, a, b, c in t.iter_rows():
        score[(chrom, pos, ref, alt)] = (a, b, c)
        ref_at[(chrom, pos)] = ref
    print(f"[scores] chromosome {chrom}: {len(positions):,} positions", file=sys.stderr)


def lookup(chrom, pos, ref, alt):
    """Match the input allele to the hg38 score table: same strand, complemented strand, or (if the
    reference base changed between builds) the input alternate allele against the hg38 reference."""
    ref38 = ref_at.get((chrom, pos))
    if ref38 is None:
        return None
    if ref == ref38:
        return score.get((chrom, pos, ref38, alt))
    if ref.translate(COMP) == ref38:
        return score.get((chrom, pos, ref38, alt.translate(COMP)))
    for a in (alt, alt.translate(COMP)):
        if a != ref38 and (chrom, pos, ref38, a) in score:
            return score[(chrom, pos, ref38, a)]
    return None


hits = [lookup(*r) for r in snv.select("chrom38", "pos38", "ref", "alt").iter_rows()]
found = pl.DataFrame({"_row": snv["_row"],
                      **{m: [h[i] if h else None for h in hits] for i, m in enumerate(MODELS)}},
                     schema={"_row": pl.UInt32, **{m: pl.Float64 for m in MODELS}})
out = mut.drop([m for m in MODELS if m in mut.columns]).join(found, on="_row", how="left").sort("_row").drop("_row")
out.write_csv(args.output, separator="\t", null_value="")
n_scored = found.filter(pl.col("v100").is_not_null()).height
print(f"[done] {mut.height:,} mutations, {snv.height:,} SNVs, {n_scored:,} scored -> {args.output}", file=sys.stderr)
