#!/usr/bin/env python3
"""Quick test of the GPN-Star score lookup. Run this before scoring a full mutation list.

Scores six well-known variants (five cancer hotspots and one common germline polymorphism) from the public
GPN-Star release on Hugging Face and compares them with the expected values. Takes a minute or two.

    python test/test_lookup.py                  # hg38 input, remote scores
    python test/test_lookup.py --hg19           # also test the hg19 -> hg38 liftover (needs pyliftover)
    python test/test_lookup.py --scores DIR     # test a local download of the scores instead
"""
import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--hg19", action="store_true")
ap.add_argument("--scores", default=None)
args = ap.parse_args()

expected = pl.read_csv(HERE / "expected_scores.tsv", separator="\t")
failed = False
with tempfile.TemporaryDirectory() as tmp:
    for build in ["hg38"] + (["hg19"] if args.hg19 else []):
        out = Path(tmp) / f"scored_{build}.tsv"
        cmd = [sys.executable, str(HERE.parent / "score_mutations.py"), str(HERE / f"test_mutations_{build}.tsv"), str(out)]
        cmd += (["--hg19"] if build == "hg19" else []) + (["--scores", args.scores] if args.scores else [])
        subprocess.run(cmd, check=True)
        got = pl.read_csv(out, separator="\t").join(expected, on=["gene", "protein_change"], suffix="_expected")
        for r in got.iter_rows(named=True):
            ok = all(r[m] is not None and abs(r[m] - r[f"{m}_expected"]) < 1e-3 for m in ("m447", "p243", "v100"))
            failed |= not ok
            print(f"[{'ok' if ok else 'FAIL'}] {build} {r['gene']} {r['protein_change']}: "
                  f"m447 {r['m447']}  p243 {r['p243']}  v100 {r['v100']}")
print("\nPASS: GPN-Star lookup works" if not failed else "\nFAIL: scores missing or different from expected")
sys.exit(1 if failed else 0)
