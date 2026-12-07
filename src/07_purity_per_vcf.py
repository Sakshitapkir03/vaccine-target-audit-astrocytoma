"""
07_purity_per_vcf.py — derive tumour purity SEPARATELY for each VCF.

Why this exists
---------------
06_purity_from_markers.py derives purity from VAFs printed in the UCSF500
report. Applying that figure to a different lab's VAFs mixes assays, and the
assays do not agree: UCSF500 puts IDH1 R132H at 0.35, while the BostonGene
call set has it at ~0.29 — the same mutation in the same tumour. Different
capture kits, different blocks (CeGaT got block B3; UCSF500 used B4),
different pipelines.

So each VCF gets its own purity, derived from the marker variants present in
that same file, under the copy states the UCSF500 report documents:

    ATRX  X-linked in a male -> hemizygous        purity = VAF
    TP53  copy-neutral LOH of 17p, wild-type lost purity = VAF
    IDH1  heterozygous, chr2 not among losses     purity = 2 * VAF

All three are founding/defining events in an IDH-mutant astrocytoma, so
assuming CCF = 1 for them is as safe as this tumour allows. Where the three
disagree within one file, that disagreement is the uncertainty — report it
rather than averaging it away.

Usage:
    python src/07_purity_per_vcf.py --data-dir data
"""

import argparse
import glob
import importlib.util
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "build", os.path.join(HERE, "02_build_audit.py"))
_build = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_build)
parse_vcf = _build.parse_vcf

# gene -> (purity multiplier, documented basis)
MARKERS = {
    "ATRX": (1.0, "X-linked, male: hemizygous, no wild-type allele"),
    "TP53": (1.0, "copy-neutral LOH of 17p; wild-type allele lost"),
    "IDH1": (2.0, "heterozygous, chr2 not among the reported losses"),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    vcfs = sorted(glob.glob(os.path.join(args.data_dir, "**", "*.vcf"),
                            recursive=True))
    if not vcfs:
        raise SystemExit(f"no VCFs under {args.data_dir}/")

    rows = []
    for path in vcfs:
        df = parse_vcf(path)
        name = os.path.basename(path)
        print("\n" + "=" * 78)
        print(name)
        print("=" * 78)
        found = {}
        for gene, (mult, basis) in MARKERS.items():
            hit = df[(df["gene_vcf"].str.upper() == gene) & df["VAF"].notna()]
            if hit.empty:
                print(f"  {gene:<6} not called in this file")
                continue
            vaf = float(hit.sort_values("VAF", ascending=False).iloc[0]["VAF"])
            purity = min(mult * vaf, 1.0)
            found[gene] = purity
            print(f"  {gene:<6} VAF {vaf:0.3f}  -> purity {purity:0.2f}   {basis}")
            rows.append({"vcf": name, "marker": gene, "vaf": round(vaf, 3),
                         "implied_purity": round(purity, 3), "basis": basis})

        if found:
            lo, hi = min(found.values()), max(found.values())
            best = found.get("ATRX", found.get("TP53", list(found.values())[0]))
            anchor = ("ATRX" if "ATRX" in found
                      else "TP53" if "TP53" in found else list(found)[0])
            print(f"\n  range {lo:0.2f}–{hi:0.2f}   anchor ({anchor}) {best:0.2f}")
            if hi - lo > 0.10:
                print("  NB markers disagree by more than 0.10 in this file. "
                      "Use the range, not a point estimate, and say so.")
            print(f"\n  suggested run:\n"
                  f"    python src/02_build_audit.py --data-dir {args.data_dir} "
                  f"--purity {best:0.2f}")
        else:
            print("  no markers found; cannot derive purity from this file")

    out = pd.DataFrame(rows)
    path = os.path.join(args.outdir, "purity_per_vcf.csv")
    out.to_csv(path, index=False)
    print("\n" + "=" * 78)
    print(out.to_string(index=False) if len(out) else "(nothing derived)")
    print(f"\nwritten: {path}")
    print("""
HOW TO USE THIS
  The audit currently applies ONE purity to every VAF. Where the per-file
  figures differ materially, that is a limitation to state in the report: the
  clonality of a target called only by one lab inherits that lab's purity
  uncertainty. Run the audit at each file's anchor purity and report only the
  calls that survive both.
""")


if __name__ == "__main__":
    main()
