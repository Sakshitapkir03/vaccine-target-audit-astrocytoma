"""
05_estimate_purity.py — estimate tumour purity from each VCF's own VAF spread.

Why per-VCF and not one number: the two labs sequenced DIFFERENT BLOCKS of the
same resection (the UCSF addendum sends block B3 to CeGaT; the BostonGene FFPE
slide is block B4). An infiltrative astrocytoma has tumour cells mixed with
normal brain, so tumour content differs block to block. One purity figure
applied to both labs is wrong by construction.

Method. In a balanced diploid region a clonal heterozygous mutation sits at
    VAF ~= purity / 2
so the upper mode of the VAF distribution estimates purity/2. We take the mode
of a kernel density estimate over the PASS calls, and also report the 90th
percentile as a cruder second view. Both are ESTIMATES with real error bars:
they assume most PASS calls are clonal, diploid and single-copy, which is not
true of every call.

This does not replace a stated tumour content from the lab. It is a check, and
a fallback while that number is unavailable.

Usage:
    python src/05_estimate_purity.py --data-dir data
"""

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util

_spec = importlib.util.spec_from_file_location(
    "build", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "02_build_audit.py"))
_build = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_build)
parse_vcf = _build.parse_vcf


def kde_mode(x, lo=0.02, hi=0.95, n=1000):
    """Mode of a gaussian KDE over the VAFs, without scipy."""
    x = np.asarray([v for v in x if lo <= v <= hi], dtype=float)
    if len(x) < 10:
        return None
    # Silverman's rule
    bw = 1.06 * np.std(x) * len(x) ** (-1 / 5)
    bw = max(bw, 1e-3)
    grid = np.linspace(lo, hi, n)
    dens = np.exp(-0.5 * ((grid[:, None] - x[None, :]) / bw) ** 2).sum(axis=1)
    return float(grid[int(np.argmax(dens))])


def histogram(x, bins=20, lo=0.0, hi=1.0, width=46):
    counts, edges = np.histogram(x, bins=bins, range=(lo, hi))
    top = counts.max() or 1
    for c, e in zip(counts, edges[:-1]):
        bar = "#" * int(round(width * c / top))
        print(f"  {e:0.2f}-{e + (hi - lo) / bins:0.2f} {bar} {c}")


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
        vafs = df.loc[df["VAF"].notna(), "VAF"].astype(float)
        vafs = vafs[(vafs > 0.02) & (vafs < 0.95)]
        name = os.path.basename(path)
        print("\n" + "=" * 70)
        print(name)
        print("=" * 70)
        print(f"calls with VAF: {len(vafs):,}  "
              f"median {vafs.median():.3f}  mean {vafs.mean():.3f}")
        histogram(vafs)

        mode = kde_mode(vafs)
        p90 = float(np.percentile(vafs, 90))
        est_mode = min(2 * mode, 1.0) if mode else None
        est_p90 = min(2 * p90, 1.0)
        print(f"\n  KDE mode VAF       {mode:.3f}" if mode else "\n  KDE mode: n/a")
        print(f"  -> purity (2*mode) {est_mode:.2f}" if est_mode else "")
        print(f"  90th pct VAF       {p90:.3f}")
        print(f"  -> purity (2*p90)  {est_p90:.2f}")
        rows.append({"vcf": name, "n_calls": len(vafs),
                     "median_vaf": round(float(vafs.median()), 3),
                     "mode_vaf": round(mode, 3) if mode else None,
                     "purity_from_mode": round(est_mode, 2) if est_mode else None,
                     "p90_vaf": round(p90, 3),
                     "purity_from_p90": round(est_p90, 2)})

    out = pd.DataFrame(rows)
    path = os.path.join(args.outdir, "purity_estimates.csv")
    out.to_csv(path, index=False)
    print("\n" + "=" * 70)
    print(out.to_string(index=False))
    print(f"\nwritten: {path}")
    print("""
CAVEATS — state these wherever the numbers are used:
  * assumes most PASS calls are clonal, diploid and single-copy; subclonal
    calls drag the mode down and so UNDERSTATE purity
  * the two labs sequenced different blocks (B3 vs B4), so the two estimates
    are not expected to agree, and neither is "the" purity of the tumour
  * a tumour content stated by the lab, if one exists, outranks this
  * FFPE and exome capture bias both distort the VAF spread
""")


if __name__ == "__main__":
    main()
