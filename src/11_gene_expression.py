"""
11_gene_expression.py — gene-level expression for the 11 vaccine target genes.

The brief asks "is the gene expressed", at gene level, from the labs' expression
tables. This reads the CeGaT bulk RNA table and reports TPM for each target gene,
with its rank and percentile among all measured genes.

This is a different question from the mutant-allele RNA fraction (NAF_RNA) the
audit uses: NAF_RNA asks whether the MUTANT copy is transcribed, TPM asks how
much of the gene is transcribed at all. A gene can be highly expressed while the
mutant allele is barely represented, and the reverse.

PARSING. The file writes values as ' 64,340 ' — quoted, padded, with a comma.
A comma can be a thousands separator or a decimal point, and the two differ by
1000x. The script decides by checking the total: TPM is defined so that all
genes sum to 1,000,000. If the thousands reading gives that total, it is right.
The check is printed; if it fails, nothing is reported.

Usage:
    python src/11_gene_expression.py --data-dir data
"""

import argparse
import glob
import os

import pandas as pd

TARGETS = ["TP53", "PPP2R2B", "RFC1", "AGTPBP1", "MT-ND4", "ALS2",
           "BCL11A", "CFAP418", "WNK2", "IDH1", "NKD1"]

# Conventions, stated rather than assumed. Bulk TPM in tumour tissue:
EXPRESSED_MIN = 10.0
LOW_MAX = 1.0


def clean(v, thousands):
    """Parse one TPM cell.

    The file writes values as ' 64,340 ' and writes ZERO as ' -   '.
    A dash is a measured zero, not missing data: 33,348 of 62,700 genes are
    written that way, and dropping them would distort every rank and
    percentile. Non-finite values are refused so they cannot poison the
    parse check.
    """
    import math
    s = str(v).strip().strip('"').strip()
    if s in {'-', '--'} or set(s) == {'-'}:
        return 0.0
    if not s or s.lower() in {'nan', 'na', 'n/a', 'none'}:
        return None
    s = s.replace(',', '' if thousands else '.')
    try:
        f = float(s)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def call(tpm):
    if tpm is None:
        return "unknown"
    if tpm >= EXPRESSED_MIN:
        return "expressed"
    if tpm <= LOW_MAX:
        return "not expressed"
    return "low"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    hits = (glob.glob(os.path.join(args.data_dir, "**", "*TPM*.csv"),
                      recursive=True) +
            glob.glob(os.path.join(args.data_dir, "**", "*tpm*.csv"),
                      recursive=True))
    if not hits:
        raise SystemExit(f"no TPM table under {args.data_dir}/")
    path = sorted(set(hits))[0]
    raw = pd.read_csv(path)
    gcol, vcol = raw.columns[0], raw.columns[1]
    print(f"file: {os.path.basename(path)}")
    print(f"columns: {gcol!r}, {vcol!r}   rows: {len(raw):,}\n")

    # --- decide how the comma is used, by the total -------------------
    print("PARSE CHECK — TPM is defined so all genes sum to 1,000,000")
    totals = {}
    parsed = {}
    for thousands in (True, False):
        # NOT Series.map: pandas turns a returned None into NaN, and
        # NaN is not None, so unparseable rows would slip into the sum
        # and make it nan, defeating the check below.
        vals = [clean(x, thousands) for x in raw[vcol].tolist()]
        parsed[thousands] = vals
        totals[thousands] = sum(v for v in vals if v is not None)
        label = "comma = thousands separator" if thousands else "comma = decimal point"
        print(f"  {label:<30} total {totals[thousands]:,.0f}")
    thousands = abs(totals[True] - 1e6) < abs(totals[False] - 1e6)
    chosen = totals[thousands]
    import math
    if not all(math.isfinite(t) and t > 0 for t in totals.values()):
        raise SystemExit('  REFUSING TO REPORT: a total is not finite.')
    off = abs(chosen - 1e6) / 1e6
    print(f"\n  chosen: comma = "
          f"{'thousands separator' if thousands else 'decimal point'}, "
          f"total {chosen:,.0f} ({off:.1%} from 1,000,000)")
    if off > 0.05:
        raise SystemExit(
            "  REFUSING TO REPORT: neither reading sums near 1,000,000, so the "
            "units are not understood. Nothing is reported rather than report "
            "numbers that may be 1000x wrong.")
    print("  ok — the parse is consistent with the definition of TPM\n")

    df = pd.DataFrame({
        "gene": raw[gcol].astype(str).str.strip(),
        "tpm": parsed[thousands],
    }).dropna(subset=["tpm"])
    df = df.sort_values("tpm", ascending=False).reset_index(drop=True)
    df["rank"] = df.index + 1
    df["percentile"] = (1 - df.index / (len(df) - 1)) * 100

    rows = []
    for g in TARGETS:
        hit = df[df["gene"].str.upper() == g.upper()]
        if hit.empty:
            rows.append({"gene": g, "tpm": None, "rank": None,
                         "percentile": None, "call": "not in table"})
            continue
        r = hit.iloc[0]
        rows.append({"gene": g, "tpm": round(float(r["tpm"]), 2),
                     "rank": int(r["rank"]),
                     "percentile": round(float(r["percentile"]), 1),
                     "call": call(float(r["tpm"]))})

    out = pd.DataFrame(rows)
    print("GENE-LEVEL EXPRESSION, 11 VACCINE TARGET GENES")
    print("=" * 74)
    print(out.to_string(index=False))

    print(f"\nthresholds (conventions, fixed in advance): "
          f">= {EXPRESSED_MIN} TPM expressed, <= {LOW_MAX} not expressed")
    print(f"ranked among {len(df):,} measured genes; percentile 100 = highest")

    calls = out["call"].value_counts().to_dict()
    print(f"\ncalls: {calls}")
    weak = out[out["call"].isin(["not expressed", "low", "not in table"])]
    if len(weak):
        print("\nTargets this criterion flags:")
        for _, r in weak.iterrows():
            print(f"  {r['gene']:<9} {r['call']}"
                  + (f"  ({r['tpm']} TPM)" if r["tpm"] is not None else ""))
    else:
        print("\nNo target is flagged on gene-level expression: every target "
              "gene is expressed in bulk tumour RNA. Report that the criterion "
              "excludes nothing here, rather than that it was met.")

    p = os.path.join(args.outdir, "gene_expression.csv")
    out.to_csv(p, index=False)
    print(f"\nwritten: {p}")
    print("""
LIMITS
  * Bulk RNA from the Dec 2023 tumour: a mixture of tumour, immune and normal
    brain cells. A gene expressed by microglia, not tumour cells, still shows
    here. Which cell states express it needs the single-cell data.
  * Gene level only: this does not say the MUTANT copy is transcribed.
  * One lab, one block. The two labs' bulk RNA disagrees up to 47-fold on some
    genes, so a single-lab TPM is a weak basis for excluding a target.
""")


if __name__ == "__main__":
    main()
