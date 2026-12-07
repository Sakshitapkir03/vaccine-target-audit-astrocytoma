"""
12_cellstate_expression.py — which tumour cell states express each target gene?

The brief asks for expression "in which tumor cell states (single-cell matrix)"
and says to give extra weight to the NPC-like, OPC-like and Dividing states,
since those stem-like and dividing cells tend to grow when IDH-mutant tumours
recur. A target expressed in differentiated tumour cells but not in those three
is weak exactly where recurrence comes from.

This reports, per cell state, the fraction of cells with any detected count of
each of the 11 vaccine target genes, plus mean normalised expression.

WHAT THIS CANNOT SAY. 10x Flex is probe-based and measures the GENE, not the
allele, so this cannot show whether the MUTANT copy is transcribed in a given
state. Nor is it clonality. It answers only: in which cells is this gene on.

Cells excluded, and why:
  * unlabelled cells (no annotation to group by)
  * the three doublet categories — two cells in one droplet, so their counts
    are a mixture and cannot be assigned to a state
Both counts are printed, not hidden.

Usage:
    python src/12_cellstate_expression.py --data-dir data
"""

import argparse
import glob
import os
import re

import numpy as np
import pandas as pd
import scanpy as sc

TARGETS = ["TP53", "PPP2R2B", "RFC1", "AGTPBP1", "MT-ND4", "ALS2",
           "BCL11A", "CFAP418", "WNK2", "IDH1", "NKD1"]

# The states the brief asks to weight: stem-like and dividing.
PRIORITY = ["NPC-like", "OPC-like", "Dividing"]

# Tumour states (as opposed to microglia, oligodendrocytes, neurons, vessels).
TUMOUR_STATES = ["NPC-like", "OPC-like", "AC-like", "MES-like", "Dividing"]

DOUBLET = re.compile(r"doublet", re.I)
MIN_CELLS = 50


def tidy(label):
    """Normalise a label: the Dividing one contains a literal newline."""
    s = str(label).replace("\\n", " ").replace("\n", " ")
    s = re.sub(r"\s+", " ", s).strip()
    if s.lower().startswith("dividing"):
        return "Dividing"
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--min-cells", type=int, default=MIN_CELLS)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    h5 = sorted(glob.glob(os.path.join(args.data_dir, "**",
                                       "*filtered*feature*.h5"), recursive=True))
    ann = sorted(glob.glob(os.path.join(args.data_dir, "**",
                                        "*celltype*annotation*.csv"),
                           recursive=True))
    if not h5:
        raise SystemExit(f"no filtered matrix (.h5) under {args.data_dir}/")
    if not ann:
        raise SystemExit(f"no cell-type annotation CSV under {args.data_dir}/")

    print(f"matrix:      {os.path.basename(h5[0])}")
    print(f"annotations: {os.path.basename(ann[0])}\n")

    adata = sc.read_10x_h5(h5[0])
    adata.var_names_make_unique()
    print(f"matrix: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    labels = pd.read_csv(ann[0])
    bcol = next(c for c in labels.columns if "barcode" in c.lower())
    lcol = next(c for c in labels.columns if "cell" in c.lower()
                and "type" in c.lower().replace(" ", ""))
    labels = labels[[bcol, lcol]].rename(columns={bcol: "bc", lcol: "label"})
    print(f"annotations: {len(labels):,} rows")

    # --- barcode agreement, stated rather than assumed -----------------
    overlap = len(set(labels["bc"]) & set(adata.obs_names))
    print(f"barcodes matching the matrix: {overlap:,} "
          f"({overlap / adata.n_obs:.1%} of cells)")
    if overlap < 0.5 * adata.n_obs:
        raise SystemExit(
            "REFUSING TO REPORT: fewer than half the barcodes match. The two "
            "files may not describe the same run.")

    labels["state"] = labels["label"].map(tidy)
    mapping = dict(zip(labels["bc"], labels["state"]))
    state = pd.Series([mapping.get(b) for b in adata.obs_names],
                      index=adata.obs_names)

    n_unlabelled = int(state.isna().sum() + (state == "nan").sum())
    is_doublet = state.fillna("").map(lambda s: bool(DOUBLET.search(s)))
    n_doublet = int(is_doublet.sum())
    print(f"\nexcluded: {n_unlabelled:,} unlabelled, "
          f"{n_doublet:,} doublets (mixed cells, cannot be assigned)")

    keep = state.notna() & (state != "nan") & ~is_doublet
    adata = adata[keep.values].copy()
    adata.obs["state"] = state[keep].values
    print(f"analysed: {adata.n_obs:,} cells")

    # --- probe coverage: a missing gene is unmeasured, not zero --------
    present = set(adata.var_names)
    missing = [g for g in TARGETS if g not in present]
    if missing:
        print(f"\nNOT ON THE PROBE PANEL (unmeasured, not absent): {missing}")
    genes = [g for g in TARGETS if g in present]

    counts = adata[:, genes].X
    counts = counts.tocsc() if hasattr(counts, "tocsc") else np.asarray(counts)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    norm = adata[:, genes].X

    states = sorted(adata.obs["state"].unique())
    rows_frac, rows_mean = [], []
    for st in states:
        mask = (adata.obs["state"] == st).values
        n = int(mask.sum())
        if n < args.min_cells:
            continue
        fr = {"state": st, "n_cells": n}
        mn = {"state": st, "n_cells": n}
        for i, g in enumerate(genes):
            c = counts[:, i]
            c = np.asarray(c.todense()).ravel() if hasattr(c, "todense") \
                else np.asarray(c).ravel()
            v = norm[:, i]
            v = np.asarray(v.todense()).ravel() if hasattr(v, "todense") \
                else np.asarray(v).ravel()
            fr[g] = round(float((c[mask] > 0).mean()), 4)
            mn[g] = round(float(v[mask].mean()), 4)
        rows_frac.append(fr)
        rows_mean.append(mn)

    frac = pd.DataFrame(rows_frac).set_index("state")
    mean = pd.DataFrame(rows_mean).set_index("state")
    frac.to_csv(os.path.join(args.outdir, "cellstate_fraction_expressing.csv"))
    mean.to_csv(os.path.join(args.outdir, "cellstate_mean_expression.csv"))

    pd.set_option("display.width", 220)
    print("\n" + "=" * 96)
    print("FRACTION OF CELLS EXPRESSING EACH TARGET GENE, BY CELL STATE")
    print("=" * 96)
    print(frac.to_string())

    # --- the question the brief actually asks --------------------------
    tum = [s for s in frac.index if s in TUMOUR_STATES]
    pri = [s for s in frac.index if s in PRIORITY]
    print("\n" + "=" * 96)
    print("TUMOUR STATES ONLY — stem-like and dividing weighted, as the brief asks")
    print("=" * 96)
    if not pri:
        print("none of NPC-like / OPC-like / Dividing passed the cell-count "
              "threshold; nothing is weighted")
    else:
        print(f"priority states present: {pri}")
        other = [s for s in tum if s not in pri]
        out = []
        for g in genes:
            p = float(frac.loc[pri, g].mean())
            o = float(frac.loc[other, g].mean()) if other else float("nan")
            out.append({"gene": g,
                        "stem_like_and_dividing": round(p, 4),
                        "other_tumour_states": round(o, 4),
                        "difference": round(p - o, 4) if other else None})
        cmp = pd.DataFrame(out).sort_values("stem_like_and_dividing")
        print()
        print(cmp.to_string(index=False))
        cmp.to_csv(os.path.join(args.outdir, "cellstate_priority.csv"),
                   index=False)
        low = cmp[cmp["stem_like_and_dividing"] < 0.10]
        if len(low):
            print("\nDetected in under 10% of stem-like/dividing cells:")
            for _, r in low.iterrows():
                print(f"  {r['gene']:<9} {r['stem_like_and_dividing']:.1%} "
                      f"of stem-like/dividing vs "
                      f"{r['other_tumour_states']:.1%} of other tumour states")
        else:
            print("\nNo target falls below 10% detection in the stem-like and "
                  "dividing states.")

    print(f"\nwritten: {args.outdir}/cellstate_fraction_expressing.csv, "
          f"cellstate_mean_expression.csv, cellstate_priority.csv")
    print("""
LIMITS
  * 10x Flex is probe-based: this measures the GENE, not the mutant allele.
  * FFPE single-cell has low per-cell sensitivity, so a low detected fraction
    understates true expression. Compare states with each other, not against
    an absolute cut-off.
  * Ambient (soup) RNA inflates detection of highly expressed genes across all
    states; MT-ND4 in particular is abundant and will look near-universal.
  * Dec 2023 tissue, before any treatment.
""")


if __name__ == "__main__":
    main()
