"""
13_depth_control.py — is the stem-like depletion real, or just capture depth?

12_cellstate_expression.py reports the fraction of cells in which each target
gene is detected, per state. That fraction depends on how many transcripts were
captured per cell. If the stem-like states were sequenced less deeply, EVERY
gene would look lower in them and the depletion would be an artefact.

This divides each gene's detection rate in a state by that state's genome-wide
detection rate (the fraction of all genes detected per cell). A target counts
as depleted only if it falls FURTHER than the baseline does.

Usage:
    python src/13_depth_control.py --data-dir data
"""

import argparse, glob, os, re
import numpy as np, pandas as pd, scanpy as sc

TARGETS = ["TP53", "PPP2R2B", "RFC1", "AGTPBP1", "MT-ND4", "ALS2",
           "BCL11A", "CFAP418", "WNK2", "IDH1", "NKD1"]
PRIORITY = ["NPC-like", "OPC-like", "Dividing"]
TUMOUR = ["NPC-like", "OPC-like", "AC-like", "MES-like", "Dividing"]
DOUBLET = re.compile(r"doublet", re.I)


def tidy(x):
    s = re.sub(r"\s+", " ", str(x).replace("\\n", " ").replace("\n", " ")).strip()
    return "Dividing" if s.lower().startswith("dividing") else s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--min-cells", type=int, default=50)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    h5 = sorted(glob.glob(f"{a.data_dir}/**/*filtered*feature*.h5", recursive=True))
    an = sorted(glob.glob(f"{a.data_dir}/**/*celltype*annotation*.csv", recursive=True))
    ad = sc.read_10x_h5(h5[0]); ad.var_names_make_unique()
    lab = pd.read_csv(an[0])
    bc = next(c for c in lab.columns if "barcode" in c.lower())
    lc = next(c for c in lab.columns if "cell" in c.lower() and "type" in c.lower().replace(" ", ""))
    m = dict(zip(lab[bc], lab[lc].map(tidy)))
    st = pd.Series([m.get(b) for b in ad.obs_names], index=ad.obs_names)
    keep = st.notna() & (st != "nan") & ~st.fillna("").map(lambda s: bool(DOUBLET.search(s)))
    ad = ad[keep.values].copy(); ad.obs["state"] = st[keep].values
    print(f"analysed {ad.n_obs:,} cells x {ad.n_vars:,} genes")

    X = ad.X
    ngene = np.asarray((X > 0).sum(axis=1)).ravel()
    tot = np.asarray(X.sum(axis=1)).ravel()
    genes = [g for g in TARGETS if g in set(ad.var_names)]
    sub = ad[:, genes].X
    det = {g: np.asarray((sub[:, i] > 0).todense()).ravel()
           if hasattr(sub, "todense") else np.asarray(sub[:, i] > 0).ravel()
           for i, g in enumerate(genes)}

    rows = []
    for s in sorted(ad.obs["state"].unique()):
        k = (ad.obs["state"] == s).values
        if k.sum() < a.min_cells:
            continue
        base = float(ngene[k].mean() / ad.n_vars)
        r = {"state": s, "n_cells": int(k.sum()),
             "median_counts": float(np.median(tot[k])),
             "median_genes": float(np.median(ngene[k])),
             "baseline_detection": round(base, 4)}
        for g in genes:
            r[g] = round(float(det[g][k].mean()), 4)
        rows.append(r)
    d = pd.DataFrame(rows).set_index("state")

    print("\n" + "=" * 92)
    print("DEPTH PER STATE")
    print("=" * 92)
    print(d[["n_cells", "median_counts", "median_genes",
             "baseline_detection"]].to_string())
    lo, hi = d["baseline_detection"].min(), d["baseline_detection"].max()
    print(f"\n  baseline detection ranges {lo:.1%} to {hi:.1%} — a {hi/lo:.2f}x spread")
    print("  Any apparent depletion smaller than this spread may be depth alone.")

    pri = [s for s in d.index if s in PRIORITY]
    oth = [s for s in d.index if s in TUMOUR and s not in PRIORITY]
    bp = float(d.loc[pri, "baseline_detection"].mean())
    bo = float(d.loc[oth, "baseline_detection"].mean())
    print(f"\n  stem-like/dividing baseline {bp:.1%}   other tumour states {bo:.1%}")

    out = []
    for g in genes:
        p = float(d.loc[pri, g].mean()); o = float(d.loc[oth, g].mean())
        out.append({"gene": g, "stem_like": round(p, 4), "other_tumour": round(o, 4),
                    "raw_diff": round(p - o, 4),
                    "ratio_stem": round(p / bp, 3), "ratio_other": round(o / bo, 3),
                    "depth_adjusted_diff": round(p / bp - o / bo, 3)})
    c = pd.DataFrame(out).sort_values("depth_adjusted_diff")
    print("\n" + "=" * 92)
    print("DEPTH-ADJUSTED COMPARISON")
    print("=" * 92)
    print(c.to_string(index=False))
    c.to_csv(f"{a.outdir}/cellstate_depth_adjusted.csv", index=False)

    print("\n" + "-" * 92)
    dep = c[c["depth_adjusted_diff"] < -0.10]
    if len(dep):
        print("DEPLETED in stem-like/dividing beyond what depth explains:")
        for _, r in dep.iterrows():
            print(f"  {r['gene']:<9} raw {r['stem_like']:.1%} vs {r['other_tumour']:.1%};"
                  f"  depth-adjusted {r['depth_adjusted_diff']:+.3f}")
    else:
        print("No target is depleted beyond what capture depth explains.")
    enr = c[c["depth_adjusted_diff"] > 0.10]
    if len(enr):
        print("\nENRICHED in stem-like/dividing, depth-adjusted:")
        for _, r in enr.iterrows():
            print(f"  {r['gene']:<9} raw {r['stem_like']:.1%} vs {r['other_tumour']:.1%};"
                  f"  depth-adjusted {r['depth_adjusted_diff']:+.3f}")
    print(f"\nwritten: {a.outdir}/cellstate_depth_adjusted.csv")
    print("\nLIMITS: adjusts for capture depth only — not gene length, probe\n"
          "efficiency, or composition differences between states.")


if __name__ == "__main__":
    main()
