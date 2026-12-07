"""
06_purity_from_markers.py — tumour purity from marker variants of known
copy state, using figures printed in the UCSF500 report (block B4).

This is preferred over 05_estimate_purity.py (which infers purity from the
shape of the whole VAF distribution) because each marker here has a copy
state documented by the lab, so the arithmetic has no free parameters.

Markers, and why each is usable
-------------------------------
ATRX c.662+2T>C, VAF 0.80, 495 reads
    X-linked in a male patient, so ONE copy and no wild-type allele in tumour
    cells. Every mutant read comes from a tumour cell and every tumour read is
    mutant:        VAF = purity          -> purity = 0.80
    This is the cleanest of the three: no multiplicity assumption at all.

TP53 p.R273C, VAF 0.84, 1335 reads
    The report documents copy-neutral LOH of 17p with loss of the remaining
    wild-type allele: two copies, both mutant.
                   VAF = 2p / (2p + 2(1-p)) = p   -> purity = 0.84

IDH1 p.R132H, VAF 0.35, 661 reads
    Heterozygous, chr2, which is not among the losses the report lists
    (3, 8p, distal 9p, distal 10q, 11, 12q, distal 21q), so diploid with one
    mutant copy:   VAF = p/2              -> purity = 0.70

All three assume the variant is clonal. IDH1 and TP53 are founding events in
an IDH-mutant astrocytoma, and ATRX is part of the defining triad, so that
assumption is as safe as it gets in this tumour.

Scope
-----
These VAFs are from UCSF500 on block B4. The BostonGene FFPE slide is also
block B4 (S23-42259 B4); the UCSF addendum sends block B3 to CeGaT. An
infiltrative astrocytoma varies in tumour content between blocks, so this
purity should NOT be assumed to hold for the CeGaT exome.

Usage:
    python src/06_purity_from_markers.py
"""

import argparse

import pandas as pd

# VAF, copies of the mutant allele in a tumour cell, total copies in a tumour
# cell, copies in a normal cell, and why.
MARKERS = [
    {"variant": "ATRX c.662+2T>C", "vaf": 0.80, "reads": 495,
     "m": 1, "cn_t": 1, "cn_n": 1,
     "basis": "X-linked, male: hemizygous, no wild-type allele"},
    {"variant": "TP53 p.R273C", "vaf": 0.84, "reads": 1335,
     "m": 2, "cn_t": 2, "cn_n": 2,
     "basis": "copy-neutral LOH of 17p; wild-type allele lost"},
    {"variant": "IDH1 p.R132H", "vaf": 0.35, "reads": 661,
     "m": 1, "cn_t": 2, "cn_n": 2,
     "basis": "heterozygous, chr2 not among the reported losses"},
]


def purity_from(vaf, m, cn_t, cn_n):
    """Invert VAF = p*CCF*m / (p*cn_t + cn_n*(1-p)) for CCF = 1 (clonal)."""
    denom = vaf * (cn_t - cn_n) - m
    if denom == 0:
        return None
    return (-vaf * cn_n) / denom


def wilson(p_hat, n, z=1.96):
    """Binomial CI on the VAF, to carry read-depth uncertainty through."""
    d = 1 + z * z / n
    centre = (p_hat + z * z / (2 * n)) / d
    half = z * ((p_hat * (1 - p_hat) / n + z * z / (4 * n * n)) ** 0.5) / d
    return max(0.0, centre - half), min(1.0, centre + half)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()

    rows = []
    for mk in MARKERS:
        p = purity_from(mk["vaf"], mk["m"], mk["cn_t"], mk["cn_n"])
        lo_v, hi_v = wilson(mk["vaf"], mk["reads"])
        lo = purity_from(lo_v, mk["m"], mk["cn_t"], mk["cn_n"])
        hi = purity_from(hi_v, mk["m"], mk["cn_t"], mk["cn_n"])
        rows.append({
            "variant": mk["variant"], "VAF": mk["vaf"], "reads": mk["reads"],
            "mutant_copies": mk["m"], "tumour_CN": mk["cn_t"],
            "purity": round(min(p, 1.0), 3) if p else None,
            "purity_lo": round(min(lo, 1.0), 3) if lo else None,
            "purity_hi": round(min(hi, 1.0), 3) if hi else None,
            "basis": mk["basis"],
        })

    df = pd.DataFrame(rows)
    print("\nTUMOUR PURITY FROM MARKER VARIANTS (UCSF500, block B4)")
    print("=" * 94)
    print(df[["variant", "VAF", "reads", "mutant_copies", "tumour_CN",
              "purity", "purity_lo", "purity_hi"]].to_string(index=False))
    print()
    for _, r in df.iterrows():
        print(f"  {r['variant']:<18} {r['basis']}")

    vals = df["purity"].dropna()
    print(f"\n  range {vals.min():.2f}–{vals.max():.2f}, median {vals.median():.2f}")
    print("""
  ATRX is the strongest single estimate: hemizygous, so purity falls straight
  out of the VAF with no multiplicity assumption. ATRX (0.80) and TP53 (0.84)
  agree. IDH1 (0.70) sits lower; possible reasons, none resolvable here:
  a subclonal fraction of IDH1-wild-type cells, capture or alignment bias at
  the locus, or an unreported copy change on 2q. Carry 0.70–0.84 as the range
  rather than averaging it away.

  BLOCK SCOPE: these are block B4 figures. CeGaT sequenced block B3. Do not
  apply this purity to the CeGaT VAFs without saying so.
""")

    out = f"{args.outdir}/purity_from_markers.csv"
    df.to_csv(out, index=False)
    print(f"written: {out}")


if __name__ == "__main__":
    main()
