"""
08_compare_labs.py — which calls survive in BOTH labs, independently?

The two labs sequenced different blocks of the same resection, were called by
different pipelines, and anchor to different tumour purities. A target whose
call is the same in both has survived two near-independent analyses. A target
whose call differs is lab- or block-dependent and must be reported that way.

Run the audit once per lab first, each at its own anchored purity:

    python src/02_build_audit.py --data-dir data --outdir results_bg \\
        --purity 0.68 --prefer-vcf BostonGene
    python src/02_build_audit.py --data-dir data --outdir results_cegat \\
        --purity 0.72 --prefer-vcf CeGaT
    python src/08_compare_labs.py

Two levels of agreement are reported, because they answer different questions:

  EXACT    the same bin in both (clonal / uncertain / subclonal / unknown)
  DIRECTIO the same side of the clonal line in both — i.e. both say "clonal"
           or both say "not clonal". Bin boundaries are conventions, so a
           target at CCF 0.50 in one lab and 0.49 in the other is not really
           a disagreement. This is the level most conclusions should use.
"""

import argparse
import os

import pandas as pd

BINS_NOT_CLONAL = {"subclonal", "uncertain"}


def side(call):
    c = str(call)
    if c == "clonal":
        return "clonal"
    if c in BINS_NOT_CLONAL:
        return "not clonal"
    return "unscored"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", default="results_bg/vaccine_target_audit.csv")
    ap.add_argument("--a-name", default="BostonGene")
    ap.add_argument("--b", default="results_cegat/vaccine_target_audit.csv")
    ap.add_argument("--b-name", default="CeGaT")
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    for p in (args.a, args.b):
        if not os.path.exists(p):
            raise SystemExit(f"missing {p} — run the per-lab audits first "
                             "(see the docstring at the top of this file)")

    A = pd.read_csv(args.a).set_index("peptide_no")
    B = pd.read_csv(args.b).set_index("peptide_no")

    rows = []
    for pep in sorted(set(A.index) & set(B.index)):
        a, b = A.loc[pep], B.loc[pep]
        exact = str(a["clonal?"]) == str(b["clonal?"])
        same_side = side(a["clonal?"]) == side(b["clonal?"])
        rows.append({
            "peptide_no": pep,
            "gene": a["gene"],
            "protein_change": a["protein_change"],
            f"{args.a_name}_call": a["clonal?"],
            f"{args.a_name}_CCF": a["CCF"],
            f"{args.b_name}_call": b["clonal?"],
            f"{args.b_name}_CCF": b["CCF"],
            "agreement": ("EXACT" if exact else
                          "SAME SIDE" if same_side else "DISAGREE"),
            "side": side(a["clonal?"]) if same_side else "—",
            "response": a["T-cell_response?"],
            "attribution": a["attribution"],
        })

    cmp = pd.DataFrame(rows)
    out = os.path.join(args.outdir, "cross_lab_comparison.csv")
    cmp.to_csv(out, index=False)

    show = ["peptide_no", "gene", "protein_change",
            f"{args.a_name}_call", f"{args.a_name}_CCF",
            f"{args.b_name}_call", f"{args.b_name}_CCF", "agreement"]
    print("=" * 108)
    print(f"CROSS-LAB COMPARISON  ({args.a_name} vs {args.b_name}, "
          "each at its own anchored purity)")
    print("=" * 108)
    print(cmp[show].to_string(index=False))

    print("\n" + "-" * 108)
    counts = cmp["agreement"].value_counts().to_dict()
    print("agreement:", counts)

    agree = cmp[cmp["agreement"].isin(["EXACT", "SAME SIDE"])]

    not_clonal = agree[agree["side"] == "not clonal"]
    if len(not_clonal):
        print("\nBELOW CLONAL IN BOTH LABS — reportable weak targets:")
        for _, r in not_clonal.iterrows():
            print(f"  peptide {r['peptide_no']:>2}  {r['gene']:<9} "
                  f"{r['protein_change']:<10} "
                  f"{args.a_name} {r[f'{args.a_name}_CCF']} / "
                  f"{args.b_name} {r[f'{args.b_name}_CCF']}"
                  f"   [{r['response']}]")

    clonal = agree[agree["side"] == "clonal"]
    if len(clonal):
        print("\nCLONAL IN BOTH LABS:")
        for _, r in clonal.iterrows():
            print(f"  peptide {r['peptide_no']:>2}  {r['gene']:<9} "
                  f"{r['protein_change']:<10} [{r['response']}]")

    unscored = agree[agree["side"] == "unscored"]
    if len(unscored):
        print("\nUNSCORED IN BOTH (reason recorded in the audit table):")
        for _, r in unscored.iterrows():
            print(f"  peptide {r['peptide_no']:>2}  {r['gene']} "
                  f"{r['protein_change']}")

    dis = cmp[cmp["agreement"] == "DISAGREE"]
    if len(dis):
        print("\nLAB-DEPENDENT — do NOT report a clonality call for these:")
        for _, r in dis.iterrows():
            print(f"  peptide {r['peptide_no']:>2}  {r['gene']:<9} "
                  f"{args.a_name} {r[f'{args.a_name}_call']} vs "
                  f"{args.b_name} {r[f'{args.b_name}_call']}")

    print(f"\nwritten: {out}")
    print("""
READ THIS BEFORE QUOTING ANY NUMBER
  Agreement across labs is evidence, not proof. Both labs sequenced the same
  resection, so a bias shared by both (FFPE damage, capture bias at a locus,
  a wrong documented copy state) would survive this check untouched. What it
  does rule out is a result that depends on one lab's pipeline or one block.
""")


if __name__ == "__main__":
    main()
