"""
03_controls.py — is the pipeline being fed the right inputs?

This script was originally written to assert that IDH1 R132H and TP53 R273C
both come out clonal, on the reasoning that they are founding events. The data
does not support that for IDH1, and the reason is informative rather than a
bug, so the control has been rewritten.

What changed, and why
---------------------
Purity here is anchored on ATRX (X-linked, hemizygous in a male, so purity =
VAF with no multiplicity assumption). Asserting afterwards that ATRX is clonal
would be circular: it is clonal by construction. The non-circular checks are:

  1. AGREEMENT. ATRX and TP53 have independently documented copy states
     (hemizygous; copy-neutral LOH of 17p). Each implies a purity. If the two
     disagree badly within one file, an input is wrong.

  2. POSSIBILITY. No variant may have a CCF above 1. In particular, whatever
     purity is chosen must not make ATRX impossible — which is what bounds
     the purity from below.

  3. IDH1 IS MEASURED, NOT ASSERTED. Its CCF is reported, not required to be
     1. In every assay released here it comes out below ATRX and TP53. That
     is an observation to report with alternative explanations, not a failing
     control.

Usage:
    python src/03_controls.py --audit results/vaccine_target_audit.csv
    python src/03_controls.py --sweep
"""

import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audit_lib import (CCF_IMPOSSIBLE, cancer_cell_fraction, clonality_call)

# Marker: implied purity = multiplier * VAF, given documented copy state.
ANCHORS = {
    "ATRX": (1.0, "X-linked, male: hemizygous"),
    "TP53": (1.0, "copy-neutral LOH of 17p (UCSF500)"),
}
AGREEMENT_TOLERANCE = 0.15


def check(audit_path):
    df = pd.read_csv(audit_path)
    print(f"checking {audit_path}\n")
    failures = []

    # --- 1. no impossible CCFs anywhere -----------------------------
    bad = df[df["clonal?"].astype(str).str.startswith("check inputs")]
    if len(bad):
        failures.append("impossible CCFs present")
        print(f"[FAIL   ] {len(bad)} target(s) have CCF > {CCF_IMPOSSIBLE}:")
        for _, r in bad.iterrows():
            print(f"           peptide {r['peptide_no']} {r['gene']} "
                  f"CCF={r['CCF']}")
        print("           an input (purity or copy number) is wrong\n")
    else:
        print(f"[PASS   ] no CCF exceeds {CCF_IMPOSSIBLE}\n")

    # --- 2. anchors agree with each other ----------------------------
    implied = {}
    for gene, (mult, basis) in ANCHORS.items():
        rows = df[df["gene"].astype(str).str.upper() == gene]
        rows = rows[rows["VAF_used"].notna()]
        if rows.empty:
            print(f"[SKIP   ] {gene}: not in the audit table")
            continue
        vaf = float(rows.iloc[0]["VAF_used"])
        implied[gene] = min(mult * vaf, 1.0)
        print(f"[INFO   ] {gene}: VAF {vaf:.3f} -> implied purity "
              f"{implied[gene]:.2f}   ({basis})")

    if len(implied) >= 2:
        spread = max(implied.values()) - min(implied.values())
        if spread <= AGREEMENT_TOLERANCE:
            print(f"[PASS   ] anchors agree within {spread:.2f} "
                  f"(tolerance {AGREEMENT_TOLERANCE})\n")
        else:
            failures.append("anchors disagree")
            print(f"[FAIL   ] anchors disagree by {spread:.2f} — the VAFs may "
                  f"come from different files/blocks, or a copy state is "
                  f"wrong\n")

    # --- 3. IDH1 reported, not required ------------------------------
    idh = df[df["gene"].astype(str).str.upper() == "IDH1"]
    if len(idh):
        r = idh.iloc[0]
        print(f"[REPORT ] IDH1 R132H: VAF={r['VAF_used']} m={r['multiplicity']} "
              f"CCF={r['CCF']} -> {r['clonal?']}")
        if implied:
            anchor = min(implied.values())
            try:
                ccf = float(r["CCF"])
                if ccf < 0.80:
                    print(f"           IDH1 sits below the anchors. Any purity "
                          f"low enough to make IDH1 clonal would push the "
                          f"hemizygous anchor above CCF 1, which is "
                          f"impossible — so this is a measurement, not an "
                          f"artefact of the purity choice.")
                    print(f"           Report it with alternatives: locus-"
                          f"specific technical bias, block admixture, or a "
                          f"genuine subpopulation. Do not assert any one.")
            except (TypeError, ValueError):
                pass
    print()

    if failures:
        print("=" * 68)
        print("CONTROLS FAILED:", "; ".join(failures))
        print("Do not interpret the audit table until these are resolved.")
        print("=" * 68)
        return 1
    print("controls passed — inputs are self-consistent")
    print("NOTE: this does not prove the purity is correct, only that the")
    print("documented-copy-state markers agree and nothing is impossible.")
    return 0


def sweep():
    print("How purity and copy number change the clonality call")
    print("(VAF 0.288 — IDH1 R132H in the BostonGene PASS set)\n")
    print(f"{'purity':>7} {'CN=2':>22} {'CN=3':>22}")
    for purity in (0.42, 0.50, 0.58, 0.68, 0.72, 0.80, 0.90):
        cells = []
        for cn in (2, 3):
            ccf = cancer_cell_fraction(0.288, purity=purity, cn_tumor=cn)
            cells.append(f"{ccf:.2f} ({clonality_call(ccf)})")
        print(f"{purity:>7.2f} {cells[0]:>22} {cells[1]:>22}")
    print("\nThe purity is bounded from below by the hemizygous ATRX marker:")
    print("any value under its VAF would give ATRX a CCF above 1.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--audit", default="results/vaccine_target_audit.csv")
    ap.add_argument("--sweep", action="store_true")
    args = ap.parse_args()

    if args.sweep:
        sweep()
        return 0
    if not os.path.exists(args.audit):
        print(f"No audit table at {args.audit}. Run 02_build_audit.py first.\n")
        sweep()
        return 1
    return check(args.audit)


if __name__ == "__main__":
    sys.exit(main())
