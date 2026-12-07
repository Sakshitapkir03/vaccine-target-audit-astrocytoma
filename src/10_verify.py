"""
10_verify.py — check the claims the audit makes against the source data.

The test suite proves the arithmetic is right. This checks that the arithmetic
was applied to the RIGHT ROWS, which is a different question and the one that
actually sinks analyses.

Checks
------
A. VARIANT IDENTITY. The audit matches VCF calls to vaccine targets by GENE
   SYMBOL. The data notes warn to compare by position and allele, not by
   annotation. If a gene carries several somatic calls, the audit takes the
   highest-VAF one, which may not be the vaccine's variant. This reports every
   gene with more than one call so the ambiguity is visible, and cross-checks
   the chosen call's protein change against the vaccine report's.

B. PUBLISHED RESPONSE COUNTS. The data notes state the lab's own totals:
   CD4/CD8 responding pools — V3 1/1 of 7, V7 4/2 of 10, V10 7/2 of 13,
   V13 4/1 of 16. Recomputing them from the table is a free correctness check.

C. EXPRESSION SPREAD. Every target came out "expressed". Print the actual
   NAF_RNA values so a uniform column can be judged rather than assumed.

D. HLA. Every target came out HLA-binding "yes". Print the predicted alleles
   and, if the HLA typing file is present, check each against his real type.

E. COPY NUMBER PROVENANCE. Report how many targets took a real segment and
   how many fell back to the default of 2.

F. PEPTIDE / MUTATION STRUCTURE. 18 peptides should map to 11 mutations.

Usage:
    python src/10_verify.py --data-dir data --audit results_bg/vaccine_target_audit.csv
"""

import argparse
import glob
import importlib.util
import os
import re
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "build", os.path.join(HERE, "02_build_audit.py"))
_build = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_build)
parse_vcf = _build.parse_vcf

ISSUES = []


def issue(msg):
    ISSUES.append(msg)
    print(f"  !! {msg}")


def ok(msg):
    print(f"  ok  {msg}")


def find(data_dir, *pats):
    hits = []
    for p in pats:
        hits += glob.glob(os.path.join(data_dir, "**", p), recursive=True)
    return sorted(set(hits))


# --------------------------------------------------------------- A
def check_variant_identity(data_dir, imm):
    print("\nA. VARIANT IDENTITY — is the audit scoring the right mutation?")
    print("-" * 70)
    vcfs = find(data_dir, "*.vcf")
    if not vcfs:
        issue("no VCFs found; clonality cannot be verified")
        return

    targets = imm[["gene", "protein_change", "dna_change"]].drop_duplicates()
    for path in vcfs:
        name = os.path.basename(path)
        df = parse_vcf(path)
        print(f"\n  [{name}]")
        for _, t in targets.iterrows():
            gene = str(t["gene"]).upper()
            if gene.startswith("MT-"):
                continue
            hits = df[df["gene_vcf"].str.upper() == gene]
            if hits.empty:
                issue(f"{name}: {gene} not called — audit falls back to "
                      f"NAF_DNA or scores nothing")
                continue
            if len(hits) > 1:
                vafs = ", ".join(f"{v:.3f}" for v in
                                 sorted(hits["VAF"].dropna(), reverse=True))
                issue(f"{name}: {gene} has {len(hits)} calls (VAFs {vafs}). "
                      f"The audit takes the highest, which may not be the "
                      f"vaccine variant {t['protein_change']}")
                for _, h in hits.iterrows():
                    print(f"        {h['CHROM']}:{h['POS']} {h['REF']}>"
                          f"{h['ALT']} VAF={h['VAF']} prot={h['prot_vcf']}")
            else:
                h = hits.iloc[0]
                # Compare residue numbers where both are available; the labs
                # annotate on different transcripts so the NUMBER can legally
                # differ (the data notes give PPP2R2B as V293I/V370I/V304I).
                want = re.search(r"(\d+)", str(t["protein_change"]))
                got = re.search(r"(\d+)", str(h["prot_vcf"]))
                if want and got and want.group(1) != got.group(1):
                    print(f"     ~  {gene}: vaccine says "
                          f"{t['protein_change']}, VCF says {h['prot_vcf']} "
                          f"— transcript difference or wrong variant; "
                          f"confirm by position")
                else:
                    ok(f"{gene}: single call at {h['CHROM']}:{h['POS']}, "
                       f"VAF {h['VAF']}")


# --------------------------------------------------------------- B
PUBLISHED = {  # timepoint -> (CD4 responding pools, CD8, pools tested)
    "V3": (1, 1, 7), "V7": (4, 2, 10), "V10": (7, 2, 13), "V13": (4, 1, 16),
}


def check_published_counts(imm):
    print("\nB. PUBLISHED RESPONSE COUNTS — do we reproduce the lab's totals?")
    print("-" * 70)
    df = imm.copy()
    df["_resp"] = df["responder_SI_ge_2"].astype(str).str.lower().isin(
        {"true", "1", "yes"})
    for tp, (cd4_exp, cd8_exp, pools_exp) in PUBLISHED.items():
        sub = df[df["timepoint"].astype(str) == tp]
        if sub.empty:
            issue(f"{tp}: not present in the table")
            continue
        pools = sub["pool"].astype(str).nunique()
        cd4 = sub[(sub["cell_type"] == "CD4") & sub["_resp"]][
            "pool"].astype(str).nunique()
        cd8 = sub[(sub["cell_type"] == "CD8") & sub["_resp"]][
            "pool"].astype(str).nunique()
        got, exp = (cd4, cd8, pools), (cd4_exp, cd8_exp, pools_exp)
        if got == exp:
            ok(f"{tp}: CD4 {cd4}/ CD8 {cd8} of {pools} pools — matches the "
               f"published summary")
        else:
            issue(f"{tp}: computed CD4 {cd4}, CD8 {cd8}, {pools} pools; "
                  f"published {cd4_exp}, {cd8_exp}, {pools_exp}")


# --------------------------------------------------------------- C
def check_expression(audit, imm):
    print("\nC. EXPRESSION — is the uniform 'expressed' column real?")
    print("-" * 70)
    cols = [c for c in audit.columns if c.startswith("expressed")]
    vals = audit[["peptide_no", "gene", "NAF_RNA", "NAF_DNA"] + cols]
    print(vals.to_string(index=False))
    rna = pd.to_numeric(audit["NAF_RNA"], errors="coerce")
    if rna.notna().sum() == 0:
        issue("no NAF_RNA values at all — the expression column is vacuous")
    else:
        print(f"\n  NAF_RNA: n={rna.notna().sum()}, min={rna.min():.3f}, "
              f"median={rna.median():.3f}, max={rna.max():.3f}")
        if rna.min() >= 0.05:
            issue(f"every value is above the 0.05 threshold, so the "
                  f"expression criterion never discriminates. It is not "
                  f"wrong, but it carries no information here — say so.")
        else:
            ok("the threshold separates at least some targets")
    mito = audit[audit["gene"].astype(str).str.upper().str.startswith("MT-")]
    if len(mito):
        mr = pd.to_numeric(mito["NAF_RNA"], errors="coerce")
        if mr.notna().any():
            print(f"\n  MT-ND4 NAF_RNA = {list(mr.dropna())} — this comes "
                  f"from the vaccine report, not from the VCFs, so mito "
                  f"EXPRESSION is scored while mito CLONALITY is not. "
                  f"Make that explicit in the report.")


# --------------------------------------------------------------- D
def check_hla(data_dir, audit):
    print("\nD. HLA — are predicted alleles consistent with his typing?")
    print("-" * 70)
    print(audit[["peptide_no", "gene", "HLA", "hla_class"]].to_string(
        index=False))
    files = find(data_dir, "*HLA*.csv", "*hla*.csv")
    if not files:
        issue("HLA typing file not downloaded — the HLA column is taken on "
              "trust from the vaccine report and has NOT been verified")
        return
    hla = pd.read_csv(files[0])
    # Trailing rows of the typing file are free-text notes, not alleles.
    rows = hla[hla.get("Allele_1").notna()] if "Allele_1" in hla.columns else hla
    print(f"\n  typing file: {os.path.basename(files[0])}")
    cols = [c for c in ("Gene", "HLA_class", "Allele_1", "Allele_2")
            if c in rows.columns] or list(rows.columns)[:4]
    print(rows[cols].to_string(index=False))
    text = " ".join(str(v) for v in rows.values.ravel() if pd.notna(v))
    checked = matched = 0
    for _, r in audit.iterrows():
        raw = str(r["HLA"]).strip()
        # Split "C*12:02, C*12:03" into alleles; skip bare class designations.
        alleles = [a.strip().replace("HLA-", "") for a in raw.split(",")
                   if "*" in a]
        if not alleles:
            continue
        for a in alleles:
            checked += 1
            if a in text:
                matched += 1
            else:
                issue(f"peptide {r['peptide_no']}: predicted {a} is NOT in "
                      f"his germline typing")
    if checked and matched == checked:
        ok(f"all {checked} predicted class I alleles appear in his germline "
           f"typing")
    n_class_only = int((audit["HLA_binding?"].astype(str)
                        .str.startswith("class only")).sum()) \
        if "HLA_binding?" in audit.columns else 0
    if n_class_only:
        issue(f"{n_class_only} peptide(s) record only an HLA class, not an "
              f"allele, so their binding prediction cannot be verified")
    print("\n  NOTE: this is the GERMLINE type. Whether the tumour has lost "
          "an HLA copy or its expression is a separate, unassessed question.")


# --------------------------------------------------------------- E
def check_cn(audit):
    print("\nE. COPY NUMBER — real segments or silent defaults?")
    print("-" * 70)
    if "cn_source" not in audit.columns:
        issue("no cn_source column")
        return
    print(audit[["peptide_no", "gene", "copy_number", "cn_source"]].to_string(
        index=False))
    src = audit["cn_source"].astype(str)
    defaults = src.str.contains("default", case=False)
    n = int(defaults.sum())
    if n:
        issue(f"{n} target(s) used the DEFAULT copy number of 2 because no "
              f"segment overlapped. Their clonality assumes diploid without "
              f"evidence.")
    else:
        ok("every scored target took copy number from a real segment")
    dis = int(src.str.contains("disagree", case=False).sum())
    if dis:
        issue(f"{dis} target(s) sit where the two .cns files disagree")


# --------------------------------------------------------------- F
def check_structure(imm, audit):
    print("\nF. STRUCTURE — 18 peptides from 11 mutations?")
    print("-" * 70)
    n_pep = imm["peptide_no"].nunique()
    muts = imm[["gene", "protein_change"]].drop_duplicates()
    print(f"  peptides: {n_pep}   distinct gene+protein changes: {len(muts)}")
    print(muts.to_string(index=False))
    if n_pep != 18:
        issue(f"expected 18 peptides, found {n_pep}")
    else:
        ok("18 peptides")
    if len(muts) != 11:
        issue(f"expected 11 mutations, found {len(muts)}")
    else:
        ok("11 mutations")
    if len(audit) != n_pep:
        issue(f"audit has {len(audit)} rows for {n_pep} peptides")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--audit", default="results_bg/vaccine_target_audit.csv")
    args = ap.parse_args()

    imm_files = find(args.data_dir, "*immune_monitoring*peptide*.csv")
    if not imm_files:
        raise SystemExit("immune-monitoring CSV not found")
    imm = pd.read_csv(imm_files[0])
    audit = pd.read_csv(args.audit)

    print("=" * 70)
    print("VERIFICATION — are the right rows being scored?")
    print("=" * 70)

    check_structure(imm, audit)
    check_published_counts(imm)
    check_variant_identity(args.data_dir, imm)
    check_expression(audit, imm)
    check_hla(args.data_dir, audit)
    check_cn(audit)

    print("\n" + "=" * 70)
    if ISSUES:
        print(f"{len(ISSUES)} ISSUE(S) FOUND — each must be resolved or stated "
              f"as a limitation before any claim is published:\n")
        for i, m in enumerate(ISSUES, 1):
            print(f"  {i}. {m}")
        return 1
    print("No issues found. Every checked assumption holds against the "
          "source data.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
