"""
test_pipeline.py — validate every stage against known ground truth.

Nothing here touches patient data. Each test builds inputs from a KNOWN
purity, copy number and multiplicity, then checks the pipeline recovers what
was put in. A test that only checks "it runs" is not a test; each assertion
below has a right answer derived independently of the code.

Run:
    python tests/test_pipeline.py
"""

import csv
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "src")
sys.path.insert(0, SRC)

import audit_lib as AL  # noqa: E402


def _load(name):
    spec = importlib.util.spec_from_file_location(
        name.replace(".py", ""), os.path.join(SRC, name))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


BUILD = _load("02_build_audit.py")

PASSED, FAILED = [], []


def check(name, cond, detail=""):
    if cond:
        PASSED.append(name)
        print(f"  PASS  {name}")
    else:
        FAILED.append((name, detail))
        print(f"  FAIL  {name}  {detail}")


def section(title):
    print(f"\n{title}\n" + "-" * len(title))


# ===================================================================== 1
def test_ccf_roundtrip():
    section("1. CCF arithmetic: build a VAF from known truth, recover it")

    def vaf_for(ccf, purity, cn_t, m, cn_n=2):
        """Forward model — independent of the code under test."""
        return purity * ccf * m / (purity * cn_t + cn_n * (1 - purity))

    cases = [
        # (ccf, purity, cn_tumour, multiplicity, label)
        (1.00, 0.80, 2, 1, "clonal het diploid, purity .80"),
        (1.00, 0.58, 2, 1, "clonal het diploid, purity .58"),
        (1.00, 0.80, 2, 2, "clonal, CN-LOH (two mutant copies)"),
        (1.00, 0.80, 1, 1, "clonal hemizygous"),
        (1.00, 0.80, 3, 1, "clonal in a 3-copy gain"),
        (0.40, 0.80, 2, 1, "subclonal at 40%"),
        (0.65, 0.70, 2, 1, "uncertain band"),
    ]
    for ccf, p, cn, m, label in cases:
        vaf = vaf_for(ccf, p, cn, m)
        back = AL.cancer_cell_fraction(vaf, purity=p, cn_tumor=cn,
                                       multiplicity=m)
        check(f"roundtrip {label}", abs(back - ccf) < 1e-9,
              f"vaf={vaf:.4f} expected {ccf} got {back:.4f}")

    # Hemizygous: VAF should equal purity exactly (the ATRX case)
    v = vaf_for(1.0, 0.80, 1, 1, cn_n=1)
    check("hemizygous VAF == purity", abs(v - 0.80) < 1e-9, f"got {v:.4f}")

    # CN-LOH: VAF should equal purity exactly (the TP53 case)
    v = vaf_for(1.0, 0.84, 2, 2)
    check("CN-LOH VAF == purity", abs(v - 0.84) < 1e-9, f"got {v:.4f}")

    # Het diploid: VAF should equal purity/2 (the IDH1 case)
    v = vaf_for(1.0, 0.70, 2, 1)
    check("het diploid VAF == purity/2", abs(v - 0.35) < 1e-9, f"got {v:.4f}")


# ===================================================================== 2
def test_multiplicity():
    section("2. Multiplicity estimation")

    m, _ = AL.estimate_multiplicity(0.40, purity=0.80, cn_tumor=2)
    check("het clonal at purity .80 -> m=1", m == 1, f"got {m}")

    m, _ = AL.estimate_multiplicity(0.80, purity=0.80, cn_tumor=2)
    check("CN-LOH clonal -> m=2", m == 2, f"got {m}")

    m, _ = AL.estimate_multiplicity(0.16, purity=0.80, cn_tumor=2)
    check("subclonal stays m=1", m == 1, f"got {m}")

    # Never exceed available copies
    m, _ = AL.estimate_multiplicity(0.95, purity=0.80, cn_tumor=1)
    check("m capped at copy number", m == 1, f"got {m}")

    # Raising must not push CCF above the impossible threshold when copies allow
    for vaf in (0.35, 0.45, 0.55, 0.65, 0.75, 0.85):
        m, _ = AL.estimate_multiplicity(vaf, purity=0.80, cn_tumor=2)
        ccf = AL.cancer_cell_fraction(vaf, purity=0.80, cn_tumor=2,
                                      multiplicity=m)
        check(f"CCF possible at VAF {vaf}", ccf <= AL.CCF_IMPOSSIBLE,
              f"m={m} ccf={ccf:.3f}")


# ===================================================================== 3
def test_calls_and_verdicts():
    section("3. Calls and verdicts")

    check("clonal boundary", AL.clonality_call(0.80) == "clonal")
    check("just below clonal", AL.clonality_call(0.799) == "uncertain")
    check("subclonal boundary", AL.clonality_call(0.499) == "subclonal")
    check("impossible flagged", AL.clonality_call(1.5).startswith("check"))
    check("None -> unknown", AL.clonality_call(None) == "unknown")

    v = AL.verdict("clonal", "expressed", True, "response")
    check("all four met -> strong", v.flag == "strong", v.note)

    v = AL.verdict("subclonal", "expressed", True, "response")
    check("subclonal -> weak", v.flag == "weak" and "clonality" in v.note,
          v.note)

    v = AL.verdict("unknown", "unknown", True, "response")
    check("unknowable -> not assessable", v.flag == "not assessable", v.note)

    v = AL.verdict("unknown", "expressed", True, "no response")
    check("partial assessment is disclosed",
          v.flag == "weak" and "could not score" in v.note, v.note)

    v = AL.verdict("clonal", "not expressed", True, "response")
    check("unexpressed -> weak", v.flag == "weak" and "expression" in v.note,
          v.note)


# ===================================================================== 4
def _write_vcf(path, rows, sample_order=("NORMAL", "TUMOR"), style="ANN"):
    """rows: (chrom, pos, gene, tumour_vaf, normal_vaf)"""
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write('##INFO=<ID=ANN,Number=.,Type=String,Description="a">\n')
        fh.write('##INFO=<ID=CSQ,Number=.,Type=String,Description="a">\n')
        fh.write('##FORMAT=<ID=AF,Number=A,Type=Float,Description="af">\n')
        fh.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="ad">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                 + "\t".join(sample_order) + "\n")
        for chrom, pos, gene, tv, nv in rows:
            ann = (f"{style}=A|missense_variant|MODERATE|{gene}|ENSG0|"
                   f"Transcript|ENST0|protein_coding")
            vals = {"NORMAL": f"{nv:.4f}", "TUMOR": f"{tv:.4f}"}
            cols = [vals.get(s, f"{tv:.4f}") for s in sample_order]
            fh.write(f"{chrom}\t{pos}\t.\tG\tA\t.\tPASS\t{ann}\tAF\t"
                     + "\t".join(cols) + "\n")


def test_vcf_parser():
    section("4. VCF parsing — the column that could silently ruin everything")

    tmp = tempfile.mkdtemp()
    # NORMAL first, as in the real files
    p1 = os.path.join(tmp, "normal_first_PASS.vcf")
    _write_vcf(p1, [("chr8", 95260472, "CFAP418", 0.171, 0.0068),
                    ("chr2", 208248388, "IDH1", 0.290, 0.0),
                    ("chr17", 7673802, "TP53", 0.840, 0.0)])
    df = BUILD.parse_vcf(p1)
    got = dict(zip(df["gene_vcf"], df["VAF"]))
    check("reads TUMOR when NORMAL is first",
          abs(got["CFAP418"] - 0.171) < 1e-6, f"got {got.get('CFAP418')}")
    check("does not read NORMAL", got["CFAP418"] > 0.1,
          "0.0068 would mean the germline column was used")
    check("IDH1 VAF parsed", abs(got["IDH1"] - 0.290) < 1e-6)

    # TUMOR first — must still work
    p2 = os.path.join(tmp, "tumor_first_PASS.vcf")
    _write_vcf(p2, [("chr8", 95260472, "CFAP418", 0.171, 0.0068)],
               sample_order=("TUMOR", "NORMAL"))
    df = BUILD.parse_vcf(p2)
    check("reads TUMOR when TUMOR is first",
          abs(float(df["VAF"].iloc[0]) - 0.171) < 1e-6,
          f"got {df['VAF'].iloc[0]}")

    # VEP CSQ style gene extraction
    p3 = os.path.join(tmp, "vep_PASS.vcf")
    _write_vcf(p3, [("chr8", 95260472, "CFAP418", 0.171, 0.0)], style="CSQ")
    df = BUILD.parse_vcf(p3)
    check("CSQ gene symbol at field 3",
          df["gene_vcf"].iloc[0] == "CFAP418", f"got {df['gene_vcf'].iloc[0]}")

    # Must refuse to guess when no sample is named TUMOR
    p4 = os.path.join(tmp, "ambiguous_PASS.vcf")
    _write_vcf(p4, [("chr1", 100, "GENEX", 0.3, 0.0)],
               sample_order=("SAMPLE_A", "SAMPLE_B"))
    refused = False
    try:
        BUILD.parse_vcf(p4)
    except SystemExit:
        refused = True
    check("refuses to guess the tumour column", refused,
          "silently picking column 0 would be a germline read")

    shutil.rmtree(tmp)


# ===================================================================== 5
def test_cn_lookup():
    section("5. Copy-number lookup and source reporting")

    import pandas as pd
    cns = pd.DataFrame([
        {"CHROM": "chr12", "start": 1, "end": 40_000_000, "cn": 3,
         "source": "CeGaT.cns"},
        {"CHROM": "chr12", "start": 1, "end": 40_000_000, "cn": 4,
         "source": "BG.cns"},
        {"CHROM": "chr8", "start": 1, "end": 150_000_000, "cn": 2,
         "source": "CeGaT.cns"},
    ])
    cn, src = BUILD.cn_at(cns, "chr12", 4_000_000, prefer="CeGaT")
    check("prefers the requested source", cn == 3, f"got {cn} from {src}")
    check("flags disagreement", "disagree" in src, src)

    cn, src = BUILD.cn_at(cns, "chr12", 4_000_000, prefer="BG")
    check("prefers the other source when asked", cn == 4, f"got {cn}")

    cn, src = BUILD.cn_at(cns, "chr8", 95_260_472, prefer="CeGaT")
    check("single-source lookup is unflagged",
          cn == 2 and "disagreement" not in src, f"{cn} {src}")

    cn, src = BUILD.cn_at(cns, "chr21", 1000)
    check("missing region defaults to 2 and says so",
          cn == 2 and "default" in src, f"{cn} {src}")

    # chr-prefix mismatch must still match
    cns2 = cns.copy()
    cns2["CHROM"] = cns2["CHROM"].str.replace("chr", "", regex=False)
    cn, _ = BUILD.cn_at(cns2, "chr8", 95_260_472)
    check("matches across chr-prefix mismatch", cn == 2, f"got {cn}")


# ===================================================================== 6
def test_expression():
    section("6. Mutant-allele expression")

    check("silent -> not expressed",
          BUILD.expression_from_naf_rna(0.0) == "not expressed")
    check("0.13 -> expressed",
          BUILD.expression_from_naf_rna(0.13) == "expressed")
    check("0.03 -> low", BUILD.expression_from_naf_rna(0.03) == "low")
    check("missing -> unknown",
          BUILD.expression_from_naf_rna(None) == "unknown")
    import math
    check("NaN -> unknown",
          BUILD.expression_from_naf_rna(float("nan")) == "unknown")


# ===================================================================== 7
def test_pool_attribution():
    section("7. Pool attribution")

    check("singleton pool", BUILD.pool_size("7") == 1)
    check("pool of three", BUILD.pool_size("3;4;8") == 3)
    check("pool of four", BUILD.pool_size("5;6;7;9") == 4)
    check("blank -> None", BUILD.pool_size("") is None)
    check("nan -> None", BUILD.pool_size("nan") is None)


# ===================================================================== 8
def _immune_csv(path, rows):
    cols = ["table_version", "blood_draw", "timepoint", "last_vacc_no",
            "last_vacc_date", "peptide_no", "peptide", "peptide_length",
            "gene", "transcript", "dna_change", "protein_change",
            "consequence", "NAF_DNA", "NAF_RNA", "HLA", "hla_class",
            "mixture", "first_vacc", "pool", "pool_peptides", "cell_type",
            "tested", "call_symbol", "response_category", "stimulation_index",
            "pct_activated_after_expansion", "low_sensitivity_flag",
            "responder_SI_ge_2", "report_date", "source_file", "source_page",
            "reported_in", "raw_cell_text"]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            base = {c: "" for c in cols}
            base.update({"table_version": "v1.0", "tested": True,
                         "peptide_length": 11, "mixture": "A"})
            base.update(r)
            w.writerow(base)


def test_end_to_end():
    section("8. End-to-end on a tumour with KNOWN ground truth")

    # Ground truth: purity 0.80.
    #   IDH1  clonal het diploid   -> VAF 0.40
    #   TP53  clonal CN-LOH (m=2)  -> VAF 0.80
    #   GENEA subclonal CCF 0.40   -> VAF 0.16
    #   MT-ND4 mitochondrial       -> must NOT be scored
    tmp = tempfile.mkdtemp()
    data = os.path.join(tmp, "data")
    os.makedirs(data)

    _write_vcf(os.path.join(data, "truth_PASS.vcf"), [
        ("chr2", 208248388, "IDH1", 0.40, 0.0),
        ("chr17", 7673802, "TP53", 0.80, 0.0),
        ("chr8", 95260472, "GENEA", 0.16, 0.0),
    ])
    with open(os.path.join(data, "truth.cns"), "w") as fh:
        fh.write("chromosome\tstart\tend\tcn\n")
        for c in ("chr2", "chr8", "chr17"):
            fh.write(f"{c}\t1\t250000000\t2\n")

    rows = []
    spec = [(1, "IDH1", "p.R132H", 0.40, 0.42, "1", True),
            (2, "TP53", "p.R273C", 0.80, 0.70, "2", False),
            (3, "GENEA", "p.K102E", 0.16, 0.20, "3;4;5", True),
            (4, "MT-ND4", "p.G146S", "", "", "4", True)]
    for pno, gene, prot, nd, nr, pool, resp in spec:
        for tp in ("V3", "V7"):
            for ct in ("CD4", "CD8"):
                r = {"timepoint": tp, "blood_draw": "2025-04-03",
                     "peptide_no": pno, "peptide": f"PEP{pno}", "gene": gene,
                     "protein_change": prot, "dna_change": "c.1A>G",
                     "transcript": "NM_1", "NAF_DNA": nd, "NAF_RNA": nr,
                     "HLA": "A*02:01", "hla_class": "I", "pool": pool.split(";")[0],
                     "pool_peptides": pool, "cell_type": ct,
                     "low_sensitivity_flag": False,
                     "responder_SI_ge_2": bool(resp and ct == "CD4"),
                     "stimulation_index": 4.0 if (resp and ct == "CD4") else "",
                     "response_category": ("positive (SI≥3)"
                                           if (resp and ct == "CD4")
                                           else "no response")}
                rows.append(r)
    _immune_csv(os.path.join(data,
                "immune_monitoring_peptide_responses_v1.0.csv"), rows)

    out = os.path.join(tmp, "results")
    res = subprocess.run(
        [sys.executable, os.path.join(SRC, "02_build_audit.py"),
         "--data-dir", data, "--outdir", out, "--purity", "0.80"],
        capture_output=True, text=True)
    if res.returncode != 0:
        check("pipeline runs", False, res.stderr[-800:])
        return

    import pandas as pd
    df = pd.read_csv(os.path.join(out,
                     "vaccine_target_audit.csv")).set_index("peptide_no")

    check("IDH1 recovered as clonal", df.loc[1, "clonal?"] == "clonal",
          f"got {df.loc[1, 'clonal?']} CCF={df.loc[1, 'CCF']}")
    check("IDH1 CCF ~ 1.0", abs(df.loc[1, "CCF"] - 1.0) < 0.05,
          f"got {df.loc[1, 'CCF']}")

    check("TP53 CN-LOH recovered as clonal", df.loc[2, "clonal?"] == "clonal",
          f"got {df.loc[2, 'clonal?']} CCF={df.loc[2, 'CCF']}")
    check("TP53 multiplicity inferred as 2", df.loc[2, "multiplicity"] == 2,
          f"got {df.loc[2, 'multiplicity']}")

    check("subclonal target recovered", df.loc[3, "clonal?"] == "subclonal",
          f"got {df.loc[3, 'clonal?']} CCF={df.loc[3, 'CCF']}")
    check("subclonal CCF ~ 0.40", abs(df.loc[3, "CCF"] - 0.40) < 0.05,
          f"got {df.loc[3, 'CCF']}")

    check("mitochondrial NOT scored", df.loc[4, "clonal?"] == "unknown",
          f"got {df.loc[4, 'clonal?']}")
    check("mito reason recorded", "mtDNA" in str(df.loc[4, "vaf_source"]),
          str(df.loc[4, "vaf_source"]))

    check("singleton pool -> attributable",
          "peptide-specific" in df.loc[1, "attribution"],
          df.loc[1, "attribution"])
    check("shared pool -> not attributable",
          "pool-shared" in df.loc[3, "attribution"],
          df.loc[3, "attribution"])
    check("no response -> n/a", "n/a" in df.loc[2, "attribution"],
          df.loc[2, "attribution"])

    check("VAF source recorded for every scored row",
          all(str(df.loc[i, "vaf_source"]).strip() for i in (1, 2, 3)))

    # KNOWN LIMITATION, asserted rather than hidden.
    # At a WRONG purity (0.50 when the truth is 0.80), multiplicity estimation
    # absorbs the error: IDH1's m is inferred as 2 instead of 1 and the CCF
    # lands at 0.80, which reads as a clean "clonal". So a wrong purity does
    # NOT announce itself in the clonality column. What the pipeline must do
    # is leave the evidence visible: the inferred multiplicity and its note
    # are written out, so a reader can see an inference was made. This is why
    # 03_controls.py and 07_purity_per_vcf.py exist — the clonality column
    # alone cannot police its own inputs.
    out2 = os.path.join(tmp, "results_wrong")
    subprocess.run(
        [sys.executable, os.path.join(SRC, "02_build_audit.py"),
         "--data-dir", data, "--outdir", out2, "--purity", "0.50"],
        capture_output=True, text=True)
    df2 = pd.read_csv(os.path.join(out2,
                      "vaccine_target_audit.csv")).set_index("peptide_no")
    check("wrong purity inflates inferred multiplicity (known limitation)",
          df2.loc[1, "multiplicity"] == 2,
          f"m={df2.loc[1, 'multiplicity']} — at the true purity it is 1")
    check("the inference is disclosed, not hidden",
          "estimated" in str(df2.loc[1, "multiplicity_note"]),
          str(df2.loc[1, "multiplicity_note"]))
    check("true purity gives multiplicity 1 for a het clonal variant",
          df.loc[1, "multiplicity"] == 1, f"got {df.loc[1, 'multiplicity']}")

    shutil.rmtree(tmp)


# ===================================================================== 9
def test_degenerate_inputs():
    section("9. Degenerate inputs are refused, not fudged")

    check("zero VAF -> None", AL.cancer_cell_fraction(0.0) is None)
    check("None VAF -> None", AL.cancer_cell_fraction(None) is None)
    check("zero purity -> None",
          AL.cancer_cell_fraction(0.3, purity=0.0) is None)
    m, _ = AL.estimate_multiplicity(None)
    check("multiplicity of None -> 1", m == 1)


def main():
    print("=" * 70)
    print("VACCINE AUDIT PIPELINE — FULL TEST SUITE")
    print("no patient data is used; every case has a known right answer")
    print("=" * 70)

    test_ccf_roundtrip()
    test_multiplicity()
    test_calls_and_verdicts()
    test_vcf_parser()
    test_cn_lookup()
    test_expression()
    test_pool_attribution()
    test_end_to_end()
    test_degenerate_inputs()

    print("\n" + "=" * 70)
    print(f"{len(PASSED)} passed, {len(FAILED)} failed")
    if FAILED:
        print("\nFAILURES:")
        for name, detail in FAILED:
            print(f"  - {name}: {detail}")
        print("\nDO NOT REPORT RESULTS UNTIL THESE PASS.")
        return 1
    print("\nAll stages recover known ground truth. The pipeline is sound;")
    print("whether the INPUTS (purity, copy number) are right is a separate")
    print("question that src/03_controls.py and src/07_purity_per_vcf.py ask.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
