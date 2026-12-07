"""
02_build_audit.py — build the vaccine target audit table.

One row per vaccine peptide (18), with the four criteria:
    clonal?  expressed?  HLA-binding?  T-cell response?
plus an attribution column saying whether a response can be credited to this
peptide at all, and a flag on weak targets.

Wired to the real column names of
immune_monitoring_peptide_responses_v1.0.csv (144 rows = 4 draws x 18 peptides
x CD4/CD8).

Usage:
    python src/02_build_audit.py --data-dir data --outdir results
    python src/02_build_audit.py --data-dir data --purity 0.66
"""

import argparse
import glob
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audit_lib import (DEFAULT_PURITY, cancer_cell_fraction, clonality_call,
                       estimate_multiplicity, verdict)

# NAF_RNA is the MUTANT allele fraction in tumour RNA. A mutation present in
# DNA but absent from RNA is not presented, however high the gene's total TPM.
# These thresholds are conventions; state them in the report.
RNA_EXPRESSED_MIN = 0.05     # mutant allele seen in >=5% of RNA reads
RNA_SILENT_MAX = 0.01        # at or below this, treat as not expressed


# ---------------------------------------------------------------- helpers

def find(data_dir, *patterns):
    hits = []
    for p in patterns:
        hits += glob.glob(os.path.join(data_dir, "**", p), recursive=True)
    return sorted(set(hits))


def as_bool(v):
    return str(v).strip().lower() in {"true", "1", "yes", "y"}


def pool_size(pool_peptides):
    """How many peptides shared this pool. 1 means the result is attributable."""
    s = str(pool_peptides).strip()
    if not s or s.lower() == "nan":
        return None
    return len([x for x in s.split(";") if x.strip()])


# ------------------------------------------------- 1. peptides + responses

def load_peptides(path):
    df = pd.read_csv(path)
    needed = {"peptide", "peptide_no", "gene", "NAF_DNA", "NAF_RNA", "HLA",
              "hla_class", "pool", "pool_peptides", "cell_type", "tested",
              "responder_SI_ge_2", "response_category", "stimulation_index",
              "low_sensitivity_flag", "timepoint", "protein_change",
              "dna_change", "transcript"}
    missing = needed - set(df.columns)
    if missing:
        raise SystemExit(f"immune-monitoring CSV is missing columns: "
                         f"{sorted(missing)}\nfound: {list(df.columns)}")

    df["stimulation_index"] = pd.to_numeric(df["stimulation_index"],
                                            errors="coerce")
    df["NAF_DNA"] = pd.to_numeric(df["NAF_DNA"], errors="coerce")
    df["NAF_RNA"] = pd.to_numeric(df["NAF_RNA"], errors="coerce")
    df["_responder"] = df["responder_SI_ge_2"].map(as_bool)
    df["_tested"] = df["tested"].map(as_bool)
    df["_lowsens"] = df["low_sensitivity_flag"].map(as_bool)
    df["_poolsize"] = df["pool_peptides"].map(pool_size)

    rows = []
    for pep_no, grp in df.groupby("peptide_no", sort=True):
        first = grp.iloc[0]
        rec = {
            "peptide_no": pep_no,
            "peptide": first["peptide"],
            "gene": first["gene"],
            "protein_change": first["protein_change"],
            "dna_change": first["dna_change"],
            "transcript": first["transcript"],
            "HLA": first["HLA"],
            "hla_class": first["hla_class"],
            "NAF_DNA_report": first["NAF_DNA"],
            "NAF_RNA_report": first["NAF_RNA"],
            "n_draws_tested": int(grp["_tested"].sum()),
        }

        # CD4 and CD8 are different arms of the response: report separately.
        for arm in ("CD4", "CD8"):
            sub = grp[grp["cell_type"] == arm]
            resp = sub[sub["_responder"]]
            rec[f"{arm}_response"] = bool(len(resp))
            rec[f"{arm}_max_SI"] = (sub["stimulation_index"].max()
                                    if sub["stimulation_index"].notna().any()
                                    else None)
            rec[f"{arm}_best_category"] = (
                resp["response_category"].iloc[0] if len(resp)
                else (sub["response_category"].iloc[0] if len(sub) else ""))
            # Attribution: a response in a pool of ONE peptide belongs to this
            # peptide. A response in a shared pool belongs to the pool.
            if len(resp):
                sizes = [s for s in resp["_poolsize"] if s]
                rec[f"{arm}_attributable"] = bool(sizes and min(sizes) == 1)
                rec[f"{arm}_min_pool_size"] = min(sizes) if sizes else None
                rec[f"{arm}_resp_timepoints"] = "|".join(
                    sorted(set(resp["timepoint"].astype(str))))
                rec[f"{arm}_resp_lowsens_only"] = bool(resp["_lowsens"].all())
            else:
                rec[f"{arm}_attributable"] = False
                rec[f"{arm}_min_pool_size"] = None
                rec[f"{arm}_resp_timepoints"] = ""
                rec[f"{arm}_resp_lowsens_only"] = False

        rec["pools_used"] = "|".join(sorted(set(grp["pool"].astype(str))))
        rec["pool_peptides_seen"] = "|".join(
            sorted(set(grp["pool_peptides"].astype(str))))
        rows.append(rec)

    out = pd.DataFrame(rows)
    print(f"peptides: {len(out)} (from {len(df)} result rows, "
          f"{df['timepoint'].nunique()} draws, arms: "
          f"{sorted(df['cell_type'].unique())})")
    return out


# -------------------------------------------------------------- 2. VCF VAF

VAF_INFO_KEYS = ["AF", "TUMOR_AF", "VAF", "T_AF", "AAF"]


def parse_vcf(path):
    recs, sample_cols = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                sample_cols = line.rstrip("\n").split("\t")[9:]
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom, pos, _, ref, alt, _, filt, info = f[:8]
            kv = {}
            for item in info.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    kv[k] = v

            vaf = None
            for key in VAF_INFO_KEYS:
                if key in kv:
                    try:
                        vaf = float(kv[key].split(",")[0])
                        break
                    except ValueError:
                        pass
            if vaf is None and len(f) > 9 and sample_cols:
                fmt = f[8].split(":")
                # These files are NORMAL then TUMOR, so a positional fallback
                # would read the germline column and make every variant look
                # subclonal. Match the tumour sample by name, and refuse
                # rather than guess if there is no obvious tumour column.
                idx = next((i for i, s in enumerate(sample_cols)
                            if s.upper().startswith("TUMOR")), None)
                if idx is None:
                    if len(sample_cols) == 1:
                        idx = 0
                    else:
                        raise SystemExit(
                            f"{os.path.basename(path)}: cannot tell which "
                            f"sample is the tumour. Columns: {sample_cols}. "
                            "Refusing to guess — picking the normal column "
                            "would make every variant look subclonal.")
                g = dict(zip(fmt, f[9 + idx].split(":")))
                if "AF" in g:
                    try:
                        vaf = float(g["AF"].split(",")[0])
                    except ValueError:
                        pass
                elif "AD" in g:
                    try:
                        ad = [int(x) for x in g["AD"].split(",")]
                        if sum(ad) > 0:
                            vaf = ad[1] / sum(ad)
                    except (ValueError, IndexError):
                        pass

            # SnpEff ANN and VEP CSQ both put the symbol at field index 3.
            gene, prot = "", ""
            for key in ("ANN", "CSQ"):
                if key in kv:
                    parts = kv[key].split(",")[0].split("|")
                    if len(parts) > 3 and parts[3]:
                        gene = parts[3]
                    else:
                        for part in parts:
                            if re.fullmatch(r"[A-Z][A-Z0-9orf\-]{1,14}", part or ""):
                                gene = part
                                break
                    for part in parts:
                        if part.startswith("p."):
                            prot = part
                            break
                    if gene:
                        break

            recs.append({"CHROM": chrom, "POS": int(pos), "REF": ref,
                         "ALT": alt.split(",")[0], "FILTER": filt, "VAF": vaf,
                         "gene_vcf": gene, "prot_vcf": prot,
                         "source": os.path.basename(path)})
    df = pd.DataFrame(recs)
    used = "INFO field"
    if sample_cols:
        tcol = next((s for s in sample_cols if s.upper().startswith("TUMOR")),
                    sample_cols[0] if len(sample_cols) == 1 else None)
        used = f"sample column '{tcol}' of {sample_cols}"
    print(f"{os.path.basename(path)}: {len(df):,} calls, "
          f"{df['VAF'].notna().sum():,} with a VAF  [VAF from {used}]")
    return df


# --------------------------------------------------------- 3. copy number

def load_cns(paths):
    frames = []
    for p in paths:
        try:
            df = pd.read_csv(p, sep="\t")
        except Exception as exc:
            print(f"!! {p}: {exc}")
            continue
        lower = {c.lower(): c for c in df.columns}
        c_chr = lower.get("chromosome") or lower.get("chrom") or lower.get("chr")
        c_cn = lower.get("cn") or lower.get("copy_number")
        c_start, c_end = lower.get("start"), lower.get("end")
        if not all([c_chr, c_cn, c_start, c_end]):
            print(f"!! {os.path.basename(p)}: columns {list(df.columns)} "
                  "- no chromosome/start/end/cn; skipped")
            continue
        keep = df[[c_chr, c_start, c_end, c_cn]].copy()
        keep.columns = ["CHROM", "start", "end", "cn"]
        keep["source"] = os.path.basename(p)
        frames.append(keep)
        print(f"{os.path.basename(p)}: {len(keep):,} copy-number rows")
    return pd.concat(frames) if frames else pd.DataFrame(
        columns=["CHROM", "start", "end", "cn", "source"])


def cn_at(cns, chrom, pos, default=2, prefer=None):
    """Copy number at a locus.

    The two .cns files are different kinds of table (CNVkit segments vs one
    row per gene) and can disagree. Concatenating them and taking whichever
    row matched first would silently mix labs between rows, so pick a source
    deliberately: `prefer` is a substring of the filename to favour, and the
    source used is always reported alongside the number.
    """
    if cns.empty:
        return default, "default (no CNS loaded)"
    c = str(chrom)
    alt = c[3:] if c.startswith("chr") else "chr" + c
    hit = cns[(cns["CHROM"].astype(str).isin([c, alt])) &
              (pd.to_numeric(cns["start"], errors="coerce") <= pos) &
              (pd.to_numeric(cns["end"], errors="coerce") >= pos)]
    if hit.empty:
        return default, "default (no overlapping segment)"
    # Check for disagreement across ALL overlapping rows BEFORE narrowing to
    # the preferred source — otherwise filtering hides the very conflict the
    # note exists to report.
    all_vals = sorted(set(pd.to_numeric(hit["cn"], errors="coerce").dropna()))
    if prefer:
        pref = hit[hit["source"].str.contains(prefer, case=False, na=False)]
        if not pref.empty:
            hit = pref
    try:
        cn = int(float(hit.iloc[0]["cn"]))
    except (TypeError, ValueError):
        return default, "default (unparseable cn)"
    src = hit.iloc[0]["source"]
    if len(all_vals) > 1:
        src += f" (NB sources disagree: {all_vals})"
    return cn, src


# ----------------------------------------------------------------- main

def expression_from_naf_rna(naf_rna):
    """Mutant-allele expression. Stronger than gene-level TPM: it asks whether
    the MUTANT copy is transcribed, not just whether the gene is on."""
    if naf_rna is None or pd.isna(naf_rna):
        return "unknown"
    if naf_rna <= RNA_SILENT_MAX:
        return "not expressed"
    if naf_rna >= RNA_EXPRESSED_MIN:
        return "expressed"
    return "low"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--purity", type=float, default=DEFAULT_PURITY)
    ap.add_argument("--prefer-vcf", default=None,
                    help="substring of the VCF filename to use for allele "
                         "fractions (e.g. BostonGene or CeGaT). STRONGLY "
                         "RECOMMENDED: the labs sequenced different blocks, "
                         "so mixing their VAFs under one purity is incoherent. "
                         "Pair it with the matching --purity from "
                         "07_purity_per_vcf.py.")
    ap.add_argument("--prefer-cns", default=None,
                    help="substring of the .cns filename to prefer for copy "
                         "number (e.g. BG or CeGaT). Default: first match, "
                         "with any disagreement reported in cn_source.")
    ap.add_argument("--naf-is-raw-vaf", action="store_true",
                    help="treat NAF_DNA as a raw caller allele fraction and "
                         "apply the purity/copy-number correction to it. "
                         "Default is OFF: NAF appears to be already adjusted "
                         "(see the note in the clonality block). Run both ways "
                         "and report the difference until a lab confirms it.")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    imm = find(args.data_dir, "*immune_monitoring*peptide*.csv")
    if not imm:
        raise SystemExit(f"No immune-monitoring CSV under {args.data_dir}/")
    targets = load_peptides(imm[0])

    vcfs = find(args.data_dir, "*.vcf")
    calls = pd.concat([parse_vcf(p) for p in vcfs]) if vcfs else pd.DataFrame()
    cns = load_cns(find(args.data_dir, "*.cns"))

    out = []
    for _, t in targets.iterrows():
        gene = str(t["gene"]).upper()
        is_mito = gene.startswith("MT-")

        # --- clonality ------------------------------------------------
        # Mitochondrial DNA is present at many copies per cell, so a
        # heteroplasmy fraction is NOT a cancer cell fraction: a variant at
        # 0.3 heteroplasmy can still be in every cell. Nuclear diploid CCF
        # maths does not apply, and these VCFs carry no chrM calls anyway.
        # Refuse to score rather than produce a number that looks like one.
        vaf = cn = ccf = None
        vaf_src = cn_src = ""
        mult, mult_note = 1, ""
        if is_mito:
            clon = "unknown"
            vaf_src = ("mtDNA: heteroplasmy is not a cancer cell fraction; "
                       "no chrM calls in these VCFs")
        else:
            if not calls.empty:
                hit = calls[(calls["gene_vcf"].str.upper() == gene) &
                            calls["VAF"].notna()]
                # The two labs sequenced DIFFERENT BLOCKS, so their VAFs sit on
                # different tumour content. Taking whichever is higher mixes
                # blocks inside one table and makes a single purity incoherent.
                # Keep to one source; note when the other was dropped.
                if not hit.empty and args.prefer_vcf:
                    pref = hit[hit["source"].str.contains(
                        args.prefer_vcf, case=False, na=False)]
                    if not pref.empty:
                        hit = pref
                if not hit.empty:
                    row = hit.sort_values("VAF", ascending=False).iloc[0]
                    alt = sorted(set(calls.loc[
                        (calls["gene_vcf"].str.upper() == gene) &
                        calls["VAF"].notna() &
                        (calls["source"] != row["source"]), "VAF"]))
                    if alt:
                        row = row.copy()
                        row["source"] = (f"{row['source']} "
                                         f"(other source VAF: "
                                         f"{', '.join(f'{a:.3f}' for a in alt)})")
                    vaf, vaf_src = row["VAF"], row["source"]
                    cn, cn_src = cn_at(cns, row["CHROM"], row["POS"],
                                       prefer=args.prefer_cns)
                    # A raw caller VAF: correct for purity, copy number AND
                    # multiplicity. Assuming one mutant copy per cell produces
                    # impossible CCFs wherever the mutation sits on two (as
                    # with loss of heterozygosity, common for TP53 here).
                    mult, mult_note = estimate_multiplicity(
                        vaf, purity=args.purity, cn_tumor=cn)
                    ccf = cancer_cell_fraction(vaf, purity=args.purity,
                                               cn_tumor=cn, multiplicity=mult)
            if ccf is None and pd.notna(t["NAF_DNA_report"]):
                naf = float(t["NAF_DNA_report"])
                vaf, cn = naf, None
                if args.naf_is_raw_vaf:
                    cn, cn_src = 2, "assumed diploid (no VCF match)"
                    ccf = cancer_cell_fraction(naf, purity=args.purity,
                                               cn_tumor=cn)
                    vaf_src = "NAF_DNA treated as raw VAF (--naf-is-raw-vaf)"
                else:
                    # Default. The vaccine report's NAF for TP53 R273C (0.71)
                    # EXCEEDS the raw VAF in the BostonGene PASS set (0.60),
                    # which a raw allele fraction cannot do for the same
                    # variant unless it has already been adjusted. So treat
                    # NAF as an estimated tumour-cell fraction and apply no
                    # further purity correction. CONFIRM WITH THE ORGANIZERS:
                    # this choice changes several calls.
                    ccf = naf
                    cn_src = "n/a (NAF taken as already adjusted)"
                    vaf_src = "NAF_DNA (vaccine report), no further correction"
            clon = clonality_call(ccf)

        # --- expression (mutant allele in RNA) -------------------------
        expr = expression_from_naf_rna(t["NAF_RNA_report"])

        # --- HLA --------------------------------------------------------
        # The vaccine report names a specific allele for the class I peptides
        # (A*02:01, C*12:03, ...) but records only "HLA class II" for the
        # class II ones. A bare class designation is NOT an allele-level
        # binding prediction, so it must not be scored as one.
        hla_raw = str(t["HLA"]).strip()
        has_allele = bool(re.search(r"[A-Z]+\d*\*\d+", hla_raw))
        if has_allele:
            hla_state = "yes"
        elif hla_raw.lower() in {"", "nan", "none", "-"}:
            hla_state = "no"
        else:
            # e.g. "HLA class II" — a class, not an allele
            hla_state = "class only (no allele named)"
        has_hla = has_allele

        # --- response ---------------------------------------------------
        cd4, cd8 = t["CD4_response"], t["CD8_response"]
        any_resp = bool(cd4 or cd8)
        arms = [a for a, v in (("CD4", cd4), ("CD8", cd8)) if v]
        resp_state = "response" if any_resp else "no response"

        attributable = bool(t["CD4_attributable"] or t["CD8_attributable"])
        if not any_resp:
            attribution = "n/a (no response)"
        elif attributable:
            attribution = "peptide-specific (tested alone in a pool)"
        else:
            sizes = [t[f"{a}_min_pool_size"] for a in arms
                     if t[f"{a}_min_pool_size"]]
            n = int(min(sizes)) if sizes else "?"
            attribution = f"pool-shared ({n} peptides) — not attributable"

        # "class only" cannot be scored either way: it is neither a verified
        # allele-level prediction nor evidence of non-binding.
        v = verdict(clon, expr, has_hla, resp_state)
        if hla_state.startswith("class only"):
            v = verdict(clon, expr, True, resp_state)
            if v.flag == "strong":
                v = type(v)("not assessable", ["HLA binding"],
                            "cannot score: HLA binding (class named, no "
                            "allele)")
            else:
                v = type(v)(v.flag, v.broken_links,
                            v.note + "; HLA: class named, no allele")

        out.append({
            "peptide_no": t["peptide_no"],
            "gene": t["gene"],
            "protein_change": t["protein_change"],
            "peptide": t["peptide"],
            "clonal?": clon,
            "CCF": round(ccf, 3) if ccf is not None else None,
            "VAF_used": round(vaf, 3) if vaf is not None else None,
            "copy_number": cn,
            "multiplicity": mult,
            "multiplicity_note": mult_note,
            "expressed?(mutant allele in RNA)": expr,
            "NAF_RNA": t["NAF_RNA_report"],
            "NAF_DNA": t["NAF_DNA_report"],
            "HLA_binding?": hla_state,
            "HLA": t["HLA"],
            "hla_class": t["hla_class"],
            "T-cell_response?": resp_state,
            "responding_arms": "+".join(arms),
            "attribution": attribution,
            "CD4_max_SI": t["CD4_max_SI"],
            "CD8_max_SI": t["CD8_max_SI"],
            "resp_timepoints": "|".join(
                x for x in [t["CD4_resp_timepoints"], t["CD8_resp_timepoints"]]
                if x),
            "FLAG": v.flag,
            "why": v.note,
            "vaf_source": vaf_src,
            "cn_source": cn_src,
        })

    audit = pd.DataFrame(out).sort_values("peptide_no")
    path = os.path.join(args.outdir, "vaccine_target_audit.csv")
    audit.to_csv(path, index=False)

    print("\n" + "=" * 100)
    print("VACCINE TARGET AUDIT")
    print("=" * 100)
    cols = ["peptide_no", "gene", "protein_change", "clonal?",
            "expressed?(mutant allele in RNA)", "HLA_binding?",
            "T-cell_response?", "attribution", "FLAG"]
    print(audit[cols].to_string(index=False))

    print("\nflags:", audit["FLAG"].value_counts().to_dict())
    attn = audit[audit["T-cell_response?"] == "response"]
    if len(attn):
        n_attr = (attn["attribution"]
                  .str.startswith("peptide-specific").sum())
        print(f"responses: {len(attn)} peptides, of which {n_attr} are "
              f"attributable to a single peptide and {len(attn) - n_attr} "
              f"only to a shared pool")
    print(f"\nwritten: {path}")
    print(f"\npurity used: {args.purity}"
          + (f"   VAF source restricted to: {args.prefer_vcf}"
             if args.prefer_vcf else
             "   WARNING: VAFs may be mixed across labs/blocks; "
             "use --prefer-vcf"))
    srcs = sorted({str(s).split(" (")[0] for s in audit["vaf_source"]
                   if str(s).endswith(".vcf") or ".vcf" in str(s)})
    if len(srcs) > 1:
        print("  VAFs came from MORE THAN ONE file: " + "; ".join(srcs))
        print("  These are different blocks. One purity cannot be right for "
              "both. Re-run with --prefer-vcf.")


if __name__ == "__main__":
    main()
