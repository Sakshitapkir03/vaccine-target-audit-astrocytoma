"""
01_inspect.py — report the real structure of every input before analysis.

Run this first. It prints the columns and key values the audit script needs,
so nothing is guessed. Pass whichever files you have; missing ones are skipped.

Usage:
    python src/01_inspect.py --data-dir data
"""

import argparse
import glob
import os

import pandas as pd

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 50)


def header(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


def find(data_dir, *patterns):
    hits = []
    for p in patterns:
        hits += glob.glob(os.path.join(data_dir, "**", p), recursive=True)
    return sorted(set(hits))


def inspect_immune(path):
    header(f"IMMUNE MONITORING  {os.path.basename(path)}")
    df = pd.read_csv(path)
    print(f"rows x cols: {df.shape}")
    print("\ncolumns:", list(df.columns))
    print("\nfirst 3 rows:")
    print(df.head(3).T)
    for col in ("peptide", "gene", "pool", "draw", "visit", "hla_class",
                "call_symbol", "response_category", "responder_SI_ge_2",
                "low_sensitivity_flag", "vaccine_mixture"):
        match = [c for c in df.columns if col.lower() in c.lower()]
        for c in match:
            vals = df[c].dropna().unique()
            if len(vals) <= 25:
                print(f"\n{c}: {sorted(map(str, vals))}")
            else:
                print(f"\n{c}: {len(vals)} distinct values, e.g. "
                      f"{sorted(map(str, vals))[:6]}")
    return df


def inspect_vcf(path):
    header(f"VCF  {os.path.basename(path)}")
    n_header = 0
    info_keys, fmt_keys, samples = set(), set(), []
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                n_header += 1
                if line.startswith("##INFO=<ID="):
                    info_keys.add(line.split("ID=")[1].split(",")[0])
                if line.startswith("##FORMAT=<ID="):
                    fmt_keys.add(line.split("ID=")[1].split(",")[0])
            elif line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                samples = cols[9:]
                break
    print(f"meta lines: {n_header}")
    print(f"samples: {samples or '(none — no genotype columns)'}")
    print(f"INFO keys: {sorted(info_keys)}")
    print(f"FORMAT keys: {sorted(fmt_keys)}")
    print("\nNOTE: allele fraction may be an INFO key (e.g. AF, TUMOR_AF) or a")
    print("FORMAT field (AF/AD on the TUMOR sample). The audit script needs to")
    print("know which — read the lists above.")

    body = pd.read_csv(path, sep="\t", comment="#", header=None,
                       names=["CHROM", "POS", "ID", "REF", "ALT", "QUAL",
                              "FILTER", "INFO"] + (["FORMAT"] + samples
                                                   if samples else []),
                       dtype=str)
    print(f"\nvariant rows: {len(body):,}")
    print("FILTER values:", body["FILTER"].value_counts().head(8).to_dict())
    print("\nfirst row, full:")
    print(body.head(1).T)


def inspect_cns(path):
    header(f"COPY NUMBER  {os.path.basename(path)}")
    df = pd.read_csv(path, sep="\t")
    print(f"rows x cols: {df.shape}")
    print("columns:", list(df.columns))
    print(df.head(3))
    print("\nNOTE: the two .cns files are different kinds of table — one holds")
    print("segments (CNVkit), the other one row per gene. Check which this is.")


def inspect_expression(path):
    header(f"EXPRESSION  {os.path.basename(path)}")
    if path.endswith((".xlsx", ".xls")):
        book = pd.ExcelFile(path)
        print("sheets:", book.sheet_names)
        for sheet in book.sheet_names[:3]:
            df = book.parse(sheet, nrows=5)
            print(f"\n[{sheet}] columns: {list(df.columns)[:15]}")
            print(df.head(3))
    else:
        df = pd.read_csv(path, sep=None, engine="python", nrows=5)
        print("columns:", list(df.columns)[:20])
        print(df.head(3))


def inspect_hla(path):
    header(f"HLA  {os.path.basename(path)}")
    df = pd.read_csv(path)
    print(df.to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    args = ap.parse_args()
    d = args.data_dir

    jobs = [
        (find(d, "*immune_monitoring*peptide*.csv"), inspect_immune),
        (find(d, "*HLA-type*.csv", "*hla*.csv"), inspect_hla),
        (find(d, "*.vcf"), inspect_vcf),
        (find(d, "*.cns"), inspect_cns),
        (find(d, "*expression*.xlsx", "*expression*.csv", "*TPM*.csv",
              "*tpm*.tsv"), inspect_expression),
    ]
    found_any = False
    for paths, fn in jobs:
        for p in paths:
            found_any = True
            try:
                fn(p)
            except Exception as exc:  # keep going; report and move on
                print(f"\n!! could not read {p}: {type(exc).__name__}: {exc}")

    if not found_any:
        print(f"No recognised input files under {d}/. Download them first.")
    else:
        print("\n\nNext: paste this output back so the audit script can be "
              "wired to the real column names.")


if __name__ == "__main__":
    main()
