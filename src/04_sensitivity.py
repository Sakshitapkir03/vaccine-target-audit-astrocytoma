"""
04_sensitivity.py — which clonality calls survive not knowing the purity?

Tumour purity is not in hand. Rather than pick one value and report its
answers as facts, rebuild the audit across a range of plausible purities and
separate:

  ROBUST    the call is the same at every purity tested -> reportable
  FRAGILE   the call changes with purity -> report as uncertain, not as a
            finding, and say what it depends on

Only ROBUST calls belong in a conclusions section.

Usage:
    python src/04_sensitivity.py --data-dir data
    python src/04_sensitivity.py --data-dir data --purities 0.5,0.6,0.7,0.8
"""

import argparse
import os
import subprocess
import sys
import tempfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def run_one(data_dir, purity, extra=None):
    out = tempfile.mkdtemp(prefix=f"sens_{purity}_")
    cmd = [sys.executable, os.path.join(HERE, "02_build_audit.py"),
           "--data-dir", data_dir, "--outdir", out, "--purity", str(purity)]
    if extra:
        cmd += extra
    res = subprocess.run(cmd, capture_output=True, text=True)
    path = os.path.join(out, "vaccine_target_audit.csv")
    if res.returncode != 0 or not os.path.exists(path):
        print(res.stdout[-2000:])
        print(res.stderr[-2000:])
        raise SystemExit(f"build failed at purity {purity}")
    return pd.read_csv(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--purities", default="0.50,0.60,0.66,0.75,0.85",
                    help="comma-separated purities to test")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    purities = [float(x) for x in args.purities.split(",")]
    frames = {}
    for p in purities:
        print(f"building at purity {p} ...")
        frames[p] = run_one(args.data_dir, p).set_index("peptide_no")

    base = frames[purities[0]]
    rows = []
    for pep in base.index:
        calls = {p: str(frames[p].loc[pep, "clonal?"]) for p in purities}
        ccfs = {p: frames[p].loc[pep, "CCF"] for p in purities}
        distinct = sorted(set(calls.values()))
        rows.append({
            "peptide_no": pep,
            "gene": base.loc[pep, "gene"],
            "protein_change": base.loc[pep, "protein_change"],
            **{f"p={p}": calls[p] for p in purities},
            **{f"CCF@{p}": (round(ccfs[p], 2) if pd.notna(ccfs[p]) else None)
               for p in purities},
            "stability": "ROBUST" if len(distinct) == 1 else "FRAGILE",
            "calls_seen": ", ".join(distinct),
        })

    sens = pd.DataFrame(rows)
    path = os.path.join(args.outdir, "clonality_sensitivity.csv")
    sens.to_csv(path, index=False)

    show = ["peptide_no", "gene", "protein_change"] + \
           [f"p={p}" for p in purities] + ["stability"]
    print("\n" + "=" * 100)
    print("CLONALITY SENSITIVITY TO TUMOUR PURITY")
    print("=" * 100)
    print(sens[show].to_string(index=False))

    n_rob = (sens["stability"] == "ROBUST").sum()
    print(f"\nROBUST: {n_rob} of {len(sens)} targets hold the same call across "
          f"purities {purities[0]}–{purities[-1]}")
    print(f"FRAGILE: {len(sens) - n_rob} change with purity — report these as "
          "purity-dependent, not as findings")

    rob_clonal = sens[(sens["stability"] == "ROBUST") &
                      (sens["calls_seen"] == "clonal")]
    if len(rob_clonal):
        print("\nClonal at every purity tested (safe to report):")
        for _, r in rob_clonal.iterrows():
            print(f"  peptide {r['peptide_no']:>2}  {r['gene']} "
                  f"{r['protein_change']}")
    print(f"\nwritten: {path}")


if __name__ == "__main__":
    main()
