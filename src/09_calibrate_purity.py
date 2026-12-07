"""
09_calibrate_purity.py — find the lowest purity, per lab, that is physically
possible.

Why this is needed
------------------
Anchoring purity on ATRX (hemizygous, so purity = VAF) gives a LOWER BOUND,
not an exact value: purity equals the ATRX VAF only if ATRX is itself perfectly
clonal. If its CCF is a little under 1, the true purity is higher.

An under-estimated purity shows up as CCFs above 1 — impossible, since a
mutation cannot be in more cells than exist. So the data sets its own floor:
the purity must be at least high enough that every variant has CCF <= 1.

This script sweeps purity for one lab's VAFs and reports, at each value, the
highest CCF seen and how many targets exceed 1. The lowest purity with none
over 1 is the calibrated floor. Report it as a floor, not as a measurement.

Usage:
    python src/09_calibrate_purity.py --data-dir data --prefer-vcf BostonGene
    python src/09_calibrate_purity.py --data-dir data --prefer-vcf CeGaT
"""

import argparse
import os
import subprocess
import sys
import tempfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def run(data_dir, purity, prefer):
    out = tempfile.mkdtemp(prefix="cal_")
    cmd = [sys.executable, os.path.join(HERE, "02_build_audit.py"),
           "--data-dir", data_dir, "--outdir", out, "--purity", str(purity)]
    if prefer:
        cmd += ["--prefer-vcf", prefer]
    res = subprocess.run(cmd, capture_output=True, text=True)
    path = os.path.join(out, "vaccine_target_audit.csv")
    if res.returncode != 0 or not os.path.exists(path):
        print(res.stderr[-1500:])
        raise SystemExit(f"build failed at purity {purity}")
    return pd.read_csv(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--prefer-vcf", default=None)
    ap.add_argument("--lo", type=float, default=0.60)
    ap.add_argument("--hi", type=float, default=0.95)
    ap.add_argument("--step", type=float, default=0.01)
    args = ap.parse_args()

    label = args.prefer_vcf or "ALL SOURCES (mixed — not recommended)"
    print(f"\ncalibrating: {label}")
    print("=" * 78)
    print(f"{'purity':>7} {'max CCF':>9} {'n CCF>1':>8} {'worst target':>28}")

    floor = None
    rows = []
    p = args.lo
    while p <= args.hi + 1e-9:
        df = run(args.data_dir, round(p, 3), args.prefer_vcf)
        ccf = pd.to_numeric(df["CCF"], errors="coerce")
        over = int((ccf > 1.0).sum())
        mx = float(ccf.max()) if ccf.notna().any() else float("nan")
        worst = ""
        if ccf.notna().any():
            r = df.loc[ccf.idxmax()]
            worst = f"{r['gene']} {r['protein_change']}"
        mark = "" if over else "  <- possible"
        print(f"{p:>7.2f} {mx:>9.3f} {over:>8} {worst:>28}{mark}")
        rows.append({"purity": round(p, 3), "max_ccf": round(mx, 3),
                     "n_over_1": over, "worst": worst})
        if over == 0 and floor is None:
            floor = round(p, 3)
        p += args.step

    print("\n" + "-" * 78)
    if floor is None:
        print(f"No purity in {args.lo}–{args.hi} removes all CCF>1. Something "
              "else is wrong: copy number, a mis-assigned variant, or the "
              "documented copy state of an anchor.")
    else:
        print(f"LOWEST POSSIBLE PURITY for {label}: {floor}")
        print("""
  This is a FLOOR, not a measurement. The true purity is at least this, and
  could be higher. Report it that way, and report clonality calls that hold
  across the range from this floor upward — not at a single value.

  Note the direction of the error: raising purity LOWERS every CCF. So a
  target called subclonal at the floor stays subclonal at any higher purity.
  Subclonal findings are therefore safe; clonal findings are the fragile ones.
""")
        print(f"  suggested:\n    python src/02_build_audit.py --data-dir "
              f"{args.data_dir} --purity {floor}"
              + (f" --prefer-vcf {args.prefer_vcf}" if args.prefer_vcf else ""))


if __name__ == "__main__":
    main()
