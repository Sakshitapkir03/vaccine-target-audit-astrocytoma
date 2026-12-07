"""
audit_lib.py — the scoring logic for the vaccine target audit.

Kept separate from the I/O so the maths can be unit-tested without the
patient data present. Run `python src/audit_lib.py` to execute the self-tests.
"""

from dataclasses import dataclass

# Tumour purity for the Dec 2023 resection. CHECK THIS against the pathology
# report / BostonGene report before trusting any clonality call, and record
# whatever you use in the report.
DEFAULT_PURITY = 0.66

# CCF thresholds. These are conventions, not facts; state them in the report.
CLONAL_MIN = 0.80       # CCF at or above this -> treat as clonal
SUBCLONAL_MAX = 0.50    # CCF below this -> clearly subclonal

# Expression thresholds (TPM). Also conventions.
EXPRESSED_MIN = 10.0
LOW_EXPR_MAX = 1.0

# Stimulation index at or above this counts as a response (the lab's rule).
SI_RESPONSE = 2.0


def cancer_cell_fraction(vaf, purity=DEFAULT_PURITY, cn_tumor=2,
                         multiplicity=1, cn_normal=2):
    """Fraction of tumour cells carrying the mutation.

    CCF = VAF * m / ( purity * ( purity*CN_t + CN_n*(1-purity) ) ) ... rearranged
    from the standard relation
        VAF = purity * CCF * m / ( purity*CN_t + CN_n*(1-purity) )

    multiplicity (m) = copies of the mutant allele per carrying cell. We assume
    1, which is the usual default and is conservative: if the mutation is
    actually on 2 copies, the true CCF is lower than reported here.
    """
    if vaf is None or vaf <= 0:
        return None
    denom = purity * multiplicity
    if denom <= 0:
        return None
    total = purity * cn_tumor + cn_normal * (1.0 - purity)
    return vaf * total / denom


# A CCF above 1 is impossible: a mutation cannot be in more than all of the
# tumour cells. Values meaningfully above 1 mean an input is wrong — usually
# purity underestimated, or the copy-number lookup missed. Flag it rather
# than rounding it down to "clonal" and moving on.
CCF_IMPOSSIBLE = 1.15


def estimate_multiplicity(vaf, purity=DEFAULT_PURITY, cn_tumor=2, cn_normal=2):
    """Estimated number of mutant copies per carrying cell.

    Assuming multiplicity 1 is wrong whenever the mutant allele sits on more
    than one copy — which happens routinely with loss of heterozygosity, and
    is common for TP53 in IDH-mutant astrocytoma. The giveaway is a CCF above
    1 at multiplicity 1: the only way a mutation can look like it is in more
    than all the cells is if each cell carries more than one copy of it.

        m = VAF * (purity*CN_t + CN_n*(1-purity)) / purity

    rounded to the nearest integer, clamped to [1, CN_t].
    """
    if vaf is None or vaf <= 0 or purity <= 0:
        return 1, "default"
    total = purity * cn_tumor + cn_normal * (1.0 - purity)
    raw = vaf * total / purity
    ceiling = max(1, int(cn_tumor))
    m = max(1, min(int(round(raw)), ceiling))
    # Rounding can leave a CCF above 1, which is impossible. Raise the copy
    # count until the answer is physically possible, or until we run out of
    # copies — in which case the inputs (purity or copy number) are wrong and
    # the caller will see the CCF>1 flag.
    bumped = False
    while raw / m > CCF_IMPOSSIBLE and m < ceiling:
        m += 1
        bumped = True
    note = f"estimated {raw:.2f} -> {m}" + (" (raised: CCF>1 at fewer copies)"
                                            if bumped else "")
    return m, note


def clonality_call(ccf):
    if ccf is None:
        return "unknown"
    if ccf > CCF_IMPOSSIBLE:
        return "check inputs (CCF>1)"
    if ccf >= CLONAL_MIN:
        return "clonal"
    if ccf < SUBCLONAL_MAX:
        return "subclonal"
    return "uncertain"


def expression_call(tpm):
    if tpm is None:
        return "unknown"
    if tpm >= EXPRESSED_MIN:
        return "expressed"
    if tpm <= LOW_EXPR_MAX:
        return "not expressed"
    return "low"


def response_call(max_si, low_sensitivity=False):
    """Pool-level T-cell response.

    Peptides were tested in POOLS. A result belongs to the pool, not to any one
    peptide in it, so this call must always be reported as pool-level.
    """
    if max_si is None:
        return "not tested"
    base = "response" if max_si >= SI_RESPONSE else "no response"
    return base + " (low-sensitivity draw)" if low_sensitivity else base


@dataclass
class Verdict:
    flag: str          # strong | weak | not assessable
    broken_links: list  # which of the four criteria failed
    note: str


def verdict(clonality, expression, hla_predicted, response):
    """Flag a target by which of the four requirements it fails."""
    broken, unknown = [], []

    for name, value, bad, miss in (
        ("clonality", clonality, {"subclonal"},
         {"unknown", "uncertain", "check inputs (CCF>1)"}),
        ("expression", expression, {"not expressed"}, {"unknown"}),
        ("HLA binding", "yes" if hla_predicted else "no", {"no"}, set()),
        ("T-cell response", response, {"no response"}, {"not tested"}),
    ):
        if value in bad:
            broken.append(name)
        elif value in miss:
            unknown.append(name)

    if broken:
        note = "fails: " + ", ".join(broken)
        if unknown:
            # Never let a partial assessment read as a complete one.
            note += "; could not score: " + ", ".join(unknown)
        return Verdict("weak", broken, note)
    if unknown:
        return Verdict("not assessable", unknown,
                       "cannot score: " + ", ".join(unknown))
    return Verdict("strong", [], "all four criteria met")


def _selftest():
    # A heterozygous mutation in a diploid region at full purity should be
    # clonal at VAF 0.5.
    ccf = cancer_cell_fraction(0.5, purity=1.0, cn_tumor=2)
    assert abs(ccf - 1.0) < 1e-9, ccf

    # Same mutation at 66% purity: VAF is dragged down by normal cells, but
    # correcting for purity should bring the CCF back towards 1.
    ccf = cancer_cell_fraction(0.33, purity=0.66, cn_tumor=2)
    assert 0.95 < ccf < 1.05, ccf
    assert clonality_call(ccf) == "clonal"

    # Impossible CCF must be flagged, not rounded down to "clonal".
    ccf = cancer_cell_fraction(0.29, purity=0.40, cn_tumor=2)
    assert clonality_call(ccf) == "check inputs (CCF>1)", ccf

    # A genuinely subclonal mutation.
    ccf = cancer_cell_fraction(0.10, purity=0.66, cn_tumor=2)
    assert clonality_call(ccf) == "subclonal", ccf

    # A 3-copy gain (as over most of 12p here) raises the correction.
    gained = cancer_cell_fraction(0.30, purity=0.66, cn_tumor=3)
    flat = cancer_cell_fraction(0.30, purity=0.66, cn_tumor=2)
    assert gained > flat

    # Multiplicity: a VAF too high for one copy implies two.
    m, _ = estimate_multiplicity(0.60, purity=0.66, cn_tumor=2)
    assert m == 2, m
    ccf = cancer_cell_fraction(0.60, purity=0.66, cn_tumor=2, multiplicity=m)
    assert clonality_call(ccf) == "clonal", ccf
    # A normal heterozygous clonal mutation still estimates as one copy.
    m, _ = estimate_multiplicity(0.33, purity=0.66, cn_tumor=2)
    assert m == 1, m
    # Ambiguous raw estimate that rounds to 1 but leaves CCF>1 must be raised.
    m, note = estimate_multiplicity(0.47, purity=0.66, cn_tumor=2)
    assert m == 2, (m, note)
    assert cancer_cell_fraction(0.47, purity=0.66, cn_tumor=2,
                                multiplicity=m) <= CCF_IMPOSSIBLE

    assert expression_call(0.2) == "not expressed"
    assert expression_call(50) == "expressed"
    assert response_call(3.1) == "response"
    assert response_call(1.2) == "no response"
    assert "low-sensitivity" in response_call(3.1, low_sensitivity=True)

    v = verdict("clonal", "expressed", True, "response")
    assert v.flag == "strong", v

    v = verdict("clonal", "not expressed", True, "response")
    assert v.flag == "weak" and v.broken_links == ["expression"], v

    # MT-ND4: no chrM calls in the VCFs, so clonality is unknowable here.
    v = verdict("unknown", "unknown", True, "response")
    assert v.flag == "not assessable", v

    print("all self-tests passed")


if __name__ == "__main__":
    _selftest()
