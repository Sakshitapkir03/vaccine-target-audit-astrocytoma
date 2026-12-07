# Audit of claims made during the analysis

Written after noticing that several statements had been repeated through the day
without being checked against the data. Each is listed with what supports it.
Some were wrong. Some were removed rather than verified, because they supported
nothing.

Verification: `verify_claims.sh`, log in `claims_log.txt`.
Result: 11 verified, 1 withdrawn, 2 dropped, 1 outstanding.

## Verified against the data

**All sequenced tissue is from the December 2023 resection.** Five reports name
the same accession and collection date: surgical pathology S23-42259
(12/28/2023); UCSF500 B4; BostonGene Tumor Portrait B4; BostonGene PD-L1 B4;
CeGaT B3 (12/2023). The 2026 report dates are when tests were run on archived
blocks.

**Copy number is 2 at all ten nuclear target loci, in both labs.** Neither the
CCND2 12p gain nor any reported chromosomal loss touches a vaccine locus, so
every cancer cell fraction rests on a verified diploid state.

**WNK2 was tested at all four draws, both arms, and never responded.** Eight
rows, all marked tested, all "no response".

**WNK2 is subclonal at every purity the labs state.** CCF 0.439 at 0.66, 0.414
at 0.70, 0.397 at 0.73.

**WNK2's variant call is well supported.** BostonGene 86 alt of 621 reads,
CeGaT 41 of 234, zero alt reads in either normal, balanced strand support.

**Response counts reproduce the lab's published totals exactly**: V3 1/1 of 7,
V7 4/2 of 10, V10 7/2 of 13, V13 4/1 of 16.

**Every predicted class I allele appears in his germline typing.** Five
distinct alleles across the ten class I peptides — A*02:01, A*24:02, B*18:01,
C*12:02, C*12:03. His sixth, B*52:01, appears nowhere, independently confirming
CeGaT's statement that no peptide met its selection criteria.

**The TPM parse is correct**, validated against the definition that TPM sums to
1,000,000 (998,787 against 254,716 for the alternative reading).

**Two of eleven cell-state labels are not supported by their own markers**
(AC-like 1.32x, NPC-like 1.37x against a 1.5x bar). Both are excluded from
every cell-state claim.

**The depth adjustment does not drive the result.** WNK2 ranks most depleted on
the raw measure and on the adjusted one.

## Corrected

**"RFC1 peptide 13 appears only in a pool of three."** Wrong. It was tested
alone at V10 and V13 and showed no response both times. Its single response, at
V7, came pooled with peptides 14 and 17. The corrected statement is stronger:
the pooled signal most likely came from peptide 14 or 17, both of which respond
peptide-specifically elsewhere.

**"WNK2 showed no response."** True but imprecise: WNK2 was never tested alone
(pools 3;4;8;10, then 4;8;10, then 3;4;8;10, then 8;10). A non-responding pool
means no peptide in it responded, so the conclusion holds, but it is a
pool-level result and is now stated as one.

**"Tumour content isn't stated."** Wrong, and it propagated into the purity
derivation. BostonGene states 66% (NGS) for block B4; CeGaT states 60% by HE
staining and 75% diagnostic estimate for block B3. The derived 0.73 was
superseded by the stated range.

## Withdrawn

**The assay sensitivity caveat.** An earlier draft said the low-fraction targets
sit "near the assay's stated sensitivity floor," citing CeGaT's >99% figure at
NAF >= 37.5%, and applied it to BostonGene's calls too. Three problems: it is
CeGaT's figure for CeGaT's assay; BostonGene publishes its own (SNVs at >= 5%
VAF, >= 20% purity); and both describe detection sensitivity, which is
irrelevant to variants already detected at 621x and 234x depth. Removed rather
than restated. It was added because it sounded appropriately cautious, not
because it was true of this data.

## Dropped rather than verified

**Vaccine dose count** and **clinical facts** (MGMT methylation, progression
status, treatment list). Both were repeated from the public case summary without
checking the timeline CSV or summary PDF. Neither feeds any finding — the four
criteria are clonality, expression, HLA binding and T-cell response, and nothing
in the analysis reads either value. Rather than download two files to verify
background colour, the claims were removed from every write-up.

## Outstanding

**No one with biology training has reviewed any of this.** No file closes this
gap. Every interpretation is unreviewed, and that is the largest remaining
limitation.

## Corrections after cross-checking the second lab's expression table

Added after reading `DanS_valius_integrated_gene_expression_data.xlsx`, which
had been in the shared folder throughout and gives TPM plus percentiles against
BostonGene's own astrocytoma cohort.

**"CFAP418 has the lowest bulk expression of the eleven target genes."**
Withdrawn. It rested on CeGaT's TPM alone, and CFAP418 is absent from
BostonGene's expression table (as is MT-ND4), so it cannot be cross-checked.

**Any implication that WNK2 is weak on expression grounds.** Withdrawn. WNK2
sits at the 36th percentile among astrocytomas in BostonGene's cohort —
mid-range. Its only expression-related distinction is how it is distributed
across tumour cell states, which is a separate claim.

**The two labs' expression values are not comparable on an absolute scale.**
BostonGene's TPM runs 0.08x to 0.67x CeGaT's across all nine genes both
measure, every one lower — a normalisation difference between pipelines, not
noise. No absolute TPM threshold is meaningful here, so the brief's criterion
"is the gene expressed" is better answered by the cohort percentile:
RFC1 3rd, IDH1 4th, PPP2R2B 16th, NKD1 18th, TP53 34th, WNK2 36th, ALS2 86th,
AGTPBP1 93rd, BCL11A 95th.

Copy number is 2 for all nine in this table too — a third independent
confirmation of the `.cns` lookups.

## Note on the earlier framing

An earlier version of this file presented the corrections as evidence that the
verification worked. That was the wrong emphasis. The largest error — asserting
that tumour content was not stated, and deriving a purity on that basis — was
not caught by any check in the pipeline. The reports stating it had been
available from the start and had not been opened. It was caught by being asked
whether the claim had been verified.
