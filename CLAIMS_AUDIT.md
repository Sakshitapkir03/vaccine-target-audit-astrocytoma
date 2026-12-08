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

## ctDNA checked: no vaccine target is tracked longitudinally

`ctdna_variants_v1.0.csv` lists nine genes across its 12 rows: BRAF, BTK, MSH2,
MYC, NF1, NTRK2, NUMB, SMO, TSC1. **None of the eleven vaccine target genes
appears in any ctDNA assay.** The genes present are standard cancer-panel genes,
and BRAF is consistent with the data notes' statement that the Personalis assay
is built from the thyroid tumour.

This matters because ctDNA is the only longitudinal molecular data in the case,
spanning Dec 2023 to Oct 2026. Had a target been tracked, it would have spoken
to whether a subclonal fraction changed under treatment.

**Consequence:** the limitation "all tumour tissue is from December 2023, before
treatment" cannot be relieved by any released data. There is no measurement of
whether WNK2's fraction, or any other target's, changed over three years of
chemoradiation, ivosidenib, the vaccine and pembrolizumab. This is a checked
statement now, not an unexamined folder.

## Thresholds checked against published practice

The clonal/subclonal cutoffs were set in advance but had not been compared with
how the field defines them. They have now been.

**Published practice is binary**: clonal above a threshold, subclonal
otherwise, with thresholds of 0.75-0.95. A melanoma study defines a mutation as
subclonal if its CCF is below 0.8, with a sensitivity analysis supporting that
cutoff. A pan-cancer TCGA analysis classifies a mutation as clonal if the upper
bound of the 95% CCF confidence interval is >= 1, subclonal otherwise. A
clonal-neoantigen patent uses a CCF 95% confidence interval >= 0.75.

**The 0.80 clonal threshold used here matches that practice. The additional
0.50 subclonal threshold does not** — it was invented for this analysis and
creates an "uncertain" band that published work does not use. It is more
conservative than standard, not less.

**Consequence.** Under the standard convention (subclonal = CCF < 0.80), at the
lab-stated purity of 0.66, three targets are subclonal: WNK2 (0.439),
CFAP418 (0.518) and NKD1 (0.533). Under the stricter three-band scheme used
earlier, only WNK2 is. Both are reported. WNK2 is the most extreme of the three
and the only one subclonal under either convention at every purity tested.

## Full call sets checked by coordinate

The brief asks for both labs' full somatic call sets. BostonGene's all-calls
file carries no VEP annotation, so gene-symbol lookup fails on it; the targets
were looked up by genomic coordinate instead.

All three low-fraction targets are PASS in BostonGene's full call set with the
same allele fractions as in the PASS set:

| Target | Coordinate | FILTER | Alt / depth | VAF |
|---|---|---|---|---|
| WNK2 | chr9:93258952 | PASS | 86 / 621 | 0.145 |
| CFAP418 | chr8:95260472 | PASS | 82 / 465 | 0.171 |
| NKD1 | chr16:50633231 | PASS | 118 / 695 | 0.176 |

Nothing relevant to these targets was filtered out, so the full sets add no
information beyond the PASS sets here. A checked statement, not an assumption.

## Observations 3 and 4, restated to claim only what is shown

**Previously:** "Eight peptides were never binding-predicted."
**Now:** The released monitoring data records only "HLA class II" for eight of
eighteen peptides, with no allele named. CeGaT's documented method uses class I
typing and three class I prediction tools; its class II peptides are described
as designed by length and allele frequency. CeGaT's full neoepitope table was
requested and has not been released, so what it contains is unknown.

**Previously:** "One recorded response probably belongs to a different peptide."
**Now:** RFC1 peptide 13 responded once, at V7, pooled with peptides 14 and 17.
Tested alone at V10 and V13 it showed no response; both those draws carry the
lab's low-sensitivity flag. Peptide 3, the same mutation, showed none at any
draw.
