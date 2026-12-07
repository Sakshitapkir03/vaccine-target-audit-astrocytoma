# Findings, with the evidence for each

Every claim below is graded by what supports it. Claims that did not survive
checking are kept, marked as withdrawn, with the reason — they are part of the
record, not a draft to be tidied away.

Data: Dan S. / openastrocytoma.com. Hypotheses for his doctors to weigh, not
medical advice. All tumour tissue is from the 28 Dec 2023 resection, before
chemoradiation, ivosidenib, the vaccine and pembrolizumab.

Updated after cross-checking against the BostonGene Tumor Portrait (15-Apr-2026)
and the CeGaT neoepitope report (5-Dec-2024).

## The purity figure, which governs everything below

| Source | Block | Stated tumour content |
|---|---|---|
| BostonGene Tumor Portrait | S23-42259 B4 | **66% (NGS)** |
| CeGaT neoepitope report | S23-42259 B3 | **60% (HE)**; 75% diagnostic estimate |

An earlier version used 0.73, derived as the lowest purity at which no cancer
cell fraction exceeds 1. That was done before the BostonGene report had been
read. The stated figures are better evidence than the derivation, so clonality
is reported across 0.66–0.73 rather than at a single value. At 0.66 three
targets give a CCF above 1 at one mutant copy, meaning either higher local
purity or two mutant copies. No single value is defended.

## FINDING 1 — WNK2 p.P802A is subclonal · HOLDS

Present in a minority of tumour cells at every purity in 0.66–0.73, both labs.

| Purity | CCF (BostonGene) | Call |
|---|---|---|
| 0.66 | 0.439 | subclonal |
| 0.73 | 0.397 | subclonal |

CeGaT at 0.73: 0.480, also subclonal.

Checked:
- Copy number 2 at the locus, both labs. BostonGene per-gene
  `chr9 93184121 93320572 WNK2 0.000000 2`. CeGaT segment
  chr9:83,669,069–101,546,936, cn 2, log2 0.025, 1,505 probes. The chr9 loss in
  the UCSF500 report is distal 9p and does not reach this locus.
- Read depth strong: BostonGene 86 alt of 621 (VAF 0.145), CeGaT 41 alt of 234
  (VAF 0.175). Zero alt reads in either normal (0/200, 0/176). Balanced strand
  support (44 forward, 42 reverse).
- Same coordinate both labs: chr9:93258952 C>G.
- Direction of error is safe: raising purity lowers CCF.

Limits: multiplicity assumed 1; if two copies the CCF halves, still subclonal.
Dec 2023 tissue.

## FINDING 2 — WNK2 expression tracks differentiation state · HOLDS, RESTATED

| Tumour state | WNK2 detected |
|---|---|
| MES-like | 37.8% |
| AC-like | 31.9% |
| Dividing | 15.5% |
| OPC-like | 10.1% |
| NPC-like | 5.8% |

A monotonic gradient along the differentiation axis. Stem-like and dividing
states average 10.4% against 34.8% for other tumour states; the gap survives a
sequencing-depth control (depth-adjusted difference −1.155, more than five
times the next largest).

RESTATED. The earlier wording, "WNK2 is depleted in the stem-like and dividing
states", implies something specific to those states. WNK2 varies more than
20-fold across ALL cell types here — 65.1% in mature neurons, 63.6% in
astrocytes, 3.0% in microglia, 4.9% in oligodendrocytes. The tumour-state
gradient mirrors that normal-tissue pattern, so this is lineage-linked
expression, not evidence that stem-like tumour cells suppress the gene.

Why it still matters: the gene targeted by peptide 10 is scarce in the cells
that tend to grow when IDH-mutant tumours recur.

Limits: 10x Flex is probe-based and measures the gene, not the mutant allele.
The depth adjustment handles capture depth only. FFPE single-cell sensitivity
is low, so absolute fractions understate true expression.

## FINDING 3 — CFAP418 and NKD1 below clonal, not established subclonal · WEAKENED

Withdrawn: "three targets are subclonal in both labs."

| Target | CCF @ 0.73 | CCF @ 0.66 |
|---|---|---|
| CFAP418 p.K102E | 0.468 subclonal | **0.518 uncertain** |
| NKD1 p.R288H | 0.482 subclonal | **0.533 uncertain** |

Holds: both below the clonal threshold (0.80) at every purity in 0.66–0.73, in
both labs. NKD1's two labs agree closely (0.482 / 0.476 at 0.73).
Does not hold: calling either "subclonal" without qualification.

Copy number confirmed, both diploid:
- NKD1 chr16:50633231 — BostonGene `chr16 50548395 50649249 NKD1 0.000000 2`;
  CeGaT segment chr16:46,581,618–70,818,701, cn 2, 2,890 probes.
- CFAP418 chr8:95260472 — CeGaT segment chr8:33,969,379–145,054,310, cn 2,
  5,847 probes. BostonGene's table does not list it under CFAP418 (former alias
  C8orf37); the CeGaT segment covers the locus unambiguously.

So the weakening is due to the purity figure alone, not a copy-number assumption.

## FINDING 4 — Eight peptides have no allele-level binding prediction · HOLDS

Peptides 1–10 name a specific HLA allele; 11–18 record only "HLA class II".

The CeGaT report states HLA typing used an extension of OptiType for class I,
and names three prediction tools — SYFPEITHI, netMHC-4.0, netMHCpan-4.1 — all
class I. Its class II peptides are described as "designed to contain variants
with high allele frequencies" at ~17 amino acids. The report also states no
peptide met the selection criteria for HLA-B*52:01, one of his six class I
alleles.

Checked: all ten named class I alleles appear in his germline typing
(A*02:01, A*24:02, B*18:01, B*52:01, C*12:02, C*12:03).

Limits: the typing is germline. Whether the tumour lost an HLA copy is
unassessed — and the BostonGene report notes MHCI and MHCII gene signatures are
low, with HLA-A/B/C and TAP1 at the lowest expression percentile in its
astrocytoma cohort.

## FINDING 5 — One T-cell response cannot be credited to its peptide · HOLDS

Peptides were tested in pools, so a result belongs to the pool. Of ten peptides
with a response, nine were alone in their pool.

RFC1 peptide 13 is the informative case. Its single response, at V7, came in a
pool with peptides 14 and 17. It was then tested **alone** at V10 and V13 and
showed no response either time. Peptide 3, the same RFC1 mutation, showed none
at any draw. So the V7 signal most likely came from peptide 14 or 17, both of
which respond peptide-specifically elsewhere.

Checked: per-draw pool counts reproduce the lab's published totals exactly:
CD4/CD8 responding pools V3 1/1 of 7, V7 4/2 of 10, V10 7/2 of 13, V13 4/1 of 16.

Limits: "peptide-specific" means alone in its pool, not that a peptide-level
assay was run. Every V10 and V13 result carries the lab's low-sensitivity flag.

## FINDING 6 — Three peptides cannot be scored for clonality · HOLDS

Peptides 5, 9 and 18 derive from MT-ND4 p.G146S, mitochondrial. The released
VCFs contain no chrM calls, and mtDNA is present at many copies per cell, so a
heteroplasmy fraction is not a cancer cell fraction — nuclear diploid arithmetic
does not apply even in principle.

Asymmetry worth noting: MT-ND4 expression IS scored (1,002 TPM, 99.8th
percentile, ~86% of cells) while its clonality is not.

## FINDING 7 — Eight targets are lab-dependent · HOLDS

At 0.73, PPP2R2B (2, 15), RFC1 (3, 13), AGTPBP1 (4, 14) and BCL11A (7, 12) are
clonal in one lab and uncertain in the other. At 0.66 three give CCFs above 1 in
BostonGene (PPP2R2B 1.039, RFC1 1.052, ALS2 1.103), which is impossible. No
clonality call is defensible for these eight peptides at any purity in range.

## What the pipeline got wrong, and what caught it

| Wrong claim | Caught by |
|---|---|
| CFAP418 robustly subclonal | purity calibration — borderline at the correct value |
| IDH1 subclonal | per-lab purity anchoring — artefact of mixing labs |
| Five targets passed all four criteria | HLA audit — eight had no allele-level prediction |
| MT-ND4 at 1.0 TPM | parse check — it is 1,002; comma read as a decimal point |
| TPM parse check passed vacuously | second read — pandas.map turns None into NaN, poisoning the sum |
| Purity 0.73 | reading the BostonGene report, which states 66% |
| "WNK2 depleted in stem-like states" | per-cell-type table — the pattern is lineage-wide |

## Open

1. Allele-specific copy number for the eight lab-dependent targets. Needs the
   raw BAMs, available after the event.
2. Does the WNK2 pattern hold in today's tumour? The tissue is Dec 2023 and the
   states concerned are the ones that grow at recurrence.
3. Should the class II peptides be binding-predicted against his actual
   DRB1/DQB1/DPB1 type, now that the typing is available?
4. Why no response to TP53 R273C, a clonal, expressed, allele-bound target? The
   tumour's very low antigen-display machinery may suppress responses regardless
   of target quality.
5. Nobody with a biology background has reviewed any of this.
