# Vaccine target audit — Dan S. open astrocytoma case

**Draft. Not reviewed by anyone with a biology background.**
All findings are hypotheses for Dan's doctors to weigh, not medical advice.
Data: Dan S. / openastrocytoma.com

## Summary

Dan's personalised vaccine uses 18 peptides from 11 somatic mutations. This audit
scores every peptide on the four conditions a target must satisfy — clonal,
expressed (gene level **and by tumour cell state**), HLA-binding, T-cell response —
analysing each sequencing lab independently and reporting only what both agree on.

- **Three targets are subclonal in both labs**: CFAP418 p.K102E, WNK2 p.P802A, NKD1 p.R288H.
- **WNK2 is sharply depleted in the stem-like and dividing tumour states** — the states
  that tend to grow at recurrence — and the depletion survives a sequencing-depth
  control by a margin five times larger than any other target.
- **NKD1 is subclonal yet the most enriched target in those same states**, and one his
  immune system responded to. A mixed case, not a weak target.
- **CFAP418 is weak on three independent criteria**: clonality, bulk expression,
  cell-state detection.
- **Eight of eighteen peptides have no allele-level HLA binding prediction**, because
  CeGaT's class II peptides were designed by length and allele frequency rather than
  predicted. The ten class I predictions all match his germline typing.
- **Nine of ten T-cell responses are attributable to a single peptide**; one only to a
  pool of three.

## Scope

| Brief requirement | Status |
|---|---|
| Clonal in every tumour cell, or a subset | done, both labs, position-matched |
| Both labs' full somatic call sets | loaded (7,311 and 8,847 calls) |
| Both labs' copy-number files | done |
| Gene expressed — gene level | done (CeGaT bulk RNA, TPM) |
| Gene expressed — **by tumour cell state** | done (60,575 cells, depth-controlled) |
| Peptide predicted to bind his HLA types | done, class I verified against typing |
| T-cell responses, pool-aware | done, reproduces the lab's published totals |

All six requirements are addressed. All tumour tissue is from the 28 Dec 2023
resection: **pre-treatment**.

## Method

### Tumour purity, derived from constraints

No report states tumour content for the sequencing blocks directly.

**1. Markers with documented copy state.** UCSF500 records ATRX as hemizygous
(X-linked, male) and 17p as copy-neutral LOH with the TP53 wild-type allele lost.
For both, purity equals the allele fraction.

| | ATRX | TP53 | IDH1 |
|---|---|---|---|
| BostonGene | 0.68 | 0.60 | 0.58 |
| CeGaT | 0.72 | 0.69 | 0.42 |
| UCSF500 (reported) | 0.80 | 0.84 | 0.70 |

These are **lower bounds**.

**2. Physical possibility.** No cancer cell fraction may exceed 1. Sweeping purity per
lab: BostonGene feasible from 0.73; CeGaT feasible at 0.69–0.73.

**3. The overlap.** The windows meet at **0.73**, the only value at which both labs are
simultaneously possible. It was not chosen; it fell out of the constraint.

**Independent confirmation.** The CeGaT neoepitope report states its block had
*estimated tumor content of 60% (HE staining)* and a *diagnostically estimated tumor
content 75%*. The derived 0.73 sits inside that range.

### Clonality

    CCF = VAF · (purity·CN_tumour + CN_normal·(1−purity)) / (purity · multiplicity)

Multiplicity is estimated from the data, not assumed to be 1; assuming one copy
produced impossible CCFs for seven targets. UCSF500 independently documents two copies
for TP53. Thresholds fixed in advance: ≥ 0.80 clonal, < 0.50 subclonal, > 1.15 flagged
as an input error.

**Variants are matched by genomic coordinate, not gene symbol.** The full call sets
carry five somatic calls in TP53, six in PPP2R2B and five in ALS2. The ten target
coordinates are identical across both labs' call sets.

### Expression, two ways

**Gene level** from the CeGaT bulk RNA table. The file writes zero as `' - '`; 33,348
of 62,700 genes are written that way, and dropping them would distort every rank. The
comma is confirmed as a thousands separator by the total: 998,787 against a definition
that TPM sums to 1,000,000. The alternative reading totals 254,716.

**By cell state** from the single-cell matrix: the fraction of cells with any detected
count of each target gene, per state. Excluded: 4,634 unlabelled cells and 10,721
doublets. 60,575 cells analysed.

### The sequencing-depth control

Detection depends on transcripts captured per cell. Baseline detection — the share of
all 18,132 genes seen per cell — ranges from 8.1% (Microglia) to 23.4% (Mature neurons),
a **2.9x spread**; stem-like and dividing states sit at 15.7% against 19.1% for other
tumour states. Each gene's detection is therefore divided by its state's own baseline.
A target counts as depleted only if it falls **further** than the baseline does.

### Response, attribution, independence

Peptides were tested in **pools**, so a result belongs to the pool. Responses are split
into **peptide-specific** and **pool-shared**. CD4 and CD8 tracked separately. Draws V10
and V13 carry the lab's low-sensitivity flag. The labs sequenced **different blocks**
(CeGaT B3; UCSF500 and the BostonGene slide B4) with **different pipelines**; they are
never mixed in one table.

## Verification

71 tests build inputs from a known purity, copy number and multiplicity via an
independent forward model and check the pipeline recovers them: diploid, hemizygous,
CN-LOH and gained regions; subclonal targets at known CCF; mitochondrial variants left
unscored; the tumour-versus-normal VCF column read correctly in either sample order;
and a call in the right gene at the wrong position correctly refused.

Verified against the source data:

- **Variant identity** — one call per target gene per PASS set, and **positions
  identical across both labs** (TP53 chr17:7673803, CFAP418 chr8:95260472,
  NKD1 chr16:50633231). The PPP2R2B annotation difference is the documented transcript
  discrepancy; the position is identical.
- **Response counts reproduce the lab's published totals exactly**: CD4/CD8 responding
  pools V3 1/1 of 7, V7 4/2 of 10, V10 7/2 of 13, V13 4/1 of 16.
- **Structure**: 18 peptides, 11 distinct mutations.
- **HLA**: all ten named class I alleles appear in his germline typing.
- **Copy number**: every scored target took a real overlapping segment.
- **Single cell**: all 75,930 barcodes match between matrix and annotations.
- **TPM parse**: validated against the definition that TPM sums to 1,000,000.

## Findings

### 1. Three targets are subclonal in both labs

| Peptide | Gene | Change | CCF BostonGene | CCF CeGaT | Response |
|---|---|---|---|---|---|
| 8 | CFAP418 | p.K102E | 0.468 | 0.296 | none |
| 10 | WNK2 | p.P802A | 0.397 | 0.480 | none |
| 17 | NKD1 | p.R288H | 0.482 | 0.476 | **yes, peptide-specific** |

Robust to the remaining purity uncertainty in the direction that matters: raising
purity lowers every CCF, and 0.73 is a floor.

### 2. WNK2 is depleted where recurrence comes from

WNK2 is detected in **10.4%** of stem-like and dividing tumour cells (NPC-like,
OPC-like, Dividing) against **34.8%** of other tumour states. After dividing by each
group's own baseline detection rate, the depth-adjusted difference is **−1.155** — more
than five times the next largest depletion (CFAP418, −0.212). WNK2 is also subclonal in
both labs.

### 3. NKD1 is subclonal but enriched in those same states

NKD1 has the **largest depth-adjusted enrichment** of any target: **+1.265**, detected
in 47.0% of stem-like and dividing cells against 33.1% of other tumour states. It is
subclonal in both labs and one of the peptides he responded to, peptide-specifically.
A mixed case: the mutation is in a minority of cells, but the gene is on in the cells
that matter most.

### 4. CFAP418 is weak on three independent criteria

Subclonal in both labs (0.468 / 0.296); lowest bulk expression of all 11 target genes
(10 TPM; FPKM 3.5 in the CeGaT report); lowest detection in stem-like and dividing cells
(8.4%, depth-adjusted −0.212).

### 5. Eight peptides were never binding-predicted

Peptides 1–10 name a specific HLA allele; 11–18 record only "HLA class II". CeGaT's
methods explain why: typing used OptiType and all three prediction tools (SYFPEITHI,
netMHC-4.0, netMHCpan-4.1) are class I. The class II peptides were *designed to contain
variants with high allele frequencies* at ~17 amino acids. A structural feature of the
vaccine, not a gap in the data. The report also notes **no peptide was predicted to bind
HLA-B*52:01**, one of his six class I alleles.

### 6. Three peptides cannot be scored for clonality

Peptides 5, 9 and 18 derive from **MT-ND4 p.G146S**, mitochondrial: the released VCFs
contain no chrM calls, and mtDNA is present at many copies per cell, so heteroplasmy is
not a cancer cell fraction. Note the asymmetry: MT-ND4 **expression** is scored (1,002
TPM, 99.8th percentile) while its **clonality** is not.

### 7. Most responses are attributable; one is not

Ten peptides show a response. **Nine were tested alone in their pool.** **One — RFC1,
peptide 13 — appears only in a pool of three.** Peptide 3 is the same RFC1 mutation and
showed no response.

### 8. Eight targets are lab-dependent

PPP2R2B (2, 15), RFC1 (3, 13), AGTPBP1 (4, 14) and BCL11A (7, 12) are clonal in one lab
and uncertain in the other at the same purity. No clonality call is reported for these.

## Limitations

- **Pre-treatment only.** Dec 2023 tissue, before chemoradiation, ivosidenib, the
  vaccine and pembrolizumab. Subclonal populations may have changed.
- **Purity is a floor**, not a measurement.
- **The method is discontinuous in purity.** Multiplicity is an integer, so as purity
  rises an inferred copy count can drop from 2 to 1 and double a CCF in one step.
- **Multiplicity estimation masks purity error.** The test suite demonstrates this: at
  purity 0.50 when the truth is 0.80, a clonal heterozygous variant has multiplicity
  inferred as 2 and its CCF lands at 0.80, reading as a clean clonal call. The inferred
  multiplicity is written out for every row so the inference stays visible.
- **Low-fraction variants are near the assay's sensitivity floor.** CeGaT states >99%
  sensitivity for variants at NAF ≥ 37.5%; the three subclonal targets sit at 0.12–0.17.
- **10x Flex is probe-based**: cell-state results measure the gene, not the mutant allele.
- **The depth control adjusts for capture depth only**, not gene length, probe efficiency
  or composition. Its ratios rank states within a gene more reliably than they compare
  magnitudes between genes — MT-ND4's apparent enrichment is mostly an artefact of its
  abundance.
- **Ambient RNA** inflates detection of abundant genes across all states.
- **Bulk RNA is a mixture**: a gene expressed by microglia still appears in the TPM table.
- **HLA typing is germline.** Whether the tumour lost an HLA copy is unassessed.
- **Shared bias is invisible to cross-lab agreement.** Both labs sequenced the same
  resection.
- **Thresholds are conventions**, stated and fixed in advance.
- **No biology review yet.**

## Open questions

1. Does the WNK2 depletion hold in today's tumour?
2. Why does IDH1 sit below ATRX and TP53 in every assay? Any purity low enough to make
   IDH1 clonal would push the hemizygous ATRX marker above a cell fraction of 1, so the
   ordering is real whatever the purity.
3. Do the eight lab-dependent calls resolve with allele-specific copy number?
4. Should the class II peptides be binding-predicted against his actual
   DRB1/DQB1/DPB1 type, now that the typing is available?
5. Why no response to TP53 R273C, a clonal, expressed, allele-bound target?
6. Does boosting against a subclonal target select for cells that lack it?

## Reproducing

    pip install -r requirements.txt
    python tests/test_pipeline.py
    python src/07_purity_per_vcf.py   --data-dir data
    python src/09_calibrate_purity.py --data-dir data --prefer-vcf BostonGene
    python src/02_build_audit.py --data-dir data --outdir results_bg \
        --purity 0.73 --prefer-vcf "BostonGene-exome_tissue-2023-12_PASS"
    python src/02_build_audit.py --data-dir data --outdir results_cegat \
        --purity 0.73 --prefer-vcf "CeGaT-exome_tissue-2023-12_PASS"
    python src/03_controls.py  --audit results_bg/vaccine_target_audit.csv
    python src/08_compare_labs.py
    python src/10_verify.py    --data-dir data --audit results_bg/vaccine_target_audit.csv
    python src/11_gene_expression.py      --data-dir data
    python src/12_cellstate_expression.py --data-dir data
    python src/13_depth_control.py        --data-dir data

Every figure regenerates from the raw files; no value was entered by hand. Patient data
stays in `data/`, which is git-ignored. Only derived results are shared. Per the case
terms, raw reads and MRI files are never reposted.

## Credits

Data: Dan S. / openastrocytoma.com. Assays: UCSF, CeGaT/CeCurio, BostonGene.
Single-cell analysis: Valius Sciences. Variant calling: Valius Sciences and Research to
the People.
