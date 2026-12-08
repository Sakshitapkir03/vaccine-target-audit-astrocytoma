# Vaccine target audit — Dan S. open astrocytoma case

An audit of the 18 peptides in a personalised cancer vaccine, scoring each on
the four conditions a target must meet, using data from two sequencing labs
analysed independently.

Built for Sundai Hack #153 (Boston, December 2026), against the brief's
*vaccine target audit* problem. Data: Dan S. / openastrocytoma.com.

**Findings are hypotheses for the patient's clinicians, not medical advice.**
Derived results only — this repository contains no patient data.

## The question

A vaccine peptide can only drive tumour killing if four things hold at once:

1. the mutation is **clonal** — present in every tumour cell, not a subset
2. the **mutant allele is expressed**
3. the peptide is **predicted to bind** one of his HLA types
4. his **T cells responded**

Each had been measured, by different labs at different times. None had been put
together target by target. That table is the deliverable.

## The headline result

Three of the eighteen peptides target mutations that are not present in all
tumour cells. One of them, WNK2 p.P802A, is also the scarcest of the eleven
target genes in the progenitor-like and dividing tumour cells — the states that
expand as these tumours progress.

Eight of the eighteen peptides have no allele-level HLA binding prediction
anywhere in the released data. Three cannot be scored for clonality at all,
because their mutation is mitochondrial and heteroplasmy is not a cancer cell
fraction.

## Where to read what

| File | Contents |
|---|---|
| `REPORT.md` | Full write-up: question, method, findings, limitations, open questions |
| `FINDINGS.md` | Each finding with the evidence it rests on |
| `CLAIMS_AUDIT.md` | Every claim made, checked, corrected or withdrawn, with the reason |
| `TECHNICAL_REVIEW.md` | Architecture, engineering decisions, testing methodology |
| `DATA_CREDIT.md` | Attribution and the derived-results-only statement |

## Running it

```bash
pip install -r requirements.txt

python tests/test_pipeline.py          # 72 tests, no patient data needed
./verify_all.sh                        # full pipeline, documented order
./verify_claims.sh                     # each claim against its source file
```

Patient data goes in `data/`, which is git-ignored. The scripts find inputs by
filename pattern, so the folder layout does not matter.

To build the audit table for one lab:

```bash
python src/02_build_audit.py --data-dir data --outdir results_bg \
    --purity 0.66 --prefer-vcf "BostonGene-exome_tissue-2023-12_PASS"
```

`--prefer-vcf` is not optional in practice: the two labs sequenced different
tissue blocks, so their allele fractions sit on different tumour content and
mixing them under one purity is incoherent. The run warns if any value in the
finished table came from outside the selected source.

## The scripts

| | |
|---|---|
| `audit_lib.py` | Cancer cell fraction, multiplicity estimation, verdict logic. Pure — no file access, self-tests with `python src/audit_lib.py` |
| `01_inspect.py` | Report the real structure of every input before analysis |
| `02_build_audit.py` | **Build the audit table — the deliverable** |
| `03_controls.py` | Positive controls on markers with documented copy state |
| `04_sensitivity.py` | How each clonality call responds to tumour purity |
| `05_estimate_purity.py` | Purity from the VAF distribution |
| `06_purity_from_markers.py` | Purity from marker variants with documented copy state |
| `07_purity_per_vcf.py` | Purity per lab, since they sequenced different blocks |
| `08_compare_labs.py` | Cross-lab comparison; reports only agreement |
| `09_calibrate_purity.py` | Lowest purity at which no cancer cell fraction exceeds 1 |
| `10_verify.py` | Verify the finished table against the source files |
| `11_gene_expression.py` | Gene-level expression, with parse validation |
| `12_cellstate_expression.py` | Expression by tumour cell state |
| `13_depth_control.py` | Does sequencing depth explain the cell-state result? |
| `14_validate_annotations.py` | Do the shipped cell-type labels match their marker genes? |

Scripts 05, 06, 07 and 09 are four independent approaches to the same quantity,
not sequential steps. They agree, which is the point.

## Method, in brief

**Purity is a range, not a point.** BostonGene states 66% for its block; CeGaT
states 60% by staining and 75% by diagnostic estimate for a different block.
Every clonality call is reported across 0.66–0.73 and no single value is
defended.

**Multiplicity is estimated from the data**, not assumed. Assuming one mutant
copy per cell produced cancer cell fractions above 1 for seven targets — the
signature of mutations sitting on two copies, which the UCSF500 report
independently documents for TP53.

**Variants are matched by genomic coordinate, not gene symbol.** The full
somatic call sets contain five calls in TP53, six in PPP2R2B and five in ALS2,
so a name-based match returns the highest-VAF call, which may be a different
mutation.

**Thresholds were set before results were seen and later checked against
published practice.** Published convention is binary: clonal above a cut-off of
0.75–0.95, subclonal otherwise. The 0.80 cut-off used here matches that; an
additional 0.50 cut-off creating an "uncertain" band is stricter than anything
published and both readings are reported.

**Expression is read as a cohort percentile, not an absolute threshold.** The
two labs' transcript-per-million values differ by a constant factor — one runs
0.08–0.67× the other across every shared gene — so no absolute cut-off is
meaningful.

**Responses are pool-level.** Peptides were tested in pools and pools change
between draws, so a result belongs to the pool. Responses are split into
peptide-specific (the peptide was alone in its pool) and pool-shared.

## What was checked

72 tests build inputs from a known purity, copy number and multiplicity via an
independent forward model and confirm the pipeline recovers them — covering
diploid, hemizygous, copy-neutral LOH and gained regions, and confirming that a
call in the right gene at the wrong position is refused rather than scored.

Against the source data: the computed per-draw response counts reproduce the
lab's own published totals exactly; every predicted HLA allele appears in the
germline typing file; copy number at all ten target loci is confirmed in three
separate files; all 75,930 single-cell barcodes match between matrix and
annotations; the bulk-RNA parse is validated against the invariant that
transcripts-per-million sum to one million.

Two of the eleven shipped cell-state labels do not enrich 1.5-fold for their own
marker genes and are excluded from every claim here.

## Limitations

All tumour tissue is from the December 2023 resection, before any treatment.
The ctDNA assays track no vaccine target, so no released data says whether any
of this still holds. Purity is a range. Multiplicity is inferred except where
documented. Total rather than allele-specific copy number was used. The
single-cell assay is probe-based and measures the gene, not the mutant allele.

**No one with biology training has reviewed the interpretation.**

Full limitations in `REPORT.md`; every withdrawn claim in `CLAIMS_AUDIT.md`.

## Credits

Data: Dan S. / openastrocytoma.com. Assays: UCSF, CeGaT/CeCurio, BostonGene.
Single-cell analysis: Valius Sciences. Variant calling: Valius Sciences and
Research to the People.
