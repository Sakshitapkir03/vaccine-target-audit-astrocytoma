# Technical review

How this project is built, how it is tested, and the decisions behind both.

## 1. The problem, with the biology removed

A reconciliation pipeline over six heterogeneous sources that disagree with
each other, where a silent wrong answer is worse than no answer. Every design
decision below follows from that second clause.

The sources: two VCFs in different annotation formats (SnpEff ANN vs Ensembl
CSQ), two copy-number files that are different kinds of table (CNVkit segments
vs one row per gene), an Excel workbook, a CSV with an ambiguous numeric
encoding, a 230 MB HDF5 matrix, and labels for that matrix in a separate file
keyed by barcode. No shared schema, no shared coordinate convention, no shared
normalisation.

## 2. Engineering decisions

**Make the domain model carry correctness.** A clonality result is not a
number. It is one of five states: clonal, subclonal, uncertain, unknown, or
"check inputs (CCF>1)". That last is a first-class value, not an exception and
not a clamped 1.0 — a cancer cell fraction above 1 means a mutation is in more
cells than exist, so an input is wrong. Rounding it down produces a plausible
"clonal" that no downstream consumer can distinguish from a real one. Likewise
"unknown" (not measurable) is distinct from a failed criterion, so a partial
assessment can never read as a complete one.

**Fail closed on ambiguity.** Both VCFs list NORMAL before TUMOR. A positional
fallback to index 0 reads the germline column, where the alternate-allele
fraction is about 0.007, and every variant becomes subclonal — with output that
looks entirely normal. The parser matches the tumour sample by name and exits
if it cannot. Same principle elsewhere: the expression parser refuses to report
if neither comma interpretation satisfies the domain invariant, and
mitochondrial variants are refused outright because no input would make the
arithmetic valid.

**Separate pure logic from I/O so correctness is testable.** audit_lib.py
contains the numerical model and no file access. It self-tests on its own, and
the full suite exercises it with no patient data on disk.

**The join key is a design decision, not a default.** The obvious key is gene
symbol. It is wrong: the full somatic call sets contain five calls in TP53, six
in PPP2R2B, five in ALS2, so a name-based join silently returns the highest-VAF
call, possibly a different mutation. The ten target coordinates are pinned in
source and matched on (chrom, pos) with chr-prefix normalisation. A regression
test asserts that a call in the right gene at the wrong position is refused.

**Enforce the single-source invariant at the interface.** The two labs
sequenced different tissue blocks, so their allele fractions sit on different
tumour content, and mixing them under one purity is incoherent. That constraint
is a CLI contract (--prefer-vcf) checked at runtime: if any value in the
finished table came from outside the selected source, the run says so.

**Lineage on every row.** Each output row carries vaf_source, cn_source,
multiplicity_note and, where sources disagree, the competing values inline. No
number in the deliverable is anonymous.

**Configuration declared before results were seen.** Thresholds are named
module constants with the reasoning in a comment, set before any real data was
loaded, and later checked against published practice rather than tuned.

## 3. Shape of the pipeline

Stages are independent processes communicating through files: each reads data/,
writes CSV to a results directory, and prints a human summary. Stages are
idempotent and individually rerunnable, so a failure is isolated to one step
and intermediate state is inspectable rather than trapped in memory.

Scripts 05, 06, 07 and 09 are four independent approaches to estimating tumour
purity, not sequential steps. They agree, which is the point.

## 4. Testing methodology

**Unit tests on a forward model (71 tests).** The arithmetic is not tested by
asserting on recorded outputs. Each case builds a VAF from a known purity, copy
number and multiplicity using an independent forward model written in the test,
then checks the pipeline recovers the input. Covered: diploid heterozygous,
hemizygous, copy-neutral LOH, three-copy gain, subclonal at a known fraction,
the uncertain band.

**Parser tests for the failure that would be silent.** Tests construct VCFs in
both sample orders and confirm the tumour column is read in each; a third
asserts the parser exits when neither sample is identifiable; a fourth places a
call in the right gene at the wrong coordinate and confirms it is refused.

**End-to-end on a synthetic tumour of known composition.** A complete input set
is generated for a tumour at purity 0.80 containing a clonal heterozygous
variant, a clonal CN-LOH variant, a subclonal variant at CCF 0.40, and a
mitochondrial variant. The pipeline must recover all four.

**A known limitation asserted rather than hidden.** One test demonstrates that
multiplicity estimation absorbs purity error: at purity 0.50 when the truth is
0.80, a clonal heterozygous variant has its multiplicity inferred as 2 and its
CCF lands at 0.80, reading as a clean clonal call. The test asserts this and
the documentation states it, because it means a wrong purity does not announce
itself in the output.

**Validation against external truth (verify_claims.sh).** Unit tests prove the
arithmetic; these prove it was applied to the right rows. Response counts
recomputed from the raw table reproduce the lab's own published per-draw totals
exactly. Every predicted HLA allele is checked against the germline typing
file. Copy number at all ten target loci is confirmed against three separate
files. All 75,930 single-cell barcodes are matched between matrix and
annotation file. The bulk-RNA parse is validated against the invariant that TPM
sums to 1,000,000. Tissue provenance is confirmed by accession and collection
date across five independent reports.

**Controls designed to break the result.** A positive control on markers with
copy state documented by a third lab, which the analysis was not trusted until
it passed. An impossible-value guard, which fired seven times and exposed a
wrong multiplicity assumption. A depth control built to test whether sequencing
depth explained the cell-state finding — it did not, and the ranking is
unchanged with or without it, so the conclusion does not rest on it. Label
validation, which excluded two of eleven shipped cell-type labels. And
cross-lab agreement: two blocks, two pipelines, only agreement reported.

**Reproducibility.** A clean rerun from raw files reproduces every reported
figure byte for byte. verify_all.sh runs the full sequence in the documented
order and its log is committed.

## 5. Where this is script-grade, knowingly

Stated so a reviewer does not have to find it. There is no CI, no packaging
(numbered filenames require importlib to import across stages), no schema
validation layer, no typed interfaces, no structured logging, and no error
taxonomy beyond SystemExit with a message. Target coordinates are pinned in
source rather than configuration. Dependencies are unpinned with a lock file
generated from a working environment, because pinned versions broke on a newer
Python.

Those are the right trade-offs for a one-person analysis with a deadline and
the wrong ones for anything maintained. The parts that carry correctness — the
domain model, the fail-closed parsing, the test suite — were built properly;
the parts that carry convenience were not.
