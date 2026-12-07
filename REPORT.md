# Vaccine target audit — Dan S. open astrocytoma case

**Status: draft, not reviewed by anyone with a biology background.**
All findings are hypotheses for Dan's doctors to weigh, not medical advice.
Data: Dan S. / openastrocytoma.com.

---

## Question

Dan's personalised neoantigen vaccine uses 18 peptides derived from 11 somatic
mutations. A peptide can only drive tumour killing if four things hold at once:

1. the mutation is **clonal** — present in every tumour cell, not a subset
2. the **mutant allele is expressed** in tumour RNA
3. the peptide is **predicted to bind** one of his HLA types
4. his **T cells responded** to it

Each criterion has been assessed somewhere in the released data, but not
together, per target. This audit puts all four in one table and flags which
link breaks for each weak target.

## Data

| Source | File | Used for |
|---|---|---|
| 4 Immune monitoring | `immune_monitoring_peptide_responses_v1.0.csv` | peptide list, HLA predictions, T-cell responses, pool structure, NAF_DNA/NAF_RNA |
| 1 Genomics / BostonGene | `..._PASS_VEP.vcf` (356 calls) | tumour allele fractions |
| 1 Genomics / CeGaT | `..._PASS.vcf` (283 calls) | tumour allele fractions |
| 1 Genomics (both) | `*_cnv.cns` | local copy number |
| 1 Genomics / UCSF500 | UCSF500 report (block B4) | purity markers, documented copy state |
| 2 Pathology | surgical pathology (block selection) | block provenance |

All tumour tissue is from the 28 Dec 2023 resection: **pre-treatment**.

## Method

### Tumour purity, derived rather than assumed

No released report states tumour content directly. It was derived from three
variants whose copy state the UCSF500 report documents, all on **block B4**:

| Marker | VAF | Copy state (per UCSF500) | Implied purity |
|---|---|---|---|
| ATRX c.662+2T>C | 0.80 | X-linked, male → hemizygous, no wild-type allele | **0.80** |
| TP53 p.R273C | 0.84 | copy-neutral LOH of 17p, wild-type allele lost | **0.84** |
| IDH1 p.R132H | 0.35 | heterozygous, chr2 not among reported losses | **0.70** |

ATRX is the strongest: hemizygous, so purity falls straight out of the VAF
with no multiplicity assumption. **0.80 is used throughout**, with 0.70–0.84
carried as the uncertainty range.

### Clonality

VAF is not clonality. Cancer cell fraction was computed as

```
CCF = VAF · (purity·CN_tumour + CN_normal·(1−purity)) / (purity · multiplicity)
```

Multiplicity is **estimated from the data**, not assumed to be 1. Assuming one
mutant copy produced impossible CCFs above 1 for seven targets — the signature
of mutations sitting on two copies. The UCSF500 report independently confirms
this for TP53 (copy-neutral LOH). Copy number per locus comes from the `.cns`
files, with the source recorded per row and lab disagreements reported.

Thresholds, fixed before results were seen: CCF ≥ 0.80 clonal, < 0.50
subclonal, in between uncertain, > 1.15 flagged as an input error.

### Expression

`NAF_RNA` is the **mutant allele fraction in tumour RNA**, which is stronger
evidence than gene-level TPM: it asks whether the mutant copy is transcribed,
not merely whether the gene is on. Threshold: ≥ 0.05 expressed, ≤ 0.01 not.

### T-cell response and attribution

Peptides were tested in **pools**, and pools change between draws, so a result
belongs to the pool rather than to any one peptide. This audit therefore
separates:

- **peptide-specific** — the responding pool contained only this peptide, so
  the response is attributable to it
- **pool-shared** — the responding pool contained several peptides, so the
  response cannot be credited to any one of them

CD4 and CD8 arms are tracked separately. Draws V10 and V13 carry the lab's
low-sensitivity flag on every result.

### Controls

IDH1 R132H and TP53 R273C are founding events and must come out clonal. The
pipeline was not trusted until they did. `src/03_controls.py` enforces this;
`src/audit_lib.py` carries unit tests on the arithmetic that run without any
patient data present.

---

## Findings

### 1. Three vaccine targets are subclonal

| Peptide | Gene | Change | CCF @ purity 0.80 |
|---|---|---|---|
| 8 | CFAP418 | p.K102E | subclonal |
| 10 | WNK2 | p.P802A | subclonal |
| 17 | NKD1 | p.R288H | subclonal |

A subclonal target means even a perfect immune response against it would spare
the tumour cells that do not carry the mutation.

**CFAP418 is the best supported.** Both labs independently called it at
chr8:95260472 on different blocks — CeGaT AF 0.108, BostonGene AF 0.171,
against a normal-sample AF of 0.007 — and the call holds as subclonal across
the whole purity range 0.70–0.84 (`results/clonality_sensitivity.csv`).

**NKD1 is subclonal yet responding**, and peptide-attributable. His immune
system engaged a target that only part of the tumour carries.

### 2. Clonal, expressed, HLA-bound targets with no response

TP53 p.R273C (peptide 1), RFC1 p.A980T (3), AGTPBP1 p.S330T (4), ALS2 p.E76D
(6) and BCL11A p.R335Q (7) pass the first three criteria but show no T-cell
response at any draw. For TP53 in particular — clonal, expressed, high allele
fraction — the target looks sound and the response did not come.

### 3. Most responses are attributable; one is not

Ten peptides show a response. **Nine are peptide-specific** (tested alone in a
pool). **One — RFC1, peptide 13 — appears only in a pool of three**, so that
response cannot be credited to RFC1 rather than to its pool-mates. Worth noting
because peptide 3 is the *same* RFC1 mutation and showed no response.

### 4. Three peptides cannot be scored for clonality

Peptides 5, 9 and 18 all derive from **MT-ND4 p.G146S**, a mitochondrial
variant. Two separate reasons:

- the released VCFs contain **no chrM calls**
- more fundamentally, mtDNA is present at many copies per cell, so a
  heteroplasmy fraction is **not** a cancer cell fraction — nuclear diploid
  CCF arithmetic does not apply

They are reported as *not assessable* rather than scored.

### 5. Clonality for several targets is purity-dependent

Across 0.70–0.84, **7 of 18 targets hold the same call and 11 change**. Only
the robust ones are reported above. The full matrix is in
`results/clonality_sensitivity.csv`.

---

## Limitations

- **Pre-treatment only.** All tissue is from Dec 2023. This describes the
  tumour before chemoradiation, ivosidenib, the vaccine and pembrolizumab —
  not the tumour today. Subclonal populations in particular may have changed.
- **Block heterogeneity.** UCSF500 and the BostonGene slide are block B4;
  CeGaT received block B3. An infiltrative astrocytoma varies in tumour
  content between blocks, so one purity figure is an approximation, and the
  0.80 derived here is a B4 figure applied to both labs' calls.
- **Multiplicity is inferred**, except for TP53 where the UCSF500 report
  documents it. Resolving it properly needs allele-specific copy number from
  the raw reads, available only after the event.
- **Multiplicity estimation masks purity error.** The test suite
  (`tests/test_pipeline.py`, section 8) demonstrates this on a tumour of known
  composition: given a purity of 0.50 when the truth is 0.80, a clonal
  heterozygous variant has its multiplicity inferred as 2 instead of 1, and
  the resulting CCF lands at 0.80 — reading as a clean "clonal" call. A wrong
  purity therefore does **not** announce itself in the clonality column. The
  inferred multiplicity and its note are written out for every row so the
  inference is visible, and the purity is cross-checked independently
  (`03_controls.py`, `07_purity_per_vcf.py`), but any clonality call whose
  multiplicity was inferred as >1 without documented copy state should be
  treated as conditional on the purity being right.
- **Pool-level responses.** Even "peptide-specific" means the peptide was
  alone in its pool, not that a peptide-level assay was run.
- **Low-sensitivity draws.** The lab flags every V10 and V13 result.
- **Lab disagreement.** The two call sets overlap far less than expected
  (61 of CeGaT's 283 PASS calls are PASS in BostonGene's set), partly
  pipeline and partly block.
- **Thresholds are conventions**, stated above and fixed in advance, not
  established cut-offs.
- **Not reviewed by a biologist.** The interpretation needs that review.

## Open questions

1. **Why does IDH1 read as uncertain?** At purity 0.80 its CCF falls below
   clonal, which cannot be right for the founding mutation of an IDH-mutant
   astrocytoma. Either purity is nearer 0.70, or something is distorting the
   VAF at that locus (capture bias, alignment, an unreported 2q change). The
   three purity markers disagree in exactly this direction, and the
   discrepancy is unresolved.
2. **Is CFAP418 subclonal in today's tumour?** It was in Dec 2023. Serial
   ctDNA or new tissue would say.
3. **Does the TP53 non-response reflect the target or the tumour?** The tumour
   shows very low antigen-display machinery, which would suppress responses
   regardless of target quality.
4. **Would allele-specific copy number resolve the 11 fragile calls?** Likely
   yes for most; this needs the raw BAMs.
5. **Does boosting against subclonal targets help or select against them?**
   A question for his team, not answerable from these data.

## Reproducing

```bash
pip install -r requirements.txt
python src/audit_lib.py                                   # unit tests
python src/06_purity_from_markers.py                      # purity derivation
python src/01_inspect.py --data-dir data                  # input structure
python src/02_build_audit.py --data-dir data --purity 0.80
python src/03_controls.py                                 # IDH1/TP53 controls
python src/04_sensitivity.py --data-dir data --purities 0.70,0.76,0.80,0.84
```

Every figure in this report regenerates from the raw files. No value was
entered by hand. Patient data stays in `data/`, which is git-ignored; only
derived results are shared.

## Credits

Data: Dan S. / openastrocytoma.com. Assays: UCSF, CeGaT/CeCurio, BostonGene.
Variant calling: Valius Sciences and Research to the People.
