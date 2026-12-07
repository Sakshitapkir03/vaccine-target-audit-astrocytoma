# Vaccine target audit — Dan S. open astrocytoma case

Sundai hack, December 2026. Data: Dan S. / openastrocytoma.com.
Findings are hypotheses for Dan's doctors to weigh, not medical advice.

## Question

Dan's personalised vaccine uses 18 peptides from 11 mutations. A peptide can
only work if four things hold at once:

1. **Clonal** — the mutation is in every tumour cell, not a subset
2. **Expressed** — the gene is switched on in the tumour
3. **HLA-binding** — the peptide is predicted to bind one of his HLA types
4. **T-cell response** — his immune system actually reacted

Nobody has lined all four up per target. This audit does, and flags which
link breaks for each weak target.

## Method

### Clonality

VAF cannot be read off the VCF directly. The fraction of tumour cells carrying
a mutation (CCF) depends on tumour purity and local copy number:

```
VAF = purity · CCF · m / (purity · CN_tumour + CN_normal · (1 − purity))
```

solved for CCF, with multiplicity m assumed to be 1 (conservative: if the
mutation sits on two copies the true CCF is lower). Purity defaults to 0.66
— **verify this against the pathology report and record what you used.**

Copy number comes from the `.cns` files. Note the two are different kinds of
table: the CeGaT file holds CNVkit segments, the BostonGene file one row per
gene. Dan has a 12p gain covering CCND2, so copy number is not uniformly 2.

Thresholds (conventions, stated openly, not facts): CCF ≥ 0.80 clonal,
< 0.50 subclonal, between the two uncertain.

### Expression

Gene-level TPM from the bulk RNA tables. ≥ 10 expressed, ≤ 1 not expressed.
**Gene-level only** — whether the *mutant* copy is expressed needs raw RNA,
which is available only after the event.

### HLA binding

Taken from the lab's own predictions in the immune-monitoring table.
Re-predicting neoantigens is explicitly out of scope for the hack.

### T-cell response

Stimulation index from the immune-monitoring table; SI ≥ 2 counts as a
response, per the lab's grading. **Responses are pool-level**: peptides were
tested in pools and pools change between draws, so a result belongs to the
pool, not to any one peptide in it. Every reported response carries this
caveat, and draws flagged low-sensitivity (all of V10 and V13) are marked.

## Joining rule

The two labs annotated on different transcripts and number the same variant
differently — PPP2R2B appears as V293I, V370I and V304I across three files.
**Match on genomic coordinate and allele, never on annotation.**

## Known gaps

- **MT-ND4 (3 of the 18 peptides)**: there are no chrM calls in these VCFs, so
  clonality and expression cannot be scored. Reported as *not assessable*.
- **Mutant-allele expression**: needs raw RNA.
- **Tumour HLA loss**: not assessed. If the tumour lost an HLA type, peptides
  predicted to bind it would not be displayed. Open question.
- All tissue is from Dec 2023 — pre-treatment baseline, not today's tumour.
- The labs' bulk RNA disagrees up to 47-fold on some genes.

## Run

```bash
pip install -r requirements.txt
python src/audit_lib.py                       # self-tests on the maths
python src/01_inspect.py --data-dir data      # report real file structure
python src/02_build_audit.py --data-dir data  # build the table
```

Output: `results/vaccine_target_audit.csv`, one row per peptide, with every
value carrying the file it came from.

## Files needed in `data/`

| From | File |
|---|---|
| 4 Immune monitoring | `immune_monitoring_peptide_responses_v1.0.csv` |
| 1 Genomics / CeGaT | `Somatic-SNV-indel_CeGaT-exome..._PASS.vcf`, bulk RNA TPM, `DanielS_December_2023_CeGaT_cnv.cns` |
| 1 Genomics / BostonGene | `..._PASS_VEP.vcf`, expression XLSX, `DanielS_December_2023_BG_cnv.cns` |
| 1 Genomics / Germline and HLA | `HLA-type_CeGaT-blood-exome_2024-12.csv` |

## Credits

Data: Dan S. / openastrocytoma.com. Assays: CeGaT, BostonGene, UCSF.
Variant calling: Valius Sciences and Research to the People.

## Interactive results

https://claude.ai/artifact/2Lt3rS8vxfrrbCpnLCycha

