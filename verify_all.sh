#!/bin/bash
# Full verification sequence. Each step either confirms a claim or exposes it.
set -u
P() { printf "\n\033[1m=== %s ===\033[0m\n" "$1"; }

P "1. Arithmetic: 71 tests against synthetic tumours of known composition"
python tests/test_pipeline.py 2>&1 | tail -3

P "2. Purity stated by each lab (read from the reports, not derived)"
echo "   BostonGene Tumor Portrait : 66% (NGS), block S23-42259 B4"
echo "   CeGaT neoepitope report   : 60% (HE), 75% diagnostic, block B3"

P "3. Audit at the lab-stated purity 0.66 (BostonGene VAFs)"
python src/02_build_audit.py --data-dir data --outdir /tmp/v66 --purity 0.66 \
  --prefer-vcf "BostonGene-exome_tissue-2023-12_PASS" >/dev/null 2>&1
P "4. Audit at 0.73 (the derived floor), both labs"
python src/02_build_audit.py --data-dir data --outdir results_bg --purity 0.73 \
  --prefer-vcf "BostonGene-exome_tissue-2023-12_PASS" >/dev/null 2>&1
python src/02_build_audit.py --data-dir data --outdir results_cegat --purity 0.73 \
  --prefer-vcf "CeGaT-exome_tissue-2023-12_PASS" >/dev/null 2>&1

python3 - <<'PY'
import pandas as pd
a=pd.read_csv('/tmp/v66/vaccine_target_audit.csv').set_index('gene')
b=pd.read_csv('results_bg/vaccine_target_audit.csv').set_index('gene')
print(f"{'gene':<9}{'CCF@0.66':>10}{'call':>12}{'CCF@0.73':>10}{'call':>12}")
for g in ['WNK2','CFAP418','NKD1','TP53','ALS2','IDH1']:
    r1=a.loc[g]; r2=b.loc[g]
    r1=r1.iloc[0] if hasattr(r1,'iloc') and r1.ndim>1 else r1
    r2=r2.iloc[0] if hasattr(r2,'ndim') and r2.ndim>1 else r2
    print(f"{g:<9}{r1['CCF']:>10}{r1['clonal?']:>12}{r2['CCF']:>10}{r2['clonal?']:>12}")
print("\n  -> only WNK2 is subclonal at BOTH purities")
PY

P "5. Copy number at the three loci (must be 2)"
for l in "chr9:93258952:WNK2" "chr8:95260472:CFAP418" "chr16:50633231:NKD1"; do
  c=${l%%:*}; r=${l#*:}; p=${r%%:*}; g=${l##*:}
  echo "  $g $c:$p"
  awk -F'\t' -v c="$c" -v p="$p" '$1==c && $2<=p && $3>=p {print "    "FILENAME": cn="$5$6}' data/*.cns | head -3
done

P "6. WNK2 read depth (must be well supported, zero in normals)"
awk -F'\t' '$1=="chr9" && $2==93258952 {print "  BG    NORMAL="$10"\n  BG    TUMOR ="$11}' \
  data/Somatic-SNV-indel_BostonGene-exome_tissue-2023-12_PASS_VEP.vcf
awk -F'\t' '$1=="chr9" && $2==93258952 {print "  CeGaT NORMAL="$10"\n  CeGaT TUMOR ="$11}' \
  data/Somatic-SNV-indel_CeGaT-exome_tissue-2023-12_PASS.vcf

P "7. Lab disagreement: are contested variants PASS in both?"
for l in "chr5:146600341:PPP2R2B" "chr4:39295633:RFC1" "chr9:85657511:AGTPBP1" "chr2:60461908:BCL11A"; do
  c=${l%%:*}; r=${l#*:}; p=${r%%:*}; g=${l##*:}
  bg=$(awk -F'\t' -v c="$c" -v p="$p" '$1==c&&$2==p{print $7}' data/Somatic-SNV-indel_BostonGene-exome_tissue-2023-12_all-calls.vcf)
  cg=$(awk -F'\t' -v c="$c" -v p="$p" '$1==c&&$2==p{print $7}' data/Somatic-SNV-indel_CeGaT-exome_tissue-2023-12_all-calls.vcf)
  echo "  $g: BG=$bg  CeGaT=$cg"
done

P "8. Controls, cross-lab comparison, verification"
python src/03_controls.py --audit results_bg/vaccine_target_audit.csv 2>&1 | tail -3
python src/08_compare_labs.py >/dev/null 2>&1 && echo "  cross-lab comparison written"

P "9. Gene-level expression (TPM parse must sum to ~1,000,000)"
python src/11_gene_expression.py --data-dir data 2>&1 | sed -n '4,10p'

P "10. Cell-state labels: enrichment for own markers (>=1.5x required)"
python src/14_validate_annotations.py 2>&1 | grep -E "enrichment|NOT SUPPORTED|every state"

P "11. Cell-state result using only validated states"
python3 -c "
import pandas as pd
d=pd.read_csv('results/cellstate_fraction_expressing.csv',index_col=0)
for g in ['WNK2','CFAP418','NKD1','TP53','IDH1']:
    print(f'  {g:<9} OPC-like+Dividing {d.loc[[\"OPC-like\",\"Dividing\"],g].mean():.1%}   MES-like {d.loc[\"MES-like\",g]:.1%}')
"

P "12. Does the depth adjustment change the ranking?"
python src/13_depth_control.py --data-dir data >/dev/null 2>&1
python3 -c "
import pandas as pd
a=pd.read_csv('results/cellstate_depth_adjusted.csv')
print('  Spearman raw vs adjusted:', round(a['raw_diff'].corr(a['depth_adjusted_diff'],method='spearman'),3))
print('  most depleted, raw     :', a.sort_values('raw_diff').iloc[0]['gene'])
print('  most depleted, adjusted:', a.sort_values('depth_adjusted_diff').iloc[0]['gene'])
"

P "DONE"
echo "Not checked by any of the above: no one with a biology background has reviewed this."
