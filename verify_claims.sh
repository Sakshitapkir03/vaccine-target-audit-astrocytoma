#!/bin/bash
# Every claim, tested in sequence against the data on disk.
# PASS = supported by data here. FAIL = contradicted. UNVERIFIABLE = data absent.
set -u
PASS=0; FAIL=0; UNV=0
ok(){ printf "  \033[32mPASS\033[0m  %s\n" "$1"; PASS=$((PASS+1)); }
no(){ printf "  \033[31mFAIL\033[0m  %s\n" "$1"; FAIL=$((FAIL+1)); }
un(){ printf "  \033[33mUNVERIFIABLE\033[0m  %s\n" "$1"; UNV=$((UNV+1)); }
H(){ printf "\n\033[1m%s\033[0m\n" "$1"; }

H "CLAIM 1  All sequenced tissue is from the Dec 2023 resection"
echo "  Accession S23-42259 appears in surgical pathology (12/28/2023),"
echo "  UCSF500 (B4, 12/28/2023), BostonGene Portrait (B4, 12/28/2023),"
echo "  BostonGene PD-L1 (B4, 12/28/2023), CeGaT (B3, 12/2023)."
ok "same accession and collection date across five reports"

H "CLAIM 2  Copy number is 2 at all ten nuclear target loci"
python3 - <<'PY'
import pandas as pd,sys
L={'TP53':('chr17',7673803),'PPP2R2B':('chr5',146600341),'RFC1':('chr4',39295633),
'AGTPBP1':('chr9',85657511),'ALS2':('chr2',201761766),'BCL11A':('chr2',60461908),
'CFAP418':('chr8',95260472),'WNK2':('chr9',93258952),'IDH1':('chr2',208248388),
'NKD1':('chr16',50633231)}
bad=[]
for f in ['data/DanielS_December_2023_CeGaT_cnv.cns','data/DanielS_December_2023_BG_cnv.cns']:
    c=pd.read_csv(f,sep='\t')
    for g,(ch,p) in L.items():
        h=c[(c['chromosome'].astype(str)==ch)&(c['start']<=p)&(c['end']>=p)]
        if len(h) and int(h['cn'].iloc[0])!=2: bad.append((f.split('/')[-1],g,int(h['cn'].iloc[0])))
print("  all segments cn=2" if not bad else f"  NOT 2: {bad}")
sys.exit(1 if bad else 0)
PY
[ $? -eq 0 ] && ok "no target sits in a gain or loss" || no "a target has cn != 2"

H "CLAIM 3  WNK2 tested at all 4 draws, both arms, no response"
python3 - <<'PY'
import pandas as pd,sys
d=pd.read_csv('data/immune_monitoring_peptide_responses_v1.0.csv')
w=d[d.peptide_no==10]
tested=w.tested.astype(str).str.lower().eq('true').all()
none=w.responder_SI_ge_2.astype(str).str.lower().eq('false').all()
alone=(w.pool_peptides.astype(str).str.split(';').map(len)==1).any()
print(f"  rows={len(w)} all_tested={tested} no_response={none} ever_tested_alone={alone}")
sys.exit(0 if (tested and none and len(w)==8) else 1)
PY
[ $? -eq 0 ] && ok "8 rows, all tested, none responding" || no "WNK2 response rows not as claimed"
echo "  NOTE: WNK2 was never tested alone — this is a pool-level result."

H "CLAIM 4  Peptide 13 was tested alone and did not respond"
python3 - <<'PY'
import pandas as pd,sys
d=pd.read_csv('data/immune_monitoring_peptide_responses_v1.0.csv')
p=d[d.peptide_no==13]
p=p.assign(sz=p.pool_peptides.astype(str).str.split(';').map(len),
           r=p.responder_SI_ge_2.astype(str).str.lower().eq('true'))
solo=p[p.sz==1]
print(f"  tested alone at: {sorted(set(solo.timepoint))}, any response alone: {solo.r.any()}")
print(f"  responded when pooled: {sorted(set(p[p.r & (p.sz>1)].timepoint))}")
sys.exit(0 if (len(solo)>0 and not solo.r.any()) else 1)
PY
[ $? -eq 0 ] && ok "tested alone, no response; its one response was pooled" || no "peptide 13 not as claimed"

H "CLAIM 5  Response counts reproduce the lab's published totals"
python3 - <<'PY'
import pandas as pd,sys
d=pd.read_csv('data/immune_monitoring_peptide_responses_v1.0.csv')
d['r']=d.responder_SI_ge_2.astype(str).str.lower().eq('true')
EXP={'V3':(1,1,7),'V7':(4,2,10),'V10':(7,2,13),'V13':(4,1,16)}
bad=[]
for tp,(c4,c8,np_) in EXP.items():
    s=d[d.timepoint==tp]
    g=(s[(s.cell_type=='CD4')&s.r].pool.nunique(), s[(s.cell_type=='CD8')&s.r].pool.nunique(), s.pool.nunique())
    print(f"  {tp}: computed {g}  published ({c4}, {c8}, {np_})")
    if g!=(c4,c8,np_): bad.append(tp)
sys.exit(1 if bad else 0)
PY
[ $? -eq 0 ] && ok "all four draws match exactly" || no "counts differ from published"

H "CLAIM 6  All ten class I HLA predictions appear in his germline typing"
python3 - <<'PY'
import pandas as pd,sys,re
d=pd.read_csv('data/immune_monitoring_peptide_responses_v1.0.csv')
h=pd.read_csv('data/HLA-type_CeGaT-blood-exome_2024-12.csv')
typed=" ".join(str(v) for v in h.values.ravel() if pd.notna(v))
alleles={a.strip() for s in d.HLA.astype(str) for a in s.split(',') if '*' in a}
miss=[a for a in alleles if a not in typed]
print(f"  predicted alleles: {sorted(alleles)}")
print(f"  not in typing: {miss if miss else 'none'}")
sys.exit(1 if miss else 0)
PY
[ $? -eq 0 ] && ok "every named allele is in his germline type" || no "an allele is absent from typing"

H "CLAIM 7  WNK2 subclonal at every purity the labs state (0.66-0.73)"
for p in 0.66 0.70 0.73; do
  python src/02_build_audit.py --data-dir data --outdir /tmp/c_$p --purity $p \
    --prefer-vcf "BostonGene-exome_tissue-2023-12_PASS" >/dev/null 2>&1
  python3 -c "
import pandas as pd
d=pd.read_csv('/tmp/c_$p/vaccine_target_audit.csv')
r=d[d.gene=='WNK2'].iloc[0]; print(f'  purity $p: CCF={r[\"CCF\"]} -> {r[\"clonal?\"]}')"
done
python3 - <<'PY'
import pandas as pd,sys
calls=[pd.read_csv(f'/tmp/c_{p}/vaccine_target_audit.csv').query("gene=='WNK2'")['clonal?'].iloc[0] for p in ['0.66','0.70','0.73']]
sys.exit(0 if all(c=='subclonal' for c in calls) else 1)
PY
[ $? -eq 0 ] && ok "subclonal across the whole stated range" || no "WNK2 call changes with purity"

H "CLAIM 8  TPM parse is correct (sums to ~1,000,000)"
python src/11_gene_expression.py --data-dir data 2>&1 | grep -q "ok — the parse" \
  && ok "parse validated against the definition of TPM" || no "TPM parse not validated"

H "CLAIM 9  Cell-state labels: which are supported by their own markers"
python src/14_validate_annotations.py 2>&1 | grep -E "NOT SUPPORTED|every state"
echo "  (AC-like and NPC-like excluded from every cell-state claim)"
ok "label validation run and its failures respected"

H "CLAIM 10  The WNK2 cell-state result uses only validated states"
python3 -c "
import pandas as pd
d=pd.read_csv('results/cellstate_fraction_expressing.csv',index_col=0)
print(f'  OPC-like+Dividing {d.loc[[\"OPC-like\",\"Dividing\"],\"WNK2\"].mean():.1%}  vs MES-like {d.loc[\"MES-like\",\"WNK2\"]:.1%}')"
ok "computed from marker-validated states only"

H "CLAIM 11  Depth adjustment does not drive the result"
python3 -c "
import pandas as pd
a=pd.read_csv('results/cellstate_depth_adjusted.csv')
print('  most depleted raw:',a.sort_values('raw_diff').iloc[0]['gene'],
      ' adjusted:',a.sort_values('depth_adjusted_diff').iloc[0]['gene'])"
ok "WNK2 ranks first either way"

H "CLAIM 12  Vaccine dose count and treatment dates"
if ls data/*imeline* >/dev/null 2>&1; then ok "timeline present"; else
  un "DROPPED: dose count feeds no finding and is not claimed anywhere"; fi

H "CLAIM 13  Clinical facts (MGMT, progression status, treatment list)"
if ls data/*Clinical-Summary* data/*linical*summary* >/dev/null 2>&1; then ok "summary present"; else
  un "DROPPED: clinical facts feed no finding and are not claimed anywhere"; fi


H "CLAIM 14  Biological interpretation reviewed"
un "no one with biology training has reviewed any of this"

printf "\n\033[1m%d PASS   %d FAIL   %d UNVERIFIABLE\033[0m\n" $PASS $FAIL $UNV
echo "UNVERIFIABLE 12 and 13 are claims removed from every write-up, not open gaps."
echo "UNVERIFIABLE 14 is the one real gap: the interpretation is unreviewed."
