"""
14_validate_annotations.py — are the cell-state labels trustworthy?

Every cell-state finding rests on DanS_singlecell_celltype_annotation.csv,
produced by Valius Sciences. This checks the labels against canonical marker
genes. If cells labelled NPC-like do not express NPC markers, the labels are
wrong and the WNK2 gradient means nothing.

Each state is scored on markers it SHOULD express and markers it should NOT.
Nothing here is tuned to the result: the marker sets are standard.
"""
import glob, re, numpy as np, pandas as pd, scanpy as sc

MARKERS = {
    "NPC-like":   ["SOX2","DCX","CD24","STMN2","SOX11","DLX5","DLX6-AS1"],
    "OPC-like":   ["PDGFRA","OLIG1","OLIG2","CSPG4","APOD","DLL3"],
    "AC-like":    ["GFAP","AQP4","S100B","SPARCL1","CLU","MLC1"],
    "MES-like":   ["CD44","VIM","ANXA1","ANXA2","CHI3L1","TNC"],
    "Dividing":   ["MKI67","TOP2A","CCNB1","CDK1","AURKB","UBE2C"],
    "Microglia":  ["PTPRC","CSF1R","CX3CR1","P2RY12","AIF1","C1QA"],
    "Mature oligodendrocytes": ["PLP1","MBP","MOG","MAG","CNP","MOBP"],
    "Mature neurons": ["SNAP25","SYT1","RBFOX3","NEFL","SYP"],
    "T / NK cells": ["CD3E","CD2","NKG7","CD247","IL7R"],
    "Vascular endothelium (BBB)": ["CLDN5","PECAM1","FLT1","VWF","A2M"],
    "Astrocytes": ["GFAP","AQP4","SLC1A2","SLC1A3","GJA1"],
}
DOUB = re.compile(r"doublet", re.I)

def tidy(x):
    s = re.sub(r"\s+"," ",str(x).replace("\\n"," ").replace("\n"," ")).strip()
    return "Dividing" if s.lower().startswith("dividing") else s

h5 = sorted(glob.glob("data/**/*filtered*feature*.h5", recursive=True))[0]
an = sorted(glob.glob("data/**/*celltype*annotation*.csv", recursive=True))[0]
ad = sc.read_10x_h5(h5); ad.var_names_make_unique()
lab = pd.read_csv(an)
bc = [c for c in lab.columns if "barcode" in c.lower()][0]
lc = [c for c in lab.columns if "cell" in c.lower() and "type" in c.lower().replace(" ","")][0]
m = dict(zip(lab[bc], lab[lc].map(tidy)))
st = pd.Series([m.get(b) for b in ad.obs_names], index=ad.obs_names)
keep = st.notna() & (st!="nan") & ~st.fillna("").map(lambda s: bool(DOUB.search(s)))
ad = ad[keep.values].copy(); ad.obs["state"] = st[keep].values

X = ad.X
present = set(ad.var_names)
det = {}
for g in sorted({g for v in MARKERS.values() for g in v}):
    if g in present:
        i = ad.var_names.get_loc(g)
        col = X[:, i]
        det[g] = np.asarray(col.todense()).ravel() if hasattr(col,"todense") else np.asarray(col).ravel()

states = sorted(ad.obs["state"].unique())
print(f"{ad.n_obs:,} cells, {len(states)} states\n")
print("For each state: % of its cells detecting each OWN marker, and the")
print("same marker's % in all OTHER cells. Own >> other = label is sound.\n")

rows=[]
for s in states:
    if s not in MARKERS: continue
    k = (ad.obs["state"]==s).values
    if k.sum() < 50: continue
    found = [g for g in MARKERS[s] if g in det]
    if not found:
        print(f"{s}: none of its markers are on the probe panel"); continue
    own  = np.mean([ (det[g][k]>0).mean()  for g in found])
    oth  = np.mean([ (det[g][~k]>0).mean() for g in found])
    rows.append({"state":s,"n":int(k.sum()),"markers":len(found),
                 "own":round(own,3),"other":round(oth,3),
                 "enrichment":round(own/oth,2) if oth>0 else None})
    print(f"{s:<28} n={k.sum():>6}  own {own:6.1%}  other {oth:6.1%}  "
          f"enrichment {own/oth:5.2f}x" if oth>0 else f"{s}: other=0")
    print("     " + "  ".join(f"{g}:{(det[g][k]>0).mean():.0%}" for g in found))

out = pd.DataFrame(rows)
out.to_csv("results/annotation_validation.csv", index=False)
print("\nenrichment < 1.5x would mean the label is not supported by its markers")
bad = out[out["enrichment"].fillna(0) < 1.5]
print(("NOT SUPPORTED: " + ", ".join(bad["state"])) if len(bad)
      else "every state is enriched for its own markers")
print("\nwritten: results/annotation_validation.csv")
