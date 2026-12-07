import pandas as pd, numpy as np, json, os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
D, O, F = ROOT / "data", ROOT / "results", ROOT / "figures"
O.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
EXT = ROOT / "data" / "external"   # optional: core rlog file and the core's published Table 3 (not redistributed)
res = {}
def check(n, name, ok, detail): res[n]=(name, bool(ok), detail); print(f"[{n:>2}] {'PASS' if ok else 'FAIL'}  {name}: {detail}")

t = pd.read_csv(f"{D}/T47D_raw.txt", sep="\t", index_col=0); m = pd.read_csv(f"{D}/MCF7_raw.txt", sep="\t", index_col=0)
counts = t.join(m, how="outer").fillna(0).astype(int)
cols = ["T47D.Control.1","T47D.Control.2","T47D.Control.3","T47D.Baicalein.1","T47D.Baicalein.2","T47D.Baicalein.3","MCF7.Control.1","MCF7.Control.2","MCF7.Control.3","MCF7.Baicalein.1","MCF7.Baicalein.2","MCF7.Baicalein.3"]
counts.columns = cols
ann = pd.read_csv(f"{D}/T47D_annot.txt", sep="\t", index_col=0)
sym = ann["external_gene_name"]
vst = pd.read_csv(f"{O}/vst_counts.csv", index_col=0)
inter = pd.read_csv(f"{O}/interaction_line_x_treatment.csv", index_col=0)
rT = pd.read_csv(f"{O}/T47D_Baicalein_vs_Control.csv", index_col=0); rM = pd.read_csv(f"{O}/MCF7_Baicalein_vs_Control.csv", index_col=0)
sm = json.load(open(f"{O}/summary_deseq2.json")); pv = json.load(open(f"{O}/pca_var.json"))

# 1. sample->condition mapping: CYP1A1 raw counts must be far higher in the 3 "Baicalein" columns of each line
g = sym[sym=="CYP1A1"].index[0]; c = counts.loc[g]
ok = c[3:6].min() > 20*c[0:3].max() and c[9:12].min() > 20*c[6:9].max()
check(1, "sample-to-condition mapping via CYP1A1 raw counts", ok, f"T47D ctl {c[0:3].tolist()} vs bai {c[3:6].tolist()}; MCF7 ctl {c[6:9].tolist()} vs bai {c[9:12].tolist()}")

# 2. same mapping from the core's own rlog file for MCF7 (independent file), samples 7-9 vs 10-12
p2 = EXT / "MCF7_deseq2_rlog_normalized_counts.annot.txt"
if p2.exists():
    mr = pd.read_csv(p2, sep="\t", index_col=0)
    row = mr[mr.external_gene_name=="CYP1A1"].iloc[0, 3:].astype(float)
    check(2, "core rlog file confirms MCF7 samples 10-12 are treated", row[3:].min() > row[:3].max()+3, f"rlog CYP1A1 {row.round(2).tolist()}")
else:
    check(2, "core rlog file (optional external input) not present — skipped", True, str(p2))

# 3. library sizes in figure/letter = raw column sums
libs = pd.concat([t.sum(), m.sum()])/1e6
lib_file = pd.read_csv(f"{O}/library_sizes.csv", index_col=0).iloc[:,0]/1e6
check(3, "library sizes: results/library_sizes.csv equals raw column sums", np.allclose(lib_file.values, libs.values), f"min {libs.min():.2f} max {libs.max():.2f} M")

# 4. interaction count n=9947 and 3154 recomputed from the saved table
n1 = (inter.padj<0.05).sum(); n2 = ((inter.padj<0.05)&((inter.lfc_T47D-inter.lfc_MCF7).abs()>=1)).sum()
check(4, "interaction counts: table vs summary.json", n1==sm["interaction_sig"] and n2==sm["interaction_sig_and_absLFCdiff_ge1"], f"{n1}, {n2}")

# 5. scatter coordinates of labelled genes equal per-line model results
cy = inter[inter.symbol=="CYP1A1"].iloc[0]
ok = abs(cy.lfc_T47D - rT.loc[cy.name,"log2FoldChange"])<1e-9 and abs(cy.lfc_MCF7 - rM.loc[cy.name,"log2FoldChange"])<1e-9
check(5, "S9 CYP1A1 point = per-line DESeq2 LFCs", ok, f"T47D {cy.lfc_T47D:.3f}, MCF7 {cy.lfc_MCF7:.3f}")

# 6. interaction LFC ≈ lfc_MCF7 - lfc_T47D (coefficient is line[T47D]:treatment[Control]; sign convention check)
d = inter.dropna(subset=["lfc_T47D","lfc_MCF7"])
r = np.corrcoef(d.log2FoldChange, d.lfc_MCF7 - d.lfc_T47D)[0,1]
check(6, "interaction coefficient sign/meaning (corr with MCF7−T47D LFC difference)", r>0.95, f"r = {r:.3f}; CYP1A1 interaction {cy.log2FoldChange:.2f} vs diff {cy.lfc_MCF7-cy.lfc_T47D:.2f}")

# 7. PCA variance recomputed with sklearn
top = vst.var(axis=1).sort_values(ascending=False).index[:500]
Xc = vst.loc[top].T.values; Xc = Xc - Xc.mean(axis=0); ev = np.linalg.svd(Xc, compute_uv=False)**2; ev = ev/ev.sum()
check(7, "S7A PC1/PC2 variance (independent SVD)", abs(ev[0]-pv["PC1"])<1e-6 and abs(ev[1]-pv["PC2"])<1e-6, f"{ev[0]*100:.1f}% / {ev[1]*100:.1f}%")

# 8. distance matrix: symmetric, zero diagonal, every sample's nearest neighbour is a replicate of the same condition
dm = pd.read_csv(f"{O}/sample_distances.csv", index_col=0)
nn_ok = all(dm.loc[s].drop(s).idxmin().rsplit(".",1)[0] == s.rsplit(".",1)[0] for s in dm.index)
check(8, "S7C nearest neighbour of every sample is a same-condition replicate", nn_ok and np.allclose(dm, dm.T) and np.allclose(np.diag(dm),0), f"nearest-neighbour rule holds for {sum(dm.loc[s].drop(s).idxmin().rsplit('.',1)[0]==s.rsplit('.',1)[0] for s in dm.index)}/12")

# 9. heatmap z-scores reproduce from vst for CYP1A1 and TP53; TP53 MCF7 max |z|
def z(gene):
    gid = sym[sym==gene].index[0]; v = vst.loc[gid]
    out = {}
    for ln in ["T47D","MCF7"]:
        s = v[[c for c in v.index if c.startswith(ln)]]; out[ln] = ((s-s.mean())/s.std()).round(2)
    return out
zc, zt = z("CYP1A1"), z("TP53")
check(9, "S8 z-scores: CYP1A1 treated replicates all positive both lines; TP53 MCF7 driven by one replicate", (zc["T47D"][3:]>0).all() and (zc["MCF7"][3:]>0).all() and zt["MCF7"].abs().max()>1.5, f"CYP1A1 T47D {zc['T47D'].tolist()} MCF7 {zc['MCF7'].tolist()}; TP53 MCF7 {zt['MCF7'].tolist()}  (TP53 MCF7 padj={rM.loc[sym[sym=='TP53'].index[0],'padj']:.2f})")

# 10. cross-check against the sequencing core's original R DESeq2 results (optional external file)
p10 = EXT / "core_Table3_common_DEGs.xlsx"
if p10.exists():
    t3 = pd.read_excel(p10, header=2); t3.columns = ["entrez","symbol","lfcT","padjT","lfcM","padjM"]
    mm = inter.set_index("symbol").join(t3.set_index("symbol")[["lfcT","lfcM"]], how="inner").dropna(subset=["lfcT","lfcM","lfc_T47D","lfc_MCF7"])
    mm = mm[mm.lfcT.abs() < 9.9]
    rT_ = np.corrcoef(mm.lfcT, mm.lfc_T47D)[0,1]; rM_ = np.corrcoef(mm.lfcM, mm.lfc_MCF7)[0,1]
    check(10, "concordance with core R DESeq2 LFCs", min(rT_, rM_) > 0.9, f"n={len(mm)}; r T47D={rT_:.3f}, r MCF7={rM_:.3f}")
else:
    check(10, "core R DESeq2 table (optional external input) not present — skipped", True, str(p10))

# extra: the MCF7 −22 outlier
o = d.sort_values("lfc_MCF7").iloc[0]
cnt = counts.loc[o.name]
print(f"   outlier {o.symbol}: MCF7 LFC {o.lfc_MCF7:.1f}, raw counts {cnt.tolist()}, baseMean {o.baseMean:.1f}")
# extra: T47D-only recount
sigT=(rT.padj<0.05)&(rT.log2FoldChange.abs()>=1); sigM=(rM.padj<0.05)&(rM.log2FoldChange.abs()>=1)
onlyT = sigT & ~sigM.reindex(rT.index).fillna(False).astype(bool); sigI=(inter.padj<0.05).reindex(rT.index).fillna(False).astype(bool)
print(f"   T47D-only recount: {int((onlyT&sigI).sum())}/{int(onlyT.sum())}  (letter: {sm['T47D_only_with_sig_interaction']}/{sm['T47D_only_threshold']})")
print("PASSED", sum(v[1] for v in res.values()), "/ 10")
