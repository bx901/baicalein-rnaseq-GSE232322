import pandas as pd, numpy as np, json, sys, os
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist, squareform

S = os.path.dirname(os.path.abspath(__file__))
D, O = f"{S}/data", f"{S}/out"
os.makedirs(O, exist_ok=True)

t = pd.read_csv(f"{D}/T47D_raw.txt", sep="\t", index_col=0)
m = pd.read_csv(f"{D}/MCF7_raw.txt", sep="\t", index_col=0)
ann = pd.read_csv(f"{D}/T47D_annot.txt", sep="\t", index_col=0)[["external_gene_name", "entrezgene_id"]]
counts = t.join(m, how="inner")
counts.columns = ["T47D.Control.1","T47D.Control.2","T47D.Control.3","T47D.Baicalein.1","T47D.Baicalein.2","T47D.Baicalein.3",
                  "MCF7.Control.1","MCF7.Control.2","MCF7.Control.3","MCF7.Baicalein.1","MCF7.Baicalein.2","MCF7.Baicalein.3"]
meta = pd.DataFrame({"line":[c.split(".")[0] for c in counts.columns],
                     "treatment":[c.split(".")[1] for c in counts.columns]}, index=counts.columns)
sym = ann["external_gene_name"].reindex(counts.index).fillna(pd.Series(counts.index, index=counts.index))

# library sizes
libs = counts.sum()
libs.to_csv(f"{O}/library_sizes.csv")
print("library sizes (M):"); print((libs/1e6).round(2).to_string())

# pre-filter as in paper: >=5 counts in >=2 samples
keep = (counts >= 5).sum(axis=1) >= 2
counts_f = counts[keep]
print("genes before/after filter:", counts.shape[0], counts_f.shape[0])

def run(cnt, md, design, contrast, label):
    dds = DeseqDataSet(counts=cnt.T, metadata=md, design=design, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=contrast, quiet=True); st.summary()
    r = st.results_df.copy(); r["symbol"] = sym.reindex(r.index)
    r.to_csv(f"{O}/{label}.csv")
    sig = r[(r.padj < 0.05) & (r.log2FoldChange.abs() >= 1)]
    print(f"{label}: up={ (sig.log2FoldChange>0).sum()} down={(sig.log2FoldChange<0).sum()}  min padj={r.padj.min():.3g}")
    return dds, r

res = {}
for line in ["T47D","MCF7"]:
    sel = meta.line == line
    _, res[line] = run(counts_f.loc[:, sel], meta[sel], "~treatment", ["treatment","Baicalein","Control"], f"{line}_Baicalein_vs_Control")

# factorial model
dds_full = DeseqDataSet(counts=counts_f.T, metadata=meta, design="~line + treatment + line:treatment", quiet=True)
dds_full.deseq2()
print("coefficients:", list(dds_full.obsm["design_matrix"].columns))
inter_name = [c for c in dds_full.obsm["design_matrix"].columns if ":" in c][0]
st = DeseqStats(dds_full, contrast=np.array([1 if c == inter_name else 0 for c in dds_full.obsm["design_matrix"].columns]), quiet=True)
st.summary()
inter = st.results_df.copy(); inter["symbol"] = sym.reindex(inter.index)
inter["lfc_T47D"] = res["T47D"].log2FoldChange.reindex(inter.index)
inter["lfc_MCF7"] = res["MCF7"].log2FoldChange.reindex(inter.index)
inter["padj_T47D"] = res["T47D"].padj.reindex(inter.index)
inter["padj_MCF7"] = res["MCF7"].padj.reindex(inter.index)
inter = inter.sort_values("padj")
inter.to_csv(f"{O}/interaction_line_x_treatment.csv")
sig_i = inter[inter.padj < 0.05]
print(f"interaction (padj<0.05): {len(sig_i)}; with |interaction LFC|>=1: {(sig_i.log2FoldChange.abs()>=1).sum()}")
print("interaction term:", inter_name)

# classify genes
T = res["T47D"]; M = res["MCF7"]
sigT = (T.padj < 0.05) & (T.log2FoldChange.abs() >= 1)
sigM = (M.padj < 0.05) & (M.log2FoldChange.abs() >= 1)
sigI = (inter.padj < 0.05).reindex(T.index).fillna(False)
onlyT = sigT & ~sigM.reindex(T.index).fillna(False)
onlyM = sigM & ~sigT.reindex(M.index).fillna(False)
summary = {
  "T47D_DEG": int(sigT.sum()), "MCF7_DEG": int(sigM.sum()),
  "shared_DEG": int((sigT & sigM.reindex(T.index).fillna(False)).sum()),
  "T47D_only_threshold": int(onlyT.sum()), "MCF7_only_threshold": int(onlyM.sum()),
  "interaction_sig": int(sigI.sum()),
  "T47D_only_with_sig_interaction": int((onlyT & sigI).sum()),
  "MCF7_only_with_sig_interaction": int((onlyM & sigI).sum()),
  "interaction_sig_and_absLFCdiff_ge1": int(((inter.padj<0.05) & ((inter.lfc_T47D-inter.lfc_MCF7).abs()>=1)).sum()),
}
print(json.dumps(summary, indent=1))
json.dump(summary, open(f"{O}/summary.json","w"), indent=1)

# key genes table
key = ["CYP1A1","CYP1B1","GDF15","DDIT3","HRK","SLC7A11","GADD45A","BIRC5","CDKN1A","BMF","PPP1R15A","ATF3","ATF4","TRIB3","CHAC1","BCL2","MCM2","BBC3","PMAIP1","TP53","MDM2","E2F1","CCNB1","CDK1"]
kt = inter[inter.symbol.isin(key)].set_index("symbol").reindex(key)[["lfc_T47D","padj_T47D","lfc_MCF7","padj_MCF7","log2FoldChange","padj"]]
kt.columns = ["lfc_T47D","padj_T47D","lfc_MCF7","padj_MCF7","interaction_lfc","interaction_padj"]
kt.round(4).to_csv(f"{O}/key_genes.csv"); print(kt.round(3).to_string())

# VST-like transform: log2 of size-factor normalized counts (pydeseq2 vst)
dds_full.vst()
vst = pd.DataFrame(dds_full.layers["vst_counts"].T, index=counts_f.index, columns=counts_f.columns)
vst.to_csv(f"{O}/vst_counts.csv")

# ---- Figures ----
BLUE, RED, GRAY = "#1f5fa6", "#c0392b", "#8a8a8a"
col = {"T47D":BLUE, "MCF7":RED}
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9, "axes.spines.top":False, "axes.spines.right":False})

# PCA on top 500 variable genes
top = vst.var(axis=1).sort_values(ascending=False).index[:500]
X = vst.loc[top].T; X = X - X.mean()
U,Sv,Vt = np.linalg.svd(X, full_matrices=False)
pc = U*Sv; var = Sv**2/ (Sv**2).sum()
fig, ax = plt.subplots(figsize=(3.6,3.2))
for i,s in enumerate(X.index):
    ln, tr = s.split(".")[0], s.split(".")[1]
    ax.scatter(pc[i,0], pc[i,1], s=48, facecolor=col[ln] if tr=="Baicalein" else "white", edgecolor=col[ln], linewidth=1.5, zorder=3)
ax.set_xlabel(f"PC1 ({var[0]*100:.1f}%)"); ax.set_ylabel(f"PC2 ({var[1]*100:.1f}%)")
from matplotlib.lines import Line2D
h = [Line2D([],[],marker="o",ls="",mfc="white",mec=BLUE,label="T47D control"),Line2D([],[],marker="o",ls="",mfc=BLUE,mec=BLUE,label="T47D baicalein"),
     Line2D([],[],marker="o",ls="",mfc="white",mec=RED,label="MCF7 control"),Line2D([],[],marker="o",ls="",mfc=RED,mec=RED,label="MCF7 baicalein")]
ax.legend(handles=h, frameon=False, fontsize=7, loc="best"); ax.grid(alpha=.25, lw=.5)
fig.tight_layout(); fig.savefig(f"{O}/FigS7A_PCA.png", dpi=300); fig.savefig(f"{O}/FigS7A_PCA.pdf")
# PCA within each line
fig, axes = plt.subplots(1,2, figsize=(6.4,3.0))
for ax, ln in zip(axes, ["T47D","MCF7"]):
    v = vst.loc[:, vst.columns.str.startswith(ln)]
    tp = v.var(axis=1).sort_values(ascending=False).index[:500]
    Xl = v.loc[tp].T; Xl = Xl - Xl.mean(); U,Sv,Vt = np.linalg.svd(Xl, full_matrices=False); pcl=U*Sv; vl=Sv**2/(Sv**2).sum()
    for i,s in enumerate(Xl.index):
        tr = s.split(".")[1]; ax.scatter(pcl[i,0], pcl[i,1], s=48, facecolor=col[ln] if tr=="Baicalein" else "white", edgecolor=col[ln], linewidth=1.5, zorder=3)
        ax.annotate(s.split(".")[2], (pcl[i,0], pcl[i,1]), textcoords="offset points", xytext=(4,3), fontsize=7, color="#333")
    ax.set_title(ln, fontsize=9); ax.set_xlabel(f"PC1 ({vl[0]*100:.1f}%)"); ax.set_ylabel(f"PC2 ({vl[1]*100:.1f}%)"); ax.grid(alpha=.25, lw=.5)
fig.tight_layout(); fig.savefig(f"{O}/FigS7B_PCA_within_line.png", dpi=300); fig.savefig(f"{O}/FigS7B_PCA_within_line.pdf")
json.dump({"PC1":float(var[0]),"PC2":float(var[1])}, open(f"{O}/pca_var.json","w"))

# sample distance matrix
dist = squareform(pdist(vst.T.values, "euclidean"))
fig, ax = plt.subplots(figsize=(4.4,3.9))
im = ax.imshow(dist, cmap="Greys"); ax.set_xticks(range(12)); ax.set_yticks(range(12))
labs = [c.replace("Baicalein","Bai").replace("Control","Ctl") for c in vst.columns]
ax.set_xticklabels(labs, rotation=90, fontsize=7); ax.set_yticklabels(labs, fontsize=7)
cb = fig.colorbar(im, ax=ax, shrink=.75); cb.set_label("Euclidean distance (VST)", fontsize=8)
fig.tight_layout(); fig.savefig(f"{O}/FigS7C_sample_distances.png", dpi=300); fig.savefig(f"{O}/FigS7C_sample_distances.pdf")
pd.DataFrame(dist, index=vst.columns, columns=vst.columns).round(2).to_csv(f"{O}/sample_distances.csv")

# replicate-level heatmap of key genes (z-score within line)
hk = [g for g in key if g in set(sym.reindex(vst.index))]
ids = [sym[sym==g].index[0] for g in hk if (sym==g).any() and sym[sym==g].index[0] in vst.index]
hv = vst.loc[ids]; hv.index = [sym[i] for i in ids]
z = hv.copy()
for ln in ["T47D","MCF7"]:
    c = hv.columns.str.startswith(ln); sub = hv.loc[:, c]
    z.loc[:, c] = ((sub.T - sub.mean(axis=1)) / sub.std(axis=1).replace(0,1)).T
fig, ax = plt.subplots(figsize=(4.6, 0.25*len(z)+1.2))
im = ax.imshow(z.values, cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
ax.set_yticks(range(len(z))); ax.set_yticklabels(z.index, fontsize=7, style="italic")
ax.set_xticks(range(12)); ax.set_xticklabels(labs, rotation=90, fontsize=7)
ax.axvline(5.5, color="white", lw=2)
cb = fig.colorbar(im, ax=ax, shrink=.6); cb.set_label("row z-score (VST, within line)", fontsize=7)
fig.tight_layout(); fig.savefig(f"{O}/FigS8_replicate_heatmap.png", dpi=300); fig.savefig(f"{O}/FigS8_replicate_heatmap.pdf")

# interaction scatter: lfc T47D vs lfc MCF7, colored by interaction significance
d = inter.dropna(subset=["lfc_T47D","lfc_MCF7"])
fig, ax = plt.subplots(figsize=(3.8,3.6))
ns = d[d.padj >= 0.05]; si = d[d.padj < 0.05]
ax.scatter(ns.lfc_MCF7, ns.lfc_T47D, s=3, color="#c9c9c9", alpha=.5, lw=0, rasterized=True)
ax.scatter(si.lfc_MCF7, si.lfc_T47D, s=5, color=BLUE, alpha=.7, lw=0, rasterized=True, label=f"interaction padj < 0.05 (n={len(si)})")
lim = [min(d.lfc_MCF7.min(), d.lfc_T47D.min())-.5, max(d.lfc_MCF7.max(), d.lfc_T47D.max())+.5]
ax.plot(lim, lim, color=GRAY, lw=.8, ls="--"); ax.axhline(0,color=GRAY,lw=.5); ax.axvline(0,color=GRAY,lw=.5)
for g in ["CYP1A1","GDF15","DDIT3","HRK","SLC7A11","GADD45A","BIRC5","CDKN1A"]:
    r = d[d.symbol==g]
    if len(r): ax.annotate(g, (r.lfc_MCF7.iloc[0], r.lfc_T47D.iloc[0]), fontsize=6.5, style="italic", xytext=(3,2), textcoords="offset points")
ax.set_xlabel("log2FC MCF7 (baicalein vs control)"); ax.set_ylabel("log2FC T47D (baicalein vs control)")
ax.legend(frameon=False, fontsize=7, loc="upper left")
fig.tight_layout(); fig.savefig(f"{O}/FigS9_interaction_scatter.png", dpi=300); fig.savefig(f"{O}/FigS9_interaction_scatter.pdf")

# volcano p-value check
for ln in ["T47D","MCF7"]:
    r = res[ln]; print(ln, "top -log10 padj:", (-np.log10(r.padj.dropna().sort_values().head(5))).round(1).tolist())
print("done")
