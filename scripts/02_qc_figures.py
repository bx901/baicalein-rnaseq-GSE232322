import pandas as pd, numpy as np, json, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.spatial.distance import pdist, squareform
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
D, O, F = ROOT / "data", ROOT / "results", ROOT / "figures"
O.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
ann = pd.read_csv(f"{D}/T47D_annot.txt", sep="\t", index_col=0); sym = ann["external_gene_name"]
vst = pd.read_csv(f"{O}/vst_counts.csv", index_col=0)
inter = pd.read_csv(f"{O}/interaction_line_x_treatment.csv", index_col=0)
BLUE, RED, GRAY = "#1f5fa6", "#c0392b", "#8a8a8a"; col = {"T47D":BLUE, "MCF7":RED}
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9, "axes.spines.top":False, "axes.spines.right":False})
full = [c.replace(".", " ").replace("Baicalein", "baicalein").replace("Control", "control") for c in vst.columns]

# ---- S7A: PCA all samples
top = vst.var(axis=1).sort_values(ascending=False).index[:500]
X = vst.loc[top].T; X = X - X.mean(); U,Sv,Vt = np.linalg.svd(X, full_matrices=False); pc = U*Sv; var = Sv**2/(Sv**2).sum()
fig, ax = plt.subplots(figsize=(3.6,3.2))
for i,s in enumerate(X.index):
    ln, tr = s.split(".")[0], s.split(".")[1]
    ax.scatter(pc[i,0], pc[i,1], s=48, facecolor=col[ln] if tr=="Baicalein" else "white", edgecolor=col[ln], linewidth=1.5, zorder=3)
ax.set_xlabel(f"PC1 ({var[0]*100:.1f}%)"); ax.set_ylabel(f"PC2 ({var[1]*100:.1f}%)")
h = [Line2D([],[],marker="o",ls="",mfc="white",mec=BLUE,label="T47D control"),Line2D([],[],marker="o",ls="",mfc=BLUE,mec=BLUE,label="T47D baicalein"),
     Line2D([],[],marker="o",ls="",mfc="white",mec=RED,label="MCF7 control"),Line2D([],[],marker="o",ls="",mfc=RED,mec=RED,label="MCF7 baicalein")]
ax.legend(handles=h, frameon=False, fontsize=7, loc="center"); ax.grid(alpha=.25, lw=.5)
fig.tight_layout(); fig.savefig(f"{F}/FigS7A_PCA.png", dpi=300); fig.savefig(f"{F}/FigS7A_PCA.pdf")
json.dump({"PC1":float(var[0]),"PC2":float(var[1])}, open(f"{O}/pca_var.json","w"))

# ---- S7B: PCA within line (labels placed away from points, legend instead of numbers)
fig, axes = plt.subplots(1,2, figsize=(6.6,3.1))
for ax, ln in zip(axes, ["T47D","MCF7"]):
    v = vst.loc[:, vst.columns.str.startswith(ln)]
    tp = v.var(axis=1).sort_values(ascending=False).index[:500]
    Xl = v.loc[tp].T; Xl = Xl - Xl.mean(); U,Sv,Vt = np.linalg.svd(Xl, full_matrices=False); pcl=U*Sv; vl=Sv**2/(Sv**2).sum()
    for i,s in enumerate(Xl.index):
        tr, rep = s.split(".")[1], s.split(".")[2]
        ax.scatter(pcl[i,0], pcl[i,1], s=40, facecolor=col[ln] if tr=="Baicalein" else "white", edgecolor=col[ln], linewidth=1.4, zorder=3)
    ax.set_title(ln, fontsize=9); ax.set_xlabel(f"PC1 ({vl[0]*100:.1f}%)"); ax.set_ylabel(f"PC2 ({vl[1]*100:.1f}%)"); ax.grid(alpha=.25, lw=.5)
    ax.margins(x=0.3, y=0.25)
    ax.legend(handles=[Line2D([],[],marker="o",ls="",mfc="white",mec=col[ln],label="control"),Line2D([],[],marker="o",ls="",mfc=col[ln],mec=col[ln],label="baicalein")],
              frameon=False, fontsize=7, loc="upper center", ncol=2, bbox_to_anchor=(0.5, -0.28))
fig.tight_layout(); fig.savefig(f"{F}/FigS7B_PCA_within_line.png", dpi=300); fig.savefig(f"{F}/FigS7B_PCA_within_line.pdf")

# ---- S7C: distance matrix, full labels
dist = squareform(pdist(vst.T.values, "euclidean"))
fig, ax = plt.subplots(figsize=(4.8,4.2))
im = ax.imshow(dist, cmap="Greys"); ax.set_xticks(range(12)); ax.set_yticks(range(12))
ax.set_xticklabels(full, rotation=90, fontsize=7); ax.set_yticklabels(full, fontsize=7)
cb = fig.colorbar(im, ax=ax, shrink=.75); cb.set_label("Euclidean distance between samples (VST, all genes)", fontsize=7)
fig.tight_layout(); fig.savefig(f"{F}/FigS7C_sample_distances.png", dpi=300); fig.savefig(f"{F}/FigS7C_sample_distances.pdf")
pd.DataFrame(dist, index=vst.columns, columns=vst.columns).round(2).to_csv(f"{O}/sample_distances.csv")

# ---- S8: replicate heatmap as log2 change vs. within-line control mean; genes = those discussed in the text (fixed list below)
key = ["CYP1A1","CYP1B1","GDF15","DDIT3","ATF3","ATF4","TRIB3","CHAC1","PPP1R15A","GADD45A","CDKN1A","HRK","BBC3","PMAIP1","BMF","BCL2","BIRC5","MCM2","E2F1","CCNB1","CDK1","SLC7A11"]
ids = [sym[sym==g].index[0] for g in key if (sym==g).any() and sym[sym==g].index[0] in vst.index]
hv = vst.loc[ids]; hv.index = [sym[i] for i in ids]
lr = hv.copy()
for ln in ["T47D","MCF7"]:
    c = hv.columns.str.startswith(ln); ctl = hv.loc[:, hv.columns.str.startswith(f"{ln}.Control")].mean(axis=1)
    lr.loc[:, c] = (hv.loc[:, c].T - ctl).T
vmax = 6
fig, ax = plt.subplots(figsize=(4.9, 0.24*len(lr)+1.5))
im = ax.imshow(lr.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
ax.set_yticks(range(len(lr))); ax.set_yticklabels(lr.index, fontsize=7, style="italic")
ax.set_xticks(range(12)); ax.set_xticklabels(full, rotation=90, fontsize=7)
ax.axvline(5.5, color="white", lw=2.5)
for j in range(12):
    for i in range(len(lr)):
        v = lr.values[i,j]
        if abs(v) >= 1 and j in (3,4,5,9,10,11):
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=5, color="white" if abs(v)>3 else "#222")
cb = fig.colorbar(im, ax=ax, shrink=.5); cb.set_label("log2 change vs. mean of same-line controls (VST)", fontsize=7)
fig.tight_layout(); fig.savefig(f"{F}/FigS8_replicate_heatmap.png", dpi=300); fig.savefig(f"{F}/FigS8_replicate_heatmap.pdf")
lr.round(3).to_csv(f"{O}/FigS8_values.csv")

# ---- S9: interaction scatter, clipped axes, non-overlapping labels
d = inter.dropna(subset=["lfc_T47D","lfc_MCF7"])
L = 13
out_of_range = int(((d.lfc_MCF7.abs() > L) | (d.lfc_T47D.abs() > L)).sum())
fig, ax = plt.subplots(figsize=(4.0,3.8))
ns = d[d.padj >= 0.05]; si = d[d.padj < 0.05]
ax.scatter(ns.lfc_MCF7.clip(-L,L), ns.lfc_T47D.clip(-L,L), s=3, color="#c9c9c9", alpha=.6, lw=0, rasterized=True, label=f"interaction padj ≥ 0.05 (n={len(ns):,})")
ax.scatter(si.lfc_MCF7.clip(-L,L), si.lfc_T47D.clip(-L,L), s=5, color=BLUE, alpha=.7, lw=0, rasterized=True, label=f"interaction padj < 0.05 (n={len(si):,})")
ax.plot([-L,L],[-L,L], color=GRAY, lw=.8, ls="--"); ax.axhline(0,color=GRAY,lw=.5); ax.axvline(0,color=GRAY,lw=.5)
ax.set_xlim(-L,L); ax.set_ylim(-L,L)
# label positions: (gene, text x, text y)
lab = {"CYP1A1":(9.3,12.6),"GDF15":(-9.5,8.5),"HRK":(-9.5,6.4),"DDIT3":(-9.5,4.3),"GADD45A":(-9.5,2.2),"CDKN1A":(5.5,-3.0),"SLC7A11":(5.5,-5.0),"BIRC5":(5.5,-7.0)}
for g,(tx,ty) in lab.items():
    r = d[d.symbol==g]
    if not len(r): continue
    x, y = r.lfc_MCF7.iloc[0], r.lfc_T47D.iloc[0]
    ax.scatter([x],[y], s=14, facecolor="none", edgecolor="black", lw=.7, zorder=4)
    ax.annotate(g, (x,y), (tx,ty), fontsize=6.5, style="italic", ha="left" if tx>0 else "left", va="center",
                arrowprops=dict(arrowstyle="-", lw=.5, color="#444", shrinkA=0, shrinkB=2), zorder=5)
ax.set_xlabel("log2FC MCF7 (baicalein vs control)"); ax.set_ylabel("log2FC T47D (baicalein vs control)")
ax.legend(frameon=False, fontsize=6.5, loc="lower right", handletextpad=0.2)
ax.text(-L+0.4, L-0.6, f"axes clipped at ±{L}; {out_of_range} genes outside range", fontsize=6, color="#555", va="top")
fig.tight_layout(); fig.savefig(f"{F}/FigS9_interaction_scatter.png", dpi=300); fig.savefig(f"{F}/FigS9_interaction_scatter.pdf")
print("figures done; out of range:", out_of_range)
