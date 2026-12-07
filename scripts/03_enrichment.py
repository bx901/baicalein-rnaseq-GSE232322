"""Reproducible enrichment pipeline for the baicalein RNA-seq (GSE232322).
Inputs : results/T47D_Baicalein_vs_Control.csv, results/MCF7_Baicalein_vs_Control.csv (from 01), gene_sets/hallmark_v2022.1.Hs.json.
Outputs: results/Table_*.csv (GSEA, directionality, leading edge, modules), figures/Fig3D, Fig4A-D, FigS5.
"""
import pandas as pd, numpy as np, os, json
import gseapy as gp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
D, O, F = ROOT / "data", ROOT / "results", ROOT / "figures"
O.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
GS = ROOT / "gene_sets" / "hallmark_v2022.1.Hs.json"
SEED, NPERM = 0, 1000
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.spines.top":False,"axes.spines.right":False})
BLUE, RED, GRAY = "#1f5fa6", "#c0392b", "#8a8a8a"; col = {"T47D":BLUE,"MCF7":RED}

# ---- gene sets: the 50 MSigDB Hallmark sets (v2022.1.Hs) as exported by GSEA 4.3.2 after collapsing to the
# Human_Ensembl_Gene_ID_MSigDB.v2022.1.Hs chip; genes without an Ensembl mapping were dropped by that export, so some
# sets are smaller than the canonical GMT (tested set sizes are recorded in results/Table_GSEA_hallmark.csv).
gs = json.load(open(GS))
assert len(gs) == 50, len(gs)

# ---- DESeq2 results → ranked lists (Wald statistic), one symbol per gene (max |stat|)
res = {}
for ln in ["T47D","MCF7"]:
    r = pd.read_csv(f"{O}/{ln}_Baicalein_vs_Control.csv", index_col=0).dropna(subset=["stat","symbol"])
    r = r[~r.symbol.str.startswith("ENSG")]
    r = r.reindex(r.stat.abs().sort_values(ascending=False).index).drop_duplicates("symbol")
    res[ln] = r.set_index("symbol")
universe = sorted(set(res["T47D"].index) & set(res["MCF7"].index))
print("ranked genes:", {k: len(v) for k,v in res.items()}, "common universe", len(universe))

# ---- pre-ranked GSEA
gsea = {}
for ln in ["T47D","MCF7"]:
    rnk = res[ln].loc[universe, "stat"].sort_values(ascending=False)
    pre = gp.prerank(rnk=rnk, gene_sets=gs, permutation_num=NPERM, seed=SEED, min_size=15, max_size=500,
                     outdir=None, threads=4, verbose=False)
    t = pre.res2d.copy(); t["line"] = ln
    t = t.rename(columns={"Term":"gene_set","NOM p-val":"p_nominal","FDR q-val":"FDR_q","Lead_genes":"leading_edge"})
    gsea[ln] = t.set_index("gene_set")
allg = pd.concat([gsea["T47D"], gsea["MCF7"]]).reset_index()
allg[["gene_set","line","ES","NES","p_nominal","FDR_q","Tag %","Gene %","leading_edge"]].to_csv(f"{O}/Table_GSEA_hallmark.csv", index=False)
sig = allg[allg.FDR_q < 0.05]
print("FDR<0.05 sets: T47D", (sig.line=="T47D").sum(), "MCF7", (sig.line=="MCF7").sum())

# ---- directionality within selected sets (DEG counts, |LFC|>=1 & padj<0.05) + NES
sel = ["HALLMARK_APOPTOSIS","HALLMARK_P53_PATHWAY","HALLMARK_UNFOLDED_PROTEIN_RESPONSE","HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
       "HALLMARK_HYPOXIA","HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT","HALLMARK_MYC_TARGETS_V1","HALLMARK_DNA_REPAIR",
       "HALLMARK_XENOBIOTIC_METABOLISM","HALLMARK_ESTROGEN_RESPONSE_EARLY","HALLMARK_MTORC1_SIGNALING"]
rows = []
for s in sel:
    for ln in ["T47D","MCF7"]:
        r = res[ln].reindex([g for g in gs[s] if g in res[ln].index])
        d = r[(r.padj < 0.05) & (r.log2FoldChange.abs() >= 1)]
        up, dn = int((d.log2FoldChange>0).sum()), int((d.log2FoldChange<0).sum())
        g_ = gsea[ln].loc[s]
        rows.append(dict(gene_set=s, line=ln, set_size_tested=len(r), n_up=up, n_down=dn,
                         directionality=(up-dn)/(up+dn) if up+dn else np.nan, NES=g_.NES, FDR_q=g_.FDR_q))
dirt = pd.DataFrame(rows); dirt.to_csv(f"{O}/Table_directionality.csv", index=False)

# ---- Figure 3D: NES with FDR for a pre-selected panel of 13 Hallmark sets (stress, death, cell cycle, metabolism), both lines
short = lambda s: s.replace("HALLMARK_","").replace("_"," ").title().replace("Tnfa Signaling Via Nfkb","TNFα/NF-κB").replace("E2f","E2F").replace("G2m","G2M").replace("P53","p53").replace("Myc Targets V1","MYC targets V1").replace("Mtorc1","mTORC1").replace("Dna","DNA")
fig, ax = plt.subplots(figsize=(5.2, 4.2))
y = np.arange(len(sel)); h = 0.38
for i, (ln, off) in enumerate([("T47D", +h/2), ("MCF7", -h/2)]):
    sub = dirt[dirt.line==ln].set_index("gene_set").loc[sel]
    bars = ax.barh(y+off, sub.NES, height=h, color=col[ln], edgecolor="none", label=ln)
    for bar, q in zip(bars, sub.FDR_q): bar.set_alpha(1 if q < 0.05 else 0.35)
    for yy, (nes, q, u, d_) in zip(y+off, zip(sub.NES, sub.FDR_q, sub.n_up, sub.n_down)):
        ax.text(nes + 0.08 if nes>=0 else 0.08, yy, f"+{u}/−{d_}", va="center", ha="left", fontsize=5.5, color="#333")
ax.set_yticks(y); ax.set_yticklabels([short(s) for s in sel], fontsize=7); ax.invert_yaxis()
ax.axvline(0, color="black", lw=.6); ax.set_xlabel("Normalized enrichment score (pre-ranked GSEA)")
ax.set_xlim(-3.6, 3.6)
ax.legend(handles=[Patch(color=BLUE,label="T47D"),Patch(color=RED,label="MCF7"),Patch(color="#999",alpha=.35,label="FDR q ≥ 0.05 (faded)")], frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5,-0.12), ncol=3)
fig.tight_layout(); fig.savefig(f"{F}/Fig3D_hallmark_NES.png", dpi=300); fig.savefig(f"{F}/Fig3D_hallmark_NES.pdf")

# ---- Figure 4A: leading-edge genes of stress/apoptosis sets, LFC in both lines
le_sets = ["HALLMARK_APOPTOSIS","HALLMARK_P53_PATHWAY","HALLMARK_UNFOLDED_PROTEIN_RESPONSE","HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY","HALLMARK_HYPOXIA"]
le = {}
for s in le_sets:
    genes = set()
    for ln in ["T47D","MCF7"]:
        if gsea[ln].loc[s, "FDR_q"] < 0.25:   # standard GSEA reporting threshold for leading edge
            genes |= set(str(gsea[ln].loc[s, "leading_edge"]).split(";"))
    le[s] = sorted(genes)
le_rows = []
for s, genes in le.items():
    for g in genes:
        for ln in ["T47D","MCF7"]:
            if g in res[ln].index:
                r = res[ln].loc[g]; le_rows.append(dict(gene_set=s, gene=g, line=ln, log2FC=r.log2FoldChange, lfcSE=r.lfcSE, padj=r.padj))
let = pd.DataFrame(le_rows); let.to_csv(f"{O}/Table_leading_edge.csv", index=False)
# leading-edge genes in >=2 of the five sets AND |LFC|>=1 in either line
cnt = let.groupby("gene").gene_set.nunique()
piv = let.pivot_table(index="gene", columns="line", values="log2FC")
keep = cnt[(cnt>=2)].index.intersection(piv[(piv.abs()>=1).any(axis=1)].index)
piv = piv.loc[[g for g in keep if g in piv.index]].dropna()
piv = piv.reindex(piv.T47D.sort_values(ascending=False).index)
fig, ax = plt.subplots(figsize=(2.6, 0.2*len(piv)+1.0))
im = ax.imshow(piv[["T47D","MCF7"]].values, cmap="RdBu_r", vmin=-5, vmax=5, aspect="auto")
ax.set_yticks(range(len(piv))); ax.set_yticklabels(piv.index, fontsize=5.5, style="italic")
ax.set_xticks([0,1]); ax.set_xticklabels(["T47D","MCF7"], fontsize=7)
cb = fig.colorbar(im, ax=ax, shrink=.4); cb.set_label("log2FC", fontsize=6)
fig.tight_layout(); fig.savefig(f"{F}/Fig4A_leading_edge.png", dpi=300); fig.savefig(f"{F}/Fig4A_leading_edge.pdf")

# ---- Modules: literature-defined gene lists fixed independently of the GSEA results (see README);
# score = mean sign-aligned log2FC; 95% CI = t-interval on the between-gene SD (n-1 df), which accounts for
# heterogeneity among module genes. The SE-propagated interval (independent-genes assumption) is also saved for reference.
modules = {
 "Integrated stress response (ATF4/CHOP targets)": (["DDIT3","ATF3","ATF4","TRIB3","CHAC1","PPP1R15A","ASNS","SESN2","DDIT4","GDF15"], +1),
 "Mitochondrial apoptosis (BH3-only / effectors)": (["HRK","BBC3","PMAIP1","BMF","BCL2L11","BID","BAX","BAK1"], +1),
 "Anti-apoptotic survival genes (sign reversed)": (["BCL2","BCL2L1","MCL1","BIRC5","XIAP"], -1),
}
mrows, srows = [], []
for m, (genes, sign) in modules.items():
    for ln in ["T47D","MCF7"]:
        r = res[ln].reindex([g for g in genes if g in res[ln].index])
        for g, rr in r.iterrows():
            mrows.append(dict(module=m, gene=g, line=ln, log2FC=rr.log2FoldChange, lfcSE=rr.lfcSE, padj=rr.padj, aligned_log2FC=sign*rr.log2FoldChange))
        al = sign*r.log2FoldChange; n = len(al)
        from scipy import stats as _st
        tcrit = _st.t.ppf(0.975, n-1); sem_between = al.std(ddof=1)/np.sqrt(n)
        se_prop = np.sqrt((r.lfcSE**2).sum())/n
        srows.append(dict(module=m, line=ln, n_genes=n, score=al.mean(), CI95_low=al.mean()-tcrit*sem_between, CI95_high=al.mean()+tcrit*sem_between,
                          between_gene_SD=al.std(ddof=1), SE_propagated=se_prop,
                          n_sig=int(((r.padj<0.05)&(r.log2FoldChange.abs()>=1)).sum())))
mod = pd.DataFrame(mrows); msc = pd.DataFrame(srows)
mod.to_csv(f"{O}/Table_module_genes.csv", index=False); msc.to_csv(f"{O}/Table_module_scores.csv", index=False)
print(msc.round(2).to_string())

# Fig 4B: module gene heatmap (LFC, both lines) — explicit axes: label column | heatmap | colorbar
order = [(m,g) for m,(genes,_) in modules.items() for g in genes if ((mod.module==m)&(mod.gene==g)).any()]
mp = mod.pivot_table(index=["module","gene"], columns="line", values="log2FC")[["T47D","MCF7"]].reindex(order)
fig = plt.figure(figsize=(3.4, 0.2*len(mp)+1.0))
gsx = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.12], wspace=0.05, left=0.02, right=0.72, top=0.97, bottom=0.08)
axl, ax, cax = fig.add_subplot(gsx[0]), fig.add_subplot(gsx[1]), fig.add_subplot(gsx[2])
cax.set_position([0.93, 0.3, 0.03, 0.4])
im = ax.imshow(mp.values, cmap="RdBu_r", vmin=-6, vmax=6, aspect="auto")
ax.set_yticks(range(len(mp))); ax.set_yticklabels([g for _, g in mp.index], fontsize=6, style="italic"); ax.yaxis.tick_right()
ax.set_xticks([0,1]); ax.set_xticklabels(["T47D","MCF7"], fontsize=7)
axl.set_xlim(0,1); axl.set_ylim(len(mp)-0.5, -0.5); axl.axis("off")
b = 0
for m in modules:
    k = (mp.index.get_level_values(0)==m).sum(); ax.axhline(b+k-0.5, color="white", lw=2)
    axl.text(0.95, b+k/2-0.5, m.split(" (")[0].replace("Anti-apoptotic survival genes","Anti-apoptotic\nsurvival genes").replace("Integrated stress response","Integrated\nstress response").replace("Mitochondrial apoptosis","Mitochondrial\napoptosis"),
             fontsize=6, va="center", ha="right"); axl.plot([0.98,0.98],[b-0.3,b+k-0.7], color="black", lw=.8); b += k
cb = fig.colorbar(im, cax=cax); cb.set_label("log2FC", fontsize=6); cb.ax.tick_params(labelsize=6)
fig.savefig(f"{F}/Fig4B_module_heatmap.png", dpi=300, bbox_inches="tight"); fig.savefig(f"{F}/Fig4B_module_heatmap.pdf", bbox_inches="tight")

# Fig 4C: per-gene effect sizes with SE error bars
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.8), gridspec_kw=dict(width_ratios=[10,8,5]))
for ax, (m, (genes, sign)) in zip(axes, modules.items()):
    sub = mod[mod.module==m]; gl = [g for g in genes if g in set(sub.gene)]
    x = np.arange(len(gl)); w = 0.38
    for off, ln in [(-w/2,"T47D"),(w/2,"MCF7")]:
        d = sub[sub.line==ln].set_index("gene").reindex(gl)
        ax.bar(x+off, d.log2FC, w, yerr=d.lfcSE, color=col[ln], capsize=1.5, error_kw=dict(lw=.6), label=ln)
    ax.axhline(0, color="black", lw=.6); ax.set_xticks(x); ax.set_xticklabels(gl, rotation=90, fontsize=6.5, style="italic")
    ax.set_title(m.split(" (")[0].replace("Anti-apoptotic survival genes","Anti-apoptotic survival"), fontsize=7.5, loc="left"); ax.set_ylabel("log2FC ± SE", fontsize=7)
axes[0].legend(frameon=False, fontsize=6.5)
fig.tight_layout(); fig.savefig(f"{F}/Fig4C_module_effect_sizes.png", dpi=300); fig.savefig(f"{F}/Fig4C_module_effect_sizes.pdf")

# Fig 4D: module scores with 95% CI
fig, ax = plt.subplots(figsize=(3.6, 2.6))
x = np.arange(len(modules)); w = 0.38
for off, ln in [(-w/2,"T47D"),(w/2,"MCF7")]:
    d = msc[msc.line==ln].set_index("module").loc[list(modules)]
    ax.bar(x+off, d.score, w, yerr=[d.score-d.CI95_low, d.CI95_high-d.score], color=col[ln], capsize=2, error_kw=dict(lw=.7), label=ln)
ax.axhline(0, color="black", lw=.6); ax.set_xticks(x); ax.set_xticklabels([m.split(" (")[0].replace(" ", "\n", 1) for m in modules], fontsize=6.5)
ax.set_ylabel("Module score\n(mean sign-aligned log2FC, 95% CI)", fontsize=7); ax.legend(frameon=False, fontsize=6.5)
fig.tight_layout(); fig.savefig(f"{F}/Fig4D_module_scores.png", dpi=300); fig.savefig(f"{F}/Fig4D_module_scores.pdf")

# ---- Supplementary S5: leading-edge effect sizes with SE, genes with |LFC|>=1 in either line
s5 = let[let.gene.isin(piv.index)].pivot_table(index="gene", columns="line", values=["log2FC","lfcSE"])
s5 = s5.reindex(piv.index)
fig, ax = plt.subplots(figsize=(7.2, 2.8)); x = np.arange(len(s5)); w = 0.4
for off, ln in [(-w/2,"T47D"),(w/2,"MCF7")]:
    ax.bar(x+off, s5[("log2FC",ln)], w, yerr=s5[("lfcSE",ln)], color=col[ln], capsize=1, error_kw=dict(lw=.5), label=ln)
ax.axhline(0,color="black",lw=.6); ax.set_xticks(x); ax.set_xticklabels(s5.index, rotation=90, fontsize=6, style="italic"); ax.set_ylabel("log2FC ± SE", fontsize=7); ax.legend(frameon=False, fontsize=6.5)
fig.tight_layout(); fig.savefig(f"{F}/FigS5_leading_edge_effect_sizes.png", dpi=300); fig.savefig(f"{F}/FigS5_leading_edge_effect_sizes.pdf")

# summary for the text
summ = {ln: gsea[ln].loc[sel, ["NES","FDR_q"]].round(3).to_dict("index") for ln in ["T47D","MCF7"]}
json.dump({"gsea_universe_n": len(universe), "gsea_selected": summ, "n_leading_edge_genes": int(let.gene.nunique()), "heatmap_genes": int(len(piv)),
           "versions": {"gseapy": gp.__version__, "msigdb": "h.all.v2022.1.Hs", "nperm": NPERM, "seed": SEED}}, open(f"{O}/summary_enrichment.json","w"), indent=1)
print("done")
