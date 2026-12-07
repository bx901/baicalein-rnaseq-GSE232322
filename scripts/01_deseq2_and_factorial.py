import pandas as pd, numpy as np, json, os
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial.distance import pdist, squareform

from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
D, O, F = ROOT / "data", ROOT / "results", ROOT / "figures"
O.mkdir(exist_ok=True); F.mkdir(exist_ok=True)

t = pd.read_csv(f"{D}/T47D_raw.txt", sep="\t", index_col=0)
m = pd.read_csv(f"{D}/MCF7_raw.txt", sep="\t", index_col=0)
ann = pd.read_csv(f"{D}/T47D_annot.txt", sep="\t", index_col=0)[["external_gene_name", "entrezgene_id"]]
# Sample order in the core's matrices: 8132.BX.1-3 = T47D vehicle, 4-6 = T47D baicalein, 7-9 = MCF7 vehicle, 10-12 = MCF7 baicalein
# (GEO GSM7328321-GSM7328332 in the same order). Identity is verified from CYP1A1 induction in 04_validate.py.
t.columns = ["T47D.Control.1","T47D.Control.2","T47D.Control.3","T47D.Baicalein.1","T47D.Baicalein.2","T47D.Baicalein.3"]
m.columns = ["MCF7.Control.1","MCF7.Control.2","MCF7.Control.3","MCF7.Baicalein.1","MCF7.Baicalein.2","MCF7.Baicalein.3"]
# The two matrices do not share an identical gene list (the core filtered each project separately). Per-line analyses
# use each line's own matrix; the factorial model uses the union, with genes absent from one matrix set to 0 counts.
counts = t.join(m, how="outer").fillna(0).astype(int)
print("genes: T47D", t.shape[0], "MCF7", m.shape[0], "union", counts.shape[0], "shared", len(t.index.intersection(m.index)))
meta = pd.DataFrame({"line":[c.split(".")[0] for c in counts.columns],
                     "treatment":[c.split(".")[1] for c in counts.columns]}, index=counts.columns)
sym = ann["external_gene_name"].reindex(counts.index).fillna(pd.Series(counts.index, index=counts.index))

# library sizes (true column sums of each line's own matrix)
libs = pd.concat([t.sum(), m.sum()]); libs.name = "assigned_reads"
libs.to_csv(f"{O}/library_sizes.csv")
print("library sizes (M):"); print((libs/1e6).round(2).to_string())

# pre-filter as in paper: >=5 counts in >=2 samples (applied within each analysis' own matrix)
def prefilter(c): return c[(c >= 5).sum(axis=1) >= 2]
per_line = {"T47D": prefilter(t), "MCF7": prefilter(m)}
counts_f = prefilter(counts)
print("genes after filter: T47D", per_line["T47D"].shape[0], "MCF7", per_line["MCF7"].shape[0], "factorial", counts_f.shape[0])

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
    c = per_line[line]
    _, res[line] = run(c, meta.loc[c.columns], "~treatment", ["treatment","Baicalein","Control"], f"{line}_Baicalein_vs_Control")

# factorial model
dds_full = DeseqDataSet(counts=counts_f.T, metadata=meta, design="~line + treatment + line:treatment", quiet=True)
# NOTE: pydeseq2 uses alphabetical reference levels (line=MCF7, treatment=Baicalein); the interaction coefficient is
# therefore (MCF7 response) - (T47D response). We report the natural sign (T47D - MCF7) in an explicit column below.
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
inter["response_diff_T47D_minus_MCF7"] = -inter["log2FoldChange"]
inter = inter.sort_values("padj")
inter.to_csv(f"{O}/interaction_line_x_treatment.csv")
sig_i = inter[inter.padj < 0.05]
print(f"interaction (padj<0.05): {len(sig_i)}; with |interaction LFC|>=1: {(sig_i.log2FoldChange.abs()>=1).sum()}")
print("interaction term:", inter_name)

# classify genes
T = res["T47D"]; M = res["MCF7"]
sigT = (T.padj < 0.05) & (T.log2FoldChange.abs() >= 1)
sigM = (M.padj < 0.05) & (M.log2FoldChange.abs() >= 1)
sigI = (inter.padj < 0.05)
onlyT = sigT & ~sigM.reindex(T.index).fillna(False).astype(bool)
onlyM = sigM & ~sigT.reindex(M.index).fillna(False).astype(bool)
sigI_T = sigI.reindex(T.index).fillna(False).astype(bool); sigI_M = sigI.reindex(M.index).fillna(False).astype(bool)
summary = {
  "T47D_DEG": int(sigT.sum()), "MCF7_DEG": int(sigM.sum()),
  "shared_DEG_any_direction": int((sigT & sigM.reindex(T.index).fillna(False).astype(bool)).sum()),
  "shared_DEG_same_direction": int((sigT & sigM.reindex(T.index).fillna(False).astype(bool) & (np.sign(T.log2FoldChange) == np.sign(M.log2FoldChange.reindex(T.index)))).sum()),
  "T47D_only_threshold": int(onlyT.sum()), "MCF7_only_threshold": int(onlyM.sum()),
  "interaction_sig": int(sigI.sum()),
  "T47D_only_with_sig_interaction": int((onlyT & sigI_T).sum()),
  "MCF7_only_with_sig_interaction": int((onlyM & sigI_M).sum()),
  "interaction_sig_and_absLFCdiff_ge1": int(((inter.padj<0.05) & ((inter.lfc_T47D-inter.lfc_MCF7).abs()>=1)).sum()),
}
print(json.dumps(summary, indent=1))
json.dump(summary, open(f"{O}/summary_deseq2.json","w"), indent=1)

# key genes table
key = ["CYP1A1","CYP1B1","GDF15","DDIT3","HRK","SLC7A11","GADD45A","BIRC5","CDKN1A","BMF","PPP1R15A","ATF3","ATF4","TRIB3","CHAC1","BCL2","MCM2","BBC3","PMAIP1","TP53","MDM2","E2F1","CCNB1","CDK1"]
kt = inter[inter.symbol.isin(key)].set_index("symbol").reindex(key)[["lfc_T47D","padj_T47D","lfc_MCF7","padj_MCF7","log2FoldChange","padj"]]
kt.columns = ["lfc_T47D","padj_T47D","lfc_MCF7","padj_MCF7","interaction_lfc","interaction_padj"]
kt.round(4).to_csv(f"{O}/key_genes.csv"); print(kt.round(3).to_string())

# variance-stabilising transform (pydeseq2 vst)
dds_full.vst()
vst = pd.DataFrame(dds_full.layers["vst_counts"].T, index=counts_f.index, columns=counts_f.columns)
vst.to_csv(f"{O}/vst_counts.csv")
json.dump({"pydeseq2": __import__("pydeseq2").__version__}, open(f"{O}/versions_01.json","w"))

# padj underflow check (padj == 0 arises from floating-point underflow of the Wald p-value; report as < 1e-300)
for ln in ["T47D","MCF7"]:
    print(ln, "genes with padj == 0 (underflow):", int((res[ln].padj == 0).sum()))
print("done")
