# Baicalein RNA-seq in luminal breast cancer cells (GSE232322) — analysis code

Code and results for:
Alshuhani FZ, Xhabija B. *Baicalein induces a shared CYP1A1 response and a cell line-dependent stress- and apoptosis-associated transcriptional program in luminal breast cancer cells.* Biochemistry and Biophysics Reports (under revision, BBREP-D-26-01806).

## Data

Raw reads and RSEM expected counts are in NCBI GEO under **GSE232322** (T47D and MCF7, vehicle vs 100 µM baicalein, 24 h, n = 3 per condition; GSM7328321–GSM7328332).

The scripts read three files from `data/` (not redistributed here; download from GEO):

| File | Content | Columns |
|---|---|---|
| `data/T47D_raw.txt` | RSEM expected counts, T47D (tab-separated, Ensembl gene IDs as row names) | 8132.BX.1–3 = vehicle 1–3; 8132.BX.4–6 = baicalein 1–3 |
| `data/MCF7_raw.txt` | RSEM expected counts, MCF7 | 8132.BX.7–9 = vehicle 1–3; 8132.BX.10–12 = baicalein 1–3 |
| `data/T47D_annot.txt` | Ensembl 105 annotation table from the sequencing core (columns `external_gene_name`, `entrezgene_id`, …) | — |

The two count matrices were filtered separately by the sequencing core and do not contain an identical gene list (28,848 and 28,851 genes; 25,601 shared). Per-line analyses use each line's own matrix; the factorial model uses the union with absent genes set to 0 counts. Sample identity is verified from CYP1A1 induction in `04_validate.py`.

Optional external files for `04_validate.py` (checks 2 and 10; skipped if absent): `data/external/MCF7_deseq2_rlog_normalized_counts.annot.txt` (the core's rlog table) and `data/external/core_Table3_common_DEGs.xlsx` (the core's original R DESeq2 results for the 170 common DEGs). These are the sequencing core's deliverables and are not redistributed.

## Running
~~~
pip install -r requirements.txt
python scripts/01_deseq2_and_factorial.py   # ~2 min
python scripts/02_qc_figures.py
python scripts/03_enrichment.py             # ~15 s
python scripts/04_validate.py
~~~

Run from the repository root (paths are resolved relative to the scripts, so any working directory works). Outputs go to `results/` (tables) and `figures/`. The committed `results/` and `figures/` were produced by exactly this sequence with the pinned versions in `requirements.txt` (Python 3.13, Linux x86-64); GSEA uses a fixed seed, and a clean re-run on the same platform reproduces every committed table bit-for-bit.

**Cross-platform tolerance.** Re-running on different hardware or operating systems gives the same effect sizes (per-gene log2FC within 1e-4 for all but near-zero-count genes; NES within 0.06; identical directionality counts and module scores) but can move a handful of genes or gene sets that sit exactly on a significance threshold. For example, on macOS (Apple Silicon, Python 3.12) the interaction term yields 9,904 genes at padj < 0.05 instead of 9,914 (the ten genes that differ all had padj = 0.050 in the committed run), the T47D DEG count is 4,776 instead of 4,777, and 26 instead of 25 T47D Hallmark sets reach FDR q < 0.05. The manuscript reports the committed (Linux) values.

| Script | What it does | Outputs |
|---|---|---|
| `01_deseq2_and_factorial.py` | pyDESeq2 per line (baicalein vs vehicle; unshrunken log2FC; pre-filter ≥ 5 counts in ≥ 2 samples), and the factorial model ~ cell line + treatment + cell line:treatment on all 12 libraries; VST | `T47D_Baicalein_vs_Control.csv`, `MCF7_Baicalein_vs_Control.csv`, `interaction_line_x_treatment.csv` (Supplementary Table S1), `vst_counts.csv`, `library_sizes.csv`, `summary_deseq2.json` |
| `02_qc_figures.py` | PCA, sample distances, replicate heatmap, interaction scatter | Supplementary Figures S7, S8, S9; `sample_distances.csv`, `pca_var.json` |
| `03_enrichment.py` | pre-ranked GSEA against the Hallmark collection (gseapy, 1,000 permutations, seed 0, set size 15–500), leading-edge extraction (sets with FDR q < 0.25), directionality counts, module scores | Figures 3D, 4A–D, S5; `Table_GSEA_hallmark.csv`, `Table_directionality.csv`, `Table_leading_edge.csv`, `Table_module_genes.csv`, `Table_module_scores.csv` (Supplementary Table S2) |
| `04_validate.py` | ten consistency checks of the committed tables against the raw counts (sample identity, library sizes, interaction sign, PCA, distances, concordance with the core's R DESeq2) | console report |

## Notes on conventions

- **Interaction sign.** pyDESeq2 assigns reference levels alphabetically (line = MCF7, treatment = Baicalein), so the raw `log2FoldChange` of the interaction term equals (MCF7 response − T47D response). The column `response_diff_T47D_minus_MCF7` gives the natural sign. The Wald p-value is sign-invariant.
- **padj = 0** in the tables means the Wald p-value underflowed double precision (< 1e-300); 81 genes in T47D, 1 in MCF7.
- **Gene sets.** `gene_sets/hallmark_v2022.1.Hs.json` holds the 50 MSigDB Hallmark sets (h.all.v2022.1.Hs) as exported by GSEA 4.3.2 after collapsing to the Human_Ensembl_Gene_ID_MSigDB.v2022.1.Hs chip. Genes without an Ensembl mapping were dropped by that export, so some sets are smaller than the canonical GMT (e.g., PANCREAS_BETA_CELLS 27 vs 40); tested set sizes are in `Table_GSEA_hallmark.csv`.
- **GSEA ranking.** Genes are ranked by the DESeq2 Wald statistic; genes without a symbol are excluded and duplicate symbols are collapsed to the Ensembl ID with the largest |statistic|; the universe is the intersection of the two lines' ranked lists (n = 16,020).
- **Modules (Figure 4).** Literature-defined gene lists fixed independently of the GSEA results: integrated stress response (ATF4/CHOP targets: DDIT3, ATF3, ATF4, TRIB3, CHAC1, PPP1R15A, ASNS, SESN2, DDIT4, GDF15), mitochondrial apoptosis (BH3-only / effectors: HRK, BBC3, PMAIP1, BMF, BCL2L11, BID, BAX, BAK1), anti-apoptotic survival genes (BCL2, BCL2L1, MCL1, BIRC5, XIAP; sign reversed). Module score = mean sign-aligned log2FC; the 95% CI is a t-interval on the between-gene SD (n − 1 df), which reflects heterogeneity among module genes. The SE-propagated interval (independent-genes assumption) is also recorded in `Table_module_scores.csv` for reference but is not used in the figures.
- **Figure 3D** shows a pre-selected panel of 13 Hallmark sets (stress, death, cell cycle, metabolism); all 50 sets are in `Table_GSEA_hallmark.csv`.
- **Figures 3A–C and S1–S4** (GO/KEGG over-representation) were produced in iPathwayGuide (Advaita) from the sequencing core's R DESeq2 results and are not generated by this repository.

## License
MIT (code). Result tables: CC BY 4.0.
