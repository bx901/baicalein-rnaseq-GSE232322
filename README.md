# Baicalein RNA-seq in luminal breast cancer cells (GSE232322) — analysis code

Code and intermediate results for:
Alshuhani FZ, Xhabija B. *Baicalein induces a shared CYP1A1 response and a cell line-dependent stress- and apoptosis-associated transcriptional program in luminal breast cancer cells.* Biochemistry and Biophysics Reports (under revision, BBREP-D-26-01806).

## Data
Raw reads and RSEM expected counts: NCBI GEO **GSE232322** (T47D and MCF7, vehicle vs 100 µM baicalein, 24 h, n = 3). Place the two raw-count matrices from GEO as `data/T47D_raw.txt` and `data/MCF7_raw.txt` and the Ensembl annotation as `data/T47D_annot.txt`.

## Scripts (run in order)
| Script | What it does | Outputs |
|---|---|---|
| `01_deseq2_and_factorial.py` | per-line DESeq2 (pyDESeq2), factorial model ~ cell line + treatment + cell line:treatment, VST | `results/*_Baicalein_vs_Control.csv`, `results/interaction_line_x_treatment.csv` (Supplementary Table S1) |
| `02_qc_figures.py` | PCA, sample distances, replicate heatmap, interaction scatter | Supplementary Figures S7, S8, S9 |
| `03_enrichment.py` | pre-ranked GSEA vs MSigDB Hallmark v2022.1.Hs (gseapy 1.3.2, 1000 permutations, seed 0), leading edge, directionality, a priori modules with 95% CI | Figures 3D, 4A–D, S5; `results/Table_*.csv` (Supplementary Table S2) |
| `04_validate.py` | ten consistency checks against raw counts and the sequencing core's original DESeq2 results | console report |
| `05_figS10_dose_response.py` | Supplementary Figure S10 (viability / Annexin V / caspase-3/7 bar charts) | Figure S10 |

## Gene sets
`gene_sets/hallmark_v2022.1.Hs.json` — the 50 MSigDB Hallmark sets (h.all.v2022.1.Hs.symbols.gmt), exported from GSEA 4.3.2.

## Environment
Python 3.13; pydeseq2, gseapy 1.3.2, pandas, numpy, scipy, matplotlib, openpyxl.
`pip install pydeseq2 gseapy pandas numpy scipy matplotlib openpyxl`

## Module definitions (defined before analysis)
- Integrated stress response (ATF4/CHOP targets): DDIT3, ATF3, ATF4, TRIB3, CHAC1, PPP1R15A, ASNS, SESN2, DDIT4, GDF15
- Mitochondrial apoptosis (BH3-only / effectors): HRK, BBC3, PMAIP1, BMF, BCL2L11, BID, BAX, BAK1
- Anti-apoptotic survival genes (sign reversed): BCL2, BCL2L1, MCL1, BIRC5, XIAP

## License
MIT (code). Results tables are released under CC-BY 4.0.
