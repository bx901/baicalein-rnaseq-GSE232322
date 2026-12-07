# Supplementary Figure S10 — dose-response rationale for 100 µM / 24 h.
# VALUES BELOW ARE READ FROM THE 2023 BAR CHARTS (Fig 1G, 5C, 6C) — replace with exact GraphPad means / SD before submission.
import numpy as np, os, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
S = os.path.dirname(os.path.abspath(__file__)); O = f"{S}/out"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.spines.top":False,"axes.spines.right":False})

doses6 = ["0","50","100","200","400","800"]; doses4 = ["0","50","100","200"]
# mean, sd
viab = {"T47D":([87,90,89,80,83,54],[3,1,1,2,1,4]), "MCF7":([92,89,88,78,74,44],[4,2,3,3,4,7])}
viab_sig = {"T47D":{5:"****"}, "MCF7":{3:"**",4:"****",5:"****"}}
early = {"T47D":([1.5,1.8,4.5,6.2],[0.3,0.3,0.4,0.5]), "MCF7":([3.2,5.2,6.4,16.7],[0.6,0.7,0.8,1.1])}
early_sig = {"T47D":{2:"*",3:"****"}, "MCF7":{2:"**",3:"****"}}
casp = {"T47D":([0.8,2.4,6.1,5.9],[0.2,0.2,0.7,0.3]), "MCF7":([0.9,2.3,2.8,6.6],[0.5,0.4,1.1,0.9])}
casp_sig = {"T47D":{2:"***",3:"***"}, "MCF7":{3:"***"}}

greys = ["#000000","#c8c8c8","#8c8c8c","#ededed","#5a5a5a","#ababab"]

def panel(ax, data, sig, doses, ylabel, title, ymax):
    n = len(doses); width = 0.8/n; xs = {"T47D":0, "MCF7":1.2}
    for ln, x0 in xs.items():
        m, sd = data[ln]
        for i in range(n):
            x = x0 + (i - (n-1)/2)*width
            ax.bar(x, m[i], width*0.92, yerr=sd[i], color=greys[i], edgecolor="black", lw=0.5, capsize=2, error_kw=dict(lw=0.6),
                   hatch="////" if i==2 else None)
            if i in sig[ln]:
                ax.text(x, m[i]+sd[i]+ymax*0.015, sig[ln][i], ha="center", va="bottom", fontsize=5.5, rotation=90 if n==6 else 0)
    ax.set_xticks(list(xs.values())); ax.set_xticklabels(list(xs.keys()))
    ax.set_ylabel(ylabel); ax.set_title(title, fontsize=8, loc="left"); ax.set_ylim(0, ymax)
    ax.tick_params(axis="x", length=0)

fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(wspace=0.45))
panel(axes[0], viab, viab_sig, doses6, "Live cells (%)", "A  Viability (Count & Viability)", 115)
panel(axes[1], early, early_sig, doses4, "Annexin V+ / 7-AAD− cells (%)", "B  Early apoptosis", 21)
panel(axes[2], casp, casp_sig, doses4, "Caspase-3/7+ / 7-AAD− cells (%)", "C  Caspase-3/7 activation", 9)
from matplotlib.patches import Patch
h = [Patch(facecolor=greys[i], edgecolor="black", lw=0.5, label=(f"{d} µM" if d!="0" else "vehicle (DMSO)") + (" (RNA-seq condition)" if d=="100" else ""), hatch="////" if d=="100" else None) for i,d in enumerate(doses6)]
fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(0.5, -0.12))
fig.text(0.5, -0.18, "Baicalein, 24 h. Hatched bars: the 100 µM condition used for RNA sequencing. Mean ± SD, n = 3 independent experiments; *p<0.05, **p<0.01, ***p<0.001, ****p<0.0001 vs vehicle.",
         ha="center", fontsize=6.5, color="#333")
fig.savefig(f"{O}/FigS10_dose_rationale.png", dpi=300, bbox_inches="tight"); fig.savefig(f"{O}/FigS10_dose_rationale.pdf", bbox_inches="tight")
print("ok")
