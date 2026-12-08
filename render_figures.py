"""Regenerate Figures 1 and 2 from the released figure-level data."""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

data = json.loads(Path(__file__).with_name("figure_data.json").read_text())
out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures")
out.mkdir(exist_ok=True, parents=True)
rows = data["variants"]
short = ["rs10826861", "rs903276", "rs947091"]
keys = short + ["rs7554551", "rs939666"]
threshold = data["dxa_threshold"]

plt.rcParams.update({"font.size":9,"svg.fonttype":"none","pdf.fonttype":42,
                     "axes.spines.top":False,"axes.spines.right":False})
green,gray,blue="#00796a","#b3bfc7","#354d69"
fig,ax=plt.subplots(figsize=(8.2,3.5),layout="constrained")
pos=np.array([rows[k]["pos37"]/1e6 for k in short])
tracks=[("European heel eBMD credible sets",[rows[k]["ukb"] for k in short],blue),
        ("Japanese osteoporosis credible set",[rows[k]["bbj"] for k in short],blue),
        ("Human osteoblast ATAC peak",[rows[k]["atac"] for k in short],green),
        ("ZEB1 promoter contact, 4 fragments",[bool(rows[k]["contacts"]["4frag"]) for k in short],green)]
for i,(name,values,color) in enumerate(tracks[::-1]):
    ax.axhline(i,color="#ecf0f3",lw=.8)
    for x,k,value in zip(pos,short,values):
        ax.scatter(x,i,s=47,facecolor=color if value else "white",edgecolor=color if value else gray,zorder=3)
for x,k in zip(pos,short):
    ax.axvline(x,color="#dbe3e8",lw=.8,ls="--")
    side={"rs903276":"right","rs947091":"left"}.get(k,"center")
    ax.annotate(k,(x,3.43), xytext=((-3 if side=="right" else 3),0),textcoords="offset points",ha=side,fontsize=9)
for k in short:
    q=rows[k]["contacts"]["4frag"]
    if q: ax.plot(np.array(q[0][:2])/1e6,[-.48,-.48],lw=5,c=green,solid_capstyle="butt")
ax.text(31.039,-.74,"Bars: contact anchors at variant sites",fontsize=8,c=green)
ax.set(xlim=(31.039,31.057),ylim=(-.92,3.68),xlabel="Chromosome 10 position (Mb, GRCh37)",
       yticks=range(4),yticklabels=[t[0] for t in tracks[::-1]])
ax.tick_params(axis="y",length=0)
ax.spines["left"].set_visible(False)

def save(f,n):
    for fmt in ("png","svg","tif"):
        f.savefig(out/f"Figure_{n}.{fmt}",dpi=420,facecolor="white",
                  **({"pil_kwargs":{"compression":"tiff_lzw"}} if fmt=="tif" else {}))
save(fig,1)

fig,(a,b)=plt.subplots(1,2,figsize=(8.6,3.5),gridspec_kw={"width_ratios":[1.2,1]},layout="constrained")
a.set_xlim(0,1);a.set_ylim(-.35,3.15); a.axis("off")
a.set_title("A  Discovery-to-replication counts",loc="left",fontweight="bold")
for y,lab,ls,rs in ( (y, *row) for y, row in zip((2.2, 1.25, .3), data["counts"], strict=True) ):
    a.text(.02,y,lab,va="center");a.text(.71,y,f"{ls:,}",ha="center",va="center",color=blue,fontsize=12,fontweight="bold")
    a.text(.93,y,str(rs),ha="center",va="center",color=green,fontsize=12,fontweight="bold")
    a.axhline(y-.4,color="#e8edf0",lw=.8)
a.text(.71,2.91,"All leads",ha="center",va="center",color=blue,fontsize=8)
a.text(.93,2.91,"ATAC + contact",ha="center",va="center",color=green,fontsize=8)
b.set_title("B  Independent GEFOS-II results",loc="left",fontweight="bold")
for i,k in enumerate(keys[3:]):
    for j,(mkr,c) in enumerate((("o",blue),("s",green))):
        b.scatter(-math.log10(rows[k]["gef_p"][j]),i+[-.09,.09][j],marker=mkr,c=c,s=38,label=("Femoral neck","Lumbar spine")[j] if i==0 else None)
b.axvline(-math.log10(threshold),c=gray,ls="--",lw=1)
b.set(yticks=[0,1],yticklabels=["rs7554551\nWLS","rs939666\nEPDR1/SFRP4"],ylim=(1.55,-.52),xlim=(3.8,16.1),xlabel="Association strength (−log₁₀ P)")
b.legend(loc="upper right",frameon=False,fontsize=8)
save(fig,2)
