"""Plot corrected FASTA metrics on the UMAP coordinates distributed with S1."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, SymLogNorm
import csv
import numpy as np


def draw(data, target):
    # Public fallback uses the same final dimensions and type sizes as the lab style.
    try:
        import figstyle
    except ImportError:
        figstyle = None
    if figstyle is None:
        plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Helvetica","Arial","Liberation Sans"],
                             "font.size":7,"pdf.fonttype":42,"axes.linewidth":.75})
        fig, axes = plt.subplots(2,2,figsize=(184/25.4,145/25.4))
    else:
        fig, axes = figstyle.figure("double",journal="sciadv",height_mm=145,nrows=2,ncols=2)
    fig.set_layout_engine("none")
    fig.subplots_adjust(left=.045,right=.955,top=.93,bottom=.12,wspace=.16,hspace=.42)
    panels = [("scaffold_N50","Retained scaffold N50","Mb",1e-6,True),
              ("number_of_gaps","Continuous gaps","Gaps",1,True),
              ("GC_content","GC content","% of all bases",100,False),
              ("fraction_Ns","Ambiguous bases (N)","% of all bases",100,False)]
    for i,(ax,(field,title,unit,factor,logarithmic)) in enumerate(zip(axes.flat,panels)):
        val = data[field]*factor
        norm = SymLogNorm(linthresh=1,vmin=0,vmax=val.max(),base=10) if logarithmic else Normalize(0,val.max())
        points = ax.scatter(data["UMAP1"],data["UMAP2"],c=val,cmap="viridis",norm=norm,s=1.8,
                            linewidths=0,rasterized=True)
        ax.set(aspect="equal")
        ax.set_axis_off()
        ax.text(0,1.06,chr(65+i),transform=ax.transAxes,size=9,weight="bold")
        ax.text(.075,1.06,title,transform=ax.transAxes,size=7,weight="bold")
        bar = fig.colorbar(points,ax=ax,orientation="horizontal",fraction=.065,pad=.06,aspect=36)
        bar.set_label(unit,size=7)
        bar.ax.tick_params(labelsize=7,width=1,length=2)
        bar.outline.set_linewidth(1)
        if logarithmic:
            ticks = [v for v in [0,1,10,100,1000,10000,100000,1000000] if v <= val.max()]
            labels = [f"{v//1000000}M" if v >= 1000000 else f"{v//1000}k" if v >= 1000 else str(v) for v in ticks]
            bar.set_ticks(ticks,labels=labels)
    if figstyle:
        figstyle.save(fig,str(target))
    else:
        fig.savefig(target,dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("metrics",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    with a.metrics.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    fields = ["UMAP1","UMAP2","scaffold_N50","number_of_gaps","GC_content","fraction_Ns"]
    draw({col:np.array([float(row[col]) for row in rows]) for col in fields},a.output)
