from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
plt.rcParams.update({"font.family":"Arial","font.size":8,"axes.labelsize":8,"axes.titlesize":9,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7,"axes.linewidth":.8,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none","figure.facecolor":"white","axes.facecolor":"white","savefig.facecolor":"white"})
sns.set_style("ticks",{"axes.linewidth":.8})
C={"blue":"#2F5597","teal":"#2A9D8F","orange":"#E76F51","gold":"#E9C46A","purple":"#7E6B9B","sky":"#6EA8D7","red":"#C44E52","green":"#4C956C","grey":"#A9B2B8","dark":"#263238","light":"#EEF3F5"}
CELL={"Malignant cell":"#4C78A8","HPC-like":"#72B7B2","T cell":"#E45756","B cell":"#F2CF5B","TAM":"#B279A2","CAF":"#009E73","TEC":"#D55E00"}
def panel(ax,label,title=None):
    ax.text(-.16,1.08,label,transform=ax.transAxes,fontsize=12,fontweight="bold",va="top")
    if title: ax.set_title(title,loc="left",fontweight="bold",pad=8)
    sns.despine(ax=ax)
def save(fig,path,tight=True):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True); bbox="tight" if tight else None
    for ext in ["pdf","svg"]: fig.savefig(path.with_suffix("."+ext),bbox_inches=bbox)
    fig.savefig(path.with_suffix(".png"),dpi=400,bbox_inches=bbox)
    fig.savefig(path.with_suffix(".tiff"),dpi=600,bbox_inches=bbox,pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)
