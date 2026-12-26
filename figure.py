import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import json
from pathlib import Path
import numpy as np
import mpmath as mp
mp.mp.dps=55
w=json.loads(Path("eleven.json").read_text())["weights"]
def contrast(t):
    x=mp.mpf(t)
    c=[v/mp.expm1(j*x) for j,v in enumerate(w,6)]
    return float(mp.fsum(c)/mp.fsum(map(abs,c)))
ink,green,orange="#16304A","#00685E","#AC5116"
fig=plt.figure(figsize=(9.5,3.4),facecolor="#F2F7F8")
fig.text(.05,.884,"Eleven equal intensities from two five-temperature sources",size=14,color=ink,weight="bold")
fig.text(.05,.797,"Difference divided by the sum of intensities, shown on an inverse hyperbolic sine scale.",size=10.7,color=ink)
ax=fig.add_axes([.112,.178,.851,.544],facecolor="none")
x=np.linspace(.436,1.055,2601)
y=np.array([contrast(t) for t in x])
p=np.where(y[:-1]*y[1:]<0)[0]
from scipy.optimize import brentq
roots=np.array([brentq(contrast,x[j],x[j+1]) for j in p])
if len(roots)!=11:raise ArithmeticError(roots)
ax.plot(x,np.arcsinh(y*1e16),lw=1.8,color=green)
ax.axhline(0,lw=.9,color=ink)
ax.scatter(roots,np.zeros_like(roots),marker="o",s=23,facecolor="white",edgecolor=orange,lw=1.5,zorder=4)
ax.text(.772,3.2,"Each circle marks one coincidence.",fontsize=9.6,color=orange)
ax.set_xlim(x[0],x[-1]);ax.set_ylim(-22,22)
ticks=np.array([-1e-8,-1e-12,-1e-15,0,1e-15,1e-12,1e-8])
ax.set_yticks(np.arcsinh(ticks*1e16),[r"$-10^{-8}$",r"$-10^{-12}$",r"$-10^{-15}$","0",r"$10^{-15}$",r"$10^{-12}$",r"$10^{-8}$"])
ax.spines[:].set_visible(False);ax.tick_params(colors=ink,length=0,labelsize=9)
ax.grid(axis="y",color="#CCD8DE",linewidth=.63);ax.set_axisbelow(True)
ax.set_xlabel("Dimensionless frequency  x",size=10,color=ink)
fig.savefig("spectra.png",dpi=200)
