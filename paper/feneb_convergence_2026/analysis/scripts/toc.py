"""Original data graphic sized for a 3.25 by 1.75 inch TOC box."""
import numpy as np
from pathlib import Path
from v2style import plt, BLUE, ORANGE, AQUA
root=Path(__file__).resolve().parents[1]
a=np.genfromtxt(root/'analysis/cycle.csv',delimiter=',',names=True)
fig=plt.figure(figsize=(3.25,1.75))
ax=fig.add_axes([.06,.18,.88,.66])
ax.plot(a['q'],a['FENEB'],color=BLUE,lw=1.6,marker='o',ms=3)
ax.plot(a['q'],a['WHAM'],color=ORANGE,lw=1.5)
ax.plot(a['q'],a['prediction'],ls='',color=AQUA,mfc='white',marker='s',ms=3.4)
ax.set(xlim=(-1.14,1.14),ylim=(-.7,13.8),xticks=[],yticks=[])
ax.spines['left'].set_visible(False)
fig.text(.5,.91,'Changing the restraints in chloride exchange',ha='center',fontsize=8.4,weight='bold')
ax.text(-1.12,12.2,'Distance bias',color=ORANGE,fontsize=8)
ax.text(-1.12,10.3,'□  Prediction',color=AQUA,fontsize=8)
ax.text(.42,9.5,'Cartesian',color=BLUE,fontsize=8)
ax.text(.42,7.8,'FENEB',color=BLUE,fontsize=8)
ax.annotate('',xy=(0,11.15),xytext=(0,8.97),arrowprops=dict(arrowstyle='<->',lw=.7,color='0.2',shrinkA=0,shrinkB=0,mutation_scale=6))
fig.text(.5,.06,'Cl–C distance difference',ha='center',fontsize=8)
for suffix in ['png','pdf']:fig.savefig(root/'figures'/('TOC.'+suffix),dpi=600)
