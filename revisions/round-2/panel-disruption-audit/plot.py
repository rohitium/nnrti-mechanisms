"""Plot completed screen outputs; run in nnrti-prep."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

OUT=Path(__file__).resolve().parent
s=pd.read_csv(OUT/'replicate_summary.csv')
p=s[s.state.isin(['apo','holo'])].copy()
genes=sorted(p.genotype.unique(),key=lambda x:(x!='WT',x))
fig,axs=plt.subplots(1,2,figsize=(11,8),sharey=True)
for state,marker,color,offset in [('apo','o','#d97706',-.12),('holo','s','#1769aa',.12)]:
    z=p[p.state==state]
    yy=np.array([genes.index(x) for x in z.genotype])+offset+(z.replicate.to_numpy()-2)*.035
    axs[0].scatter(z.min_interchain_retained*100,yy,s=30,alpha=.75,label=state,marker=marker,color=color)
    axs[1].scatter(z.max_pocket_rg_A,yy,s=30,alpha=.75,label=state,marker=marker,color=color)
axs[0].set_yticks(range(len(genes)),genes);axs[0].invert_yaxis()
axs[0].set_xlabel('Minimum reference interface contacts retained (%)')
axs[0].set_xlim(-3,103);axs[0].axvline(50,color='gray',ls='--',lw=1)
axs[1].set_xlabel('Maximum pocket Cα Rg (Å)')
axs[1].axvline(10,color='gray',ls='--',lw=1)
for a in axs: a.grid(axis='x',alpha=.2)
axs[0].legend(loc='lower left')
fig.suptitle('All 120 production replicates: interface integrity and pocket expansion\nEach point is one replicate; all available frames screened')
fig.tight_layout();fig.savefig(OUT/'panel_screen.png',dpi=180)
print('Wrote',OUT/'panel_screen.png')
