"""Publication comparison of all six G190E trajectories; no new simulation."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import mdtraj as md
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]
data=pd.read_csv(OUT.parent/'panel-disruption-audit/frame_metrics.csv')
rows=[]
fig,axs=plt.subplots(3,2,figsize=(6.5,7.1),sharex=True,sharey='row')
colors=['#0072B2','#D55E00','#CC79A7'];styles=['-','--',':']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
for col,state in enumerate(['apo','holo']):
    for rep in [1,2,3]:
        label=f'{state}/'+('g190e' if state=='apo' else 'G190E')+f'/rep_{rep:02d}'
        z=data[data.run==label].copy()
        if state=='apo':z['time_ns']=(z.frame_zero_based+1)*.5
        else:
            p=ROOT/f'results/md_runs/G190E/rep_{rep:02d}/G190E_rep{rep:02d}.json'
            meta=json.loads(p.read_text());assert meta['analysis_n_frames']==len(z)
            z['time_ns']=(z.frame_zero_based+1)*meta['analysis_dt_ps']/1000
        z['state']=state;z['replicate']=rep;rows.append(z)
        folder=ROOT/'results/md_runs'/('apo/g190e' if state=='apo' else 'G190E')/f'rep_{rep:02d}'
        topology=md.load_pdb(str(next(folder.glob('*_analysis_topology.pdb')))).topology
        protein_residues=sum(r.is_protein for r in topology.residues)
        # The panel screen averaged DSSP over all topology residues. Remove
        # the single nonprotein DOR residue from the denominator for this figure.
        z['protein_structured_fraction']=z.structured_fraction*topology.n_residues/protein_residues
        kw=dict(color=colors[rep-1],lw=1.3,ls=styles[rep-1])
        axs[0,col].plot(z.time_ns,z.interchain_retained,**kw)
        axs[1,col].plot(z.time_ns,z.p66_rg_A,color=colors[rep-1],lw=1.2,ls='-')
        axs[1,col].plot(z.time_ns,z.p51_rg_A,color=colors[rep-1],lw=1.2,ls='--')
        axs[2,col].plot(z.time_ns,z.protein_structured_fraction*100,**kw)
    axs[0,col].set_title('Unliganded (apo)' if state=='apo' else 'DOR-bound (holo)',fontsize=11)
    for row in range(3):
        a=axs[row,col];a.grid(alpha=.2,lw=.5);a.set_xlim(0,101)
        a.text(.02,.96,'ABCDEF'[row*2+col],transform=a.transAxes,va='top',fontweight='bold',fontsize=11)
        a.tick_params(labelsize=8)
        if col==0:a.axvspan(19.5,21.5,color='#D55E00',alpha=.10,lw=0)
    axs[2,col].set_xlabel('Simulation time (ns)',fontsize=9)
axs[0,0].set_ylabel('Reference interface\ncontacts retained',fontsize=9)
axs[1,0].set_ylabel('Subunit Cα radius\nof gyration (Å)',fontsize=9)
axs[2,0].set_ylabel('Helical or β-strand\nresidues (%)',fontsize=9)
axs[0,0].set_ylim(-.02,1.05);axs[1,0].set_ylim(20,80);axs[2,0].set_ylim(35,65)
rep_handles=[Line2D([],[],color=c,ls=s,label=f'Replicate {i+1}') for i,(c,s) in enumerate(zip(colors,styles))]
fig.legend(handles=rep_handles,loc='lower center',ncol=3,bbox_to_anchor=(.5,.035),frameon=False,fontsize=9)
fig.legend(handles=[Line2D([],[],color='black',ls='-',label='p66 (Rg panels)'),Line2D([],[],color='black',ls='--',label='p51 (Rg panels)')],loc='lower center',ncol=2,bbox_to_anchor=(.5,.005),frameon=False,fontsize=8)
fig.tight_layout(rect=(0,.085,1,1),h_pad=1,w_pad=.6)
fig.savefig(OUT/'G190E-six-replicate-event-metrics.png',dpi=400)
fig.savefig(OUT/'G190E-six-replicate-event-metrics.pdf')
pd.concat(rows).to_csv(OUT/'G190E-six-replicate-event-metrics.csv',index=False,lineterminator='\n')
print('Saved six-replicate comparison; holo replicate 3 ends at',rows[-1].time_ns.max(),'ns')
