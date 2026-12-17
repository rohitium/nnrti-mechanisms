"""Read-only audit of G190E apo replicate 2; outputs beside this script.

Run with PYTHONNOUSERSITE=1 in the nnrti-prep environment.
Time follows the submitted 200-frame, 0.5 ns sampling convention.
Contacts are C-alpha pairs <8 A at 15.5 ns, retained if <12 A.
Contact distances use minimum-image periodic distances; Rg uses the existing
whole-molecule PBC-corrected trajectory. No source data are modified.
"""
from pathlib import Path
import csv
import mdtraj as md
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[3]
RUN = ROOT / 'results/md_runs/apo/g190e/rep_02'
top = str(RUN / 'g190e_rep02_analysis_topology.pdb')
t = md.load(str(RUN / 'g190e_rep02_analysis_pbcfix.dcd'), top=top)
raw = md.load(str(RUN / 'g190e_rep02_analysis.dcd'), top=top)
assert t.xyz.shape == raw.xyz.shape == (200, 15761, 3)
ca = [np.array([a.index for a in c.atoms if a.name == 'CA']) for c in t.top.chains]
reference = 30
inter = np.array([(i, j) for i in ca[0] for j in ca[1]])
inter = inter[md.compute_distances(t[reference], inter, periodic=True)[0] < .8]
retained = np.mean(md.compute_distances(t, inter, periodic=True) < 1.2, axis=1)
rg = [md.compute_rg(t.atom_slice(ix)) * 10 for ix in ca]
bonds = np.array([(a.index, b.index) for a, b in t.top.bonds])
maxbond = np.linalg.norm(raw.xyz[:, bonds[:, 0]] - raw.xyz[:, bonds[:, 1]], axis=2).max(axis=1) * 10
ss = md.compute_dssp(t, simplified=True)
times = (np.arange(t.n_frames) + 1) * .5
with (OUT / 'metrics.csv').open('w') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['frame_zero_based','time_ns','p66_ca_rg_A','p51_ca_rg_A','retained_interchain_contact_fraction','max_raw_bond_A','helical_residues','beta_residues'])
    for i in range(t.n_frames):
        w.writerow([i,times[i],rg[0][i],rg[1][i],retained[i],maxbond[i],sum(ss[i]=='H'),sum(ss[i]=='E')])
fig, ax = plt.subplots(2,1,figsize=(8,6),sharex=True)
ax[0].plot(times,retained,label=f'Interchain contacts ({len(inter)} reference pairs)')
ax[0].set_ylabel('Fraction retained'); ax[0].legend()
for values,label in zip(rg,['p66','p51']): ax[1].plot(times,values,label=label)
ax[1].set_ylabel('Chain Cα Rg (Å)'); ax[1].set_xlabel('Time (ns)'); ax[1].legend()
for a in ax:
    a.axvspan(19.5,21.5,color='orange',alpha=.2)
    a.grid(alpha=.2)
fig.suptitle('G190E apo replicate 2: interface loss and chain expansion')
fig.tight_layout(); fig.savefig(OUT/'event_metrics.png',dpi=180); plt.close(fig)
# Identical alignment, view and limits for all snapshots; translations of
# whole chains by periodic box vectors do not alter the contact metric above.
aligned=t[:].superpose(t,reference,atom_indices=ca[0])
frames=[38,40,42,49]
fig=plt.figure(figsize=(12,3.4))
coords=np.concatenate([aligned.xyz[f,np.concatenate(ca)]*10 for f in frames])
center=(coords.min(0)+coords.max(0))/2; half=np.ptp(coords,axis=0).max()/2+5
for n,f in enumerate(frames):
    a=fig.add_subplot(1,4,n+1,projection='3d')
    for ix,color in zip(ca,['#1769aa','#e67e22']):
        xyz=aligned.xyz[f,ix]*10; a.plot(*xyz.T,color=color,lw=.7)
    a.set_title(f'{times[f]:g} ns'); a.set_box_aspect((1,1,1))
    a.set_xlim(center[0]-half,center[0]+half); a.set_ylim(center[1]-half,center[1]+half); a.set_zlim(center[2]-half,center[2]+half)
    a.view_init(20,40); a.set_axis_off()
fig.suptitle('Cα traces: p66 blue, p51 orange (same scale and alignment)')
fig.tight_layout(); fig.savefig(OUT/'event_snapshots.png',dpi=180)
print('Wrote',OUT)
