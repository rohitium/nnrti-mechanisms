"""Screen all local production and perturbed-pose RT trajectories, read-only.

Run in nnrti-prep with PYTHONNOUSERSITE=1. No source trajectories or PBC
sidecars are overwritten. Frame indices, not inferred times, are authoritative
for this screen. Timing/coverage metadata are reported separately.
"""
from pathlib import Path
import csv
import json
import itertools
import numpy as np
import mdtraj as md

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
MD = ROOT / 'results/md_runs'
POCKET = {100,101,103,106,107,108,179,181,188,189,190,227,229,234,318}

def write_csv(path, rows):
    if rows:
        with path.open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader(); w.writerows(rows)

def sustained(mask, n=3):
    mask=np.asarray(mask,dtype=int)
    starts=np.where(np.convolve(mask,np.ones(n,dtype=int),mode='valid')>=n)[0]
    return int(starts[0]) if len(starts) else -1

def timing(run, stem, n):
    state=run/(stem+'_md_state.csv')
    maxstep=0; reversals=0; duplicates=0; prev=-1
    if state.exists():
        with state.open() as f:
            next(f)
            for line in f:
                try: step=int(float(line.split(',')[0].strip('"')))
                except ValueError: continue
                maxstep=max(maxstep,step)
                if step<prev: reversals+=1
                if step==prev: duplicates+=1
                prev=step
    metadata={}
    for p in sorted(run.glob('*.json')):
        try: data=json.loads(p.read_text())
        except Exception: continue
        if 'analysis_dcd' in data: metadata=data; break
    dt=metadata.get('analysis_dt_ps')
    nmeta=metadata.get('analysis_n_frames')
    duration=n*float(dt)/1000 if dt and nmeta==n else ''
    restart=''
    p=run/(stem+'_md.state.json')
    if p.exists():
        try: restart=json.loads(p.read_text()).get('step','')
        except Exception: pass
    return dict(state_max_ns=maxstep*2e-6,state_step_reversals=reversals,
                state_duplicate_steps=duplicates,repaired_axis_end_ns=duration,
                restart_json_step=restart,metadata_frame_count=nmeta or '',
                metadata_dt_ps=dt or '',
                coverage_note=('repaired axis shorter than state log' if duration and duration<maxstep*2e-6*.98 else
                    'repaired metadata axis; inspect resumes before kinetic use' if duration else
                    'frame-to-time mapping not assigned; inspect reporting/resume schedule'))

def ca_map(top):
    return {(a.residue.chain.index,a.residue.resSeq):a.index for a in top.atoms if a.name=='CA'}

wtpath=MD/'apo/wt/rep_02/wt_rep02_analysis.dcd'
wt=md.load_frame(str(wtpath),0,top=str(wtpath.with_name('wt_rep02_analysis_topology.pdb')))
wtmap=ca_map(wt.top)
keys0=[k for k in wtmap if k[0]==0];keys1=[k for k in wtmap if k[0]==1]
keypairs=list(itertools.product(keys0,keys1))
wpairs=np.array([(wtmap[a],wtmap[b]) for a,b in keypairs])
mask=md.compute_distances(wt,wpairs,periodic=True)[0]<.8
common_keys=[p for p,keep in zip(keypairs,mask) if keep]

summaries=[];frames=[];inventory=[];errors=[]
paths=sorted(MD.glob('*/rep_*/*_analysis.dcd'))+sorted((MD/'apo').glob('*/rep_*/*_analysis.dcd'))
paths+=sorted((MD/'pose_ladder').glob('*/rep_*/*_analysis.dcd'))+sorted((MD/'pose_test').glob('*/rep_*/*_analysis.dcd'))
for path in paths:
    rel=path.relative_to(MD)
    state='apo' if rel.parts[0]=='apo' else ('pose' if rel.parts[0] in {'pose_ladder','pose_test'} else 'holo')
    genotype=rel.parts[1] if state in {'apo','pose'} else rel.parts[0]
    stem=path.name.removesuffix('_analysis.dcd')
    top=path.with_name(stem+'_analysis_topology.pdb')
    label=f'{state}/{genotype}/{path.parent.name}'
    if genotype=='dor_solvent':
        inventory.append(dict(run=label,status='excluded: ligand-only solvent control',source=str(path.relative_to(ROOT))))
        continue
    try:
        t=md.load(str(path),top=str(top)); n=t.n_frames
        chainca=[np.array([a.index for a in c.atoms if a.name=='CA']) for c in t.top.chains]
        chainca=[ix for ix in chainca if len(ix)>100]
        if len(chainca)!=2: raise ValueError(f'expected 2 RT chains; got CA counts {[len(i) for i in chainca]}')
        cmap=ca_map(t.top)
        bonds=np.array([(a.index,b.index) for a,b in t.top.bonds])
        rawbond=np.linalg.norm(t.xyz[:,bonds[:,0]]-t.xyz[:,bonds[:,1]],axis=2).max(axis=1)*10
        # Fresh reconstruction from each current raw source avoids stale sidecars.
        t.make_molecules_whole(inplace=True)
        pairs=np.array(list(itertools.product(chainca[0],chainca[1])))
        pairs=pairs[md.compute_distances(t[0],pairs,periodic=True)[0]<.8]
        if len(pairs)<20: raise ValueError(f'only {len(pairs)} initial interchain reference contacts')
        inter=np.mean(md.compute_distances(t,pairs,periodic=True)<1.2,axis=1)
        cp=np.array([(cmap[a],cmap[b]) for a,b in common_keys if a in cmap and b in cmap])
        common=np.mean(md.compute_distances(t,cp,periodic=True)<1.2,axis=1)
        rg=[md.compute_rg(t.atom_slice(ix))*10 for ix in chainca]
        pocket=np.array([a.index for a in t.top.chain(0).atoms if a.name=='CA' and a.residue.resSeq+3 in POCKET])
        prg=md.compute_rg(t.atom_slice(pocket))*10
        intra=[]
        for ix in chainca:
            ps=np.array([(i,j) for k,i in enumerate(ix) for j in ix[k+1:] if abs(t.top.atom(j).residue.index-t.top.atom(i).residue.index)>3])
            ps=ps[md.compute_distances(t[0],ps,periodic=True)[0]<.8]
            intra.append(np.mean(md.compute_distances(t,ps,periodic=True)<1.2,axis=1))
        ss=md.compute_dssp(t,simplified=True)
        structured=np.mean((ss=='H')|(ss=='E'),axis=1)
        baseline=slice(0,min(10,n))
        b_rg=[float(np.median(x[baseline])) for x in rg]
        b_ss=float(np.median(structured[baseline]))
        events={
            'interface_loss':sustained(inter<.5),
            'p66_expansion':sustained(rg[0]>1.5*b_rg[0]),
            'p51_expansion':sustained(rg[1]>1.5*b_rg[1]),
            'pocket_expansion':sustained(prg>10),
            'secondary_structure_loss':sustained(structured<.7*b_ss),
            'p66_contact_loss':sustained(intra[0]<.7),
            'p51_contact_loss':sustained(intra[1]<.7),
        }
        summary=dict(run=label,state=state,genotype=genotype.upper().replace('_','+'),replicate=int(path.parent.name.split('_')[-1]),
            frames=n,source=str(path.relative_to(ROOT)),topology=str(top.relative_to(ROOT)),
            n_atoms=t.n_atoms,p66_ca_count=len(chainca[0]),p51_ca_count=len(chainca[1]),
            reference_interchain_pairs=len(pairs),common_wt_pairs=len(cp),
            min_interchain_retained=float(inter.min()),final_interchain_retained=float(inter[-1]),
            initial_common_wt_retained=float(common[0]),min_common_wt_retained=float(common.min()),
            p66_rg_baseline_A=b_rg[0],p66_rg_max_A=float(rg[0].max()),p66_rg_final_A=float(rg[0][-1]),
            p51_rg_baseline_A=b_rg[1],p51_rg_max_A=float(rg[1].max()),p51_rg_final_A=float(rg[1][-1]),
            max_pocket_rg_A=float(prg.max()),min_p66_intrachain_retained=float(intra[0].min()),
            min_p51_intrachain_retained=float(intra[1].min()),structured_baseline=b_ss,
            min_structured_fraction=float(structured.min()),max_raw_bond_A=float(rawbond.max()),
            **{k+'_first_frame':v for k,v in events.items()},
            flagged=any(v>=0 for v in events.values()),**timing(path.parent,stem,n))
        summaries.append(summary)
        for i in range(n):
            frames.append(dict(run=label,frame_zero_based=i,interchain_retained=float(inter[i]),common_wt_retained=float(common[i]),
                p66_rg_A=float(rg[0][i]),p51_rg_A=float(rg[1][i]),pocket_rg_A=float(prg[i]),
                p66_intrachain_retained=float(intra[0][i]),p51_intrachain_retained=float(intra[1][i]),
                structured_fraction=float(structured[i]),max_raw_bond_A=float(rawbond[i])))
        inventory.append(dict(run=label,status='screened',source=str(path.relative_to(ROOT))))
        print(label,'frames',n,'min interface',round(float(inter.min()),3),'pocket Rg',round(float(prg.max()),2),'FLAG',summary['flagged'],flush=True)
    except Exception as e:
        errors.append(dict(run=label,error=repr(e)))
        inventory.append(dict(run=label,status='ERROR '+repr(e),source=str(path.relative_to(ROOT))))
        print('ERROR',label,repr(e),flush=True)
    # Incremental checkpoints allow inspection without repeating completed work.
    write_csv(OUT/'replicate_summary.csv',summaries)
    write_csv(OUT/'frame_metrics.csv',frames)
    write_csv(OUT/'inventory.csv',inventory)
    if errors: write_csv(OUT/'errors.csv',errors)
grouped=[]
for genotype in sorted({x['genotype'] for x in summaries if x['state']!='pose'}):
    z=[x for x in summaries if x['state']!='pose' and x['genotype']==genotype]
    grouped.append(dict(genotype=genotype,apo_runs=sum(x['state']=='apo' for x in z),
        holo_runs=sum(x['state']=='holo' for x in z),
        severe_disruption_runs=';'.join(x['run'] for x in z if x['flagged']),
        minimum_interface_retained_percent=100*min(x['min_interchain_retained'] for x in z),
        maximum_pocket_rg_A=max(x['max_pocket_rg_A'] for x in z)))
write_csv(OUT/'genotype_summary.csv',grouped)
print('DONE',len(summaries),'screened',len(errors),'errors',flush=True)
