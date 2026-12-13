"""Trace missing crystal segments into prepared covalent bonds; no simulation.

Residues are mapped by chain and observed-residue ordinal, with identity and
length checks. Original crystal author numbering is retained in the report.
"""
from pathlib import Path
import json
import xml.etree.ElementTree as ET
import numpy as np
from openmm import app, unit as u

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]
src=app.PDBxFile(str(ROOT/'data/structures/4NCG.cif'))
chains=[list(c.residues()) for c in list(src.topology.chains())[:2]]
sx=np.array(src.positions.value_in_unit(u.nanometer))
gaps=[]
for ci,rs in enumerate(chains):
    for j,(a,b) in enumerate(zip(rs[:-1],rs[1:])):
        if int(b.id)>int(a.id)+1:gaps.append((ci,j,a,b))
rows=[]
for rep in [1,2,3]:
    assets=ROOT/f'results/md_runs/apo/g190e/rep_{rep:02d}/assets'
    pdb=app.PDBFile(str(assets/f'g190e_apo_md_rep{rep:02d}_start.pdb'))
    px=np.array(pdb.positions.value_in_unit(u.nanometer))
    pc=[list(c.residues()) for c in list(pdb.topology.chains())[:2]]
    for a,b in zip(chains,pc):assert len(a)==len(b)
    tree=ET.parse(assets/f'g190e_apo_md_rep{rep:02d}_system.xml')
    bf=next(f for f in tree.getroot().find('Forces') if f.attrib['type']=='HarmonicBondForce')
    bonds={tuple(sorted((int(e.attrib['p1']),int(e.attrib['p2'])))):dict(e.attrib) for e in bf.find('Bonds')}
    for ci,j,a,b in gaps:
        aa,bb=pc[ci][j],pc[ci][j+1]
        assert aa.name==a.name and bb.name==b.name
        ca=next(z for z in a.atoms() if z.name=='C');nb=next(z for z in b.atoms() if z.name=='N')
        cc=next(z for z in aa.atoms() if z.name=='C');nn=next(z for z in bb.atoms() if z.name=='N')
        rows.append(dict(replicate=rep,chain=ci,source_before=f'{a.name}{a.id}',source_after=f'{b.name}{b.id}',
            missing_author_residue_ids=list(range(int(a.id)+1,int(b.id))),
            source_C_N_distance_A=float(np.linalg.norm(sx[ca.index]-sx[nb.index])*10),
            prepared_before=f'{aa.name}{aa.id}',prepared_after=f'{bb.name}{bb.id}',
            prepared_C_N_distance_A=float(np.linalg.norm(px[cc.index]-px[nn.index])*10),
            prepared_harmonic_bond=bonds.get(tuple(sorted((cc.index,nn.index))))))
assert len(rows)==12 and all(r['prepared_harmonic_bond'] for r in rows)
(OUT/'all_crystal_gap_bridges.json').write_text(json.dumps(rows,indent=2)+'\n')
print('Verified four crystal-gap bridges in each of the three prepared systems.')
