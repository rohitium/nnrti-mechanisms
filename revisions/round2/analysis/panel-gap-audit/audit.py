"""Read-only explicit-force audit of four crystal-gap connections in all systems.

Run in nnrti-prep with PYTHONNOUSERSITE=1. Align observed protein sequences to
the local original 4NCG source, map gap endpoints to prepared atom indices,
and check actual HarmonicBondForce XML entries, rather than inferred PDB bonds.
"""
from pathlib import Path
from collections import Counter
import csv, hashlib, json
import xml.etree.ElementTree as ET
import numpy as np
from Bio.Align import PairwiseAligner
from openmm import app, unit as u

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
MD=ROOT/'results/md_runs'
AA={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H',
    'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def sha(path):
    with path.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()

def write(name,rows):
    if not rows:return
    with (OUT/name).open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)

def protein_pdb(path):
    """Read first two protein chains, preserving global atom order for XML indices."""
    chains=[];chain_ids=[];atom_index=0
    with path.open() as h:
        for line in h:
            if not line.startswith(('ATOM  ','HETATM')):continue
            chain=line[21:22]
            if chain not in chain_ids:
                if len(chain_ids)==2:break
                chain_ids.append(chain);chains.append([])
            ci=chain_ids.index(chain)
            rid=(line[22:26].strip(),line[26:27])
            if not chains[ci] or chains[ci][-1]['id']!=rid:
                chains[ci].append(dict(id=rid,name=line[17:20].strip(),atoms={}))
            name=line[12:16].strip()
            assert name not in chains[ci][-1]['atoms'], 'alternate/duplicate atom requires explicit handling'
            chains[ci][-1]['atoms'][name]=(atom_index,np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])]))
            atom_index+=1
    assert len(chains)==2 and all(sum('CA' in r['atoms'] for r in c)>300 for c in chains)
    return chains,atom_index

aligner=PairwiseAligner();aligner.mode='global';aligner.match_score=2;aligner.mismatch_score=-1
aligner.open_gap_score=-8;aligner.extend_gap_score=-.5
source=app.PDBxFile(str(ROOT/'data/structures/4NCG.cif'))
srcchains=[list(c.residues()) for c in list(source.topology.chains())[:2]]
srcxyz=np.array(source.positions.value_in_unit(u.angstrom))
srcseq=[''.join(AA[r.name] for r in chain) for chain in srcchains]
gaps=[]
for ci,chain in enumerate(srcchains):
    for j,(a,b) in enumerate(zip(chain[:-1],chain[1:])):
        if int(b.id)>int(a.id)+1:
            ca=next(x for x in a.atoms() if x.name=='C');nb=next(x for x in b.atoms() if x.name=='N')
            gaps.append(dict(chain=ci,before_ordinal=j,after_ordinal=j+1,before=f'{a.name}{a.id}',after=f'{b.name}{b.id}',
                missing_first=int(a.id)+1,missing_last=int(b.id)-1,source_distance_A=float(np.linalg.norm(srcxyz[ca.index]-srcxyz[nb.index]))))
assert len(gaps)==4

def map_chain(reference,prepared):
    seq=''.join(AA[r['name']] for r in prepared)
    alignment=aligner.align(reference,seq)[0]
    mapping={}
    for (a,b),(c,d) in zip(*alignment.aligned):
        assert b-a==d-c
        mapping.update(zip(range(int(a),int(b)),range(int(c),int(d))))
    mismatches=sum(reference[i]!=seq[j] for i,j in mapping.items())
    return mapping,dict(source_residues=len(reference),prepared_residues=len(seq),mapped_residues=len(mapping),
        sequence_mismatches=mismatches,unmapped_source_residues=len(reference)-len(mapping),
        inserted_prepared_residues=len(seq)-len(mapping))

def explicit_bonds(path,wanted):
    """Stream XML until all target terms are found, or to EOF if any is absent."""
    found={};current_force=None;particle_count=0
    with path.open('rb') as h:
        for event,e in ET.iterparse(h,events=('start','end')):
            if event=='start' and e.tag=='Force':current_force=dict(e.attrib)
            if event!='end':continue
            if e.tag=='Particle' and 'mass' in e.attrib:particle_count+=1
            if e.tag=='Bond' and current_force and current_force.get('type')=='HarmonicBondForce':
                pair=tuple(sorted((int(e.attrib['p1']),int(e.attrib['p2']))))
                if pair in wanted:found[pair]=dict(e.attrib)
            if e.tag=='Force':
                current_force=None
                if set(found)==wanted:break
            e.clear()
    return found,particle_count

allrows=[];runs=[];inventory=[];provenance=[];errors=[]
paths=sorted(MD.glob('*/rep_*/assets/*_system.xml'))+sorted((MD/'apo').glob('*/rep_*/assets/*_system.xml'))
for xml in paths:
    rel=xml.relative_to(MD);state='apo' if rel.parts[0]=='apo' else 'holo'
    g=rel.parts[1] if state=='apo' else rel.parts[0]
    if g=='dor_solvent':continue
    rep=int(xml.parent.parent.name.split('_')[-1]);run=f'{state}/{g}/{xml.parent.parent.name}'
    pdb=xml.with_name(xml.name.replace('_system.xml','_start.pdb'))
    try:
        prepared,nprotein=protein_pdb(pdb)
        mapped=[map_chain(srcseq[i],prepared[i]) for i in [0,1]]
        pending=[]
        for gap in gaps:
            ci=gap['chain'];mapping,stats=mapped[ci]
            a=mapping[gap['before_ordinal']];b=mapping[gap['after_ordinal']]
            ra,rb=prepared[ci][a],prepared[ci][b]
            ia,xa=ra['atoms']['C'];ib,xb=rb['atoms']['N']
            pending.append((gap,tuple(sorted((ia,ib))),ra,rb,b-a-1,float(np.linalg.norm(xa-xb))))
        found,nparticles=explicit_bonds(xml,{p[1] for p in pending})
        bridges=0
        for gap,pair,ra,rb,between,distance in pending:
            bond=found.get(pair);bridges+=bond is not None
            allrows.append(dict(run=run,state=state,genotype=g.upper().replace('_','+'),replicate=rep,
                subunit='p66' if gap['chain']==0 else 'p51',source_before=gap['before'],source_after=gap['after'],
                missing_source_first=gap['missing_first'],missing_source_last=gap['missing_last'],
                source_C_N_distance_A=gap['source_distance_A'],prepared_before=ra['name']+ra['id'][0],
                prepared_after=rb['name']+rb['id'][0],prepared_residues_between_endpoints=between,
                prepared_C_atom_index=pair[0],prepared_N_atom_index=pair[1],
                prepared_C_N_distance_A=distance,explicit_harmonic_bond=bond is not None,
                equilibrium_bond_nm=bond['d'] if bond else '',force_constant_kJ_mol_nm2=bond['k'] if bond else ''))
        row=dict(run=run,state=state,genotype=g.upper().replace('_','+'),replicate=rep,
            explicit_gap_bridges=bridges,expected_gaps=4,protein_atoms=nprotein,system_particles=nparticles,
            **{f'{sub}_{k}':v for sub,(_,stats) in zip(['p66','p51'],mapped) for k,v in stats.items()},
            prepared_pdb=str(pdb.relative_to(ROOT)),prepared_xml=str(xml.relative_to(ROOT)))
        runs.append(row)
        for p in [pdb,xml]:provenance.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
        inventory.append(dict(run=run,status='checked',prepared_xml=str(xml.relative_to(ROOT))))
        print(run,'gap bridges',bridges,'of 4','sequence mismatches',[stats['sequence_mismatches'] for _,stats in mapped],flush=True)
    except Exception as e:
        errors.append(dict(run=run,error=repr(e)))
        inventory.append(dict(run=run,status='ERROR '+repr(e),prepared_xml=str(xml.relative_to(ROOT))))
        print('ERROR',run,repr(e),flush=True)
    write('gap_connections.csv',allrows);write('system_summary.csv',runs);write('inventory.csv',inventory)

groups=[]
for g in sorted({r['genotype'] for r in runs}):
    z=[r for r in runs if r['genotype']==g]
    groups.append(dict(genotype=g,apo_checked=sum(r['state']=='apo' for r in z),
        apo_all_four_bridges=sum(r['state']=='apo' and r['explicit_gap_bridges']==4 for r in z),
        holo_checked=sum(r['state']=='holo' for r in z),
        holo_all_four_bridges=sum(r['state']=='holo' and r['explicit_gap_bridges']==4 for r in z)))
write('genotype_summary.csv',groups)
provenance.append(dict(path='data/structures/4NCG.cif',bytes=(ROOT/'data/structures/4NCG.cif').stat().st_size,sha256=sha(ROOT/'data/structures/4NCG.cif')))
(OUT/'source_hashes.json').write_text(json.dumps(provenance,indent=2)+'\n')
(OUT/'errors.json').write_text(json.dumps(errors,indent=2)+'\n')
print('DONE',len(runs),'systems;',len(allrows),'gap checks;',len(errors),'errors',flush=True)
