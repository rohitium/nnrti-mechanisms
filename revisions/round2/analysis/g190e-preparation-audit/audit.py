"""Read-only comparison of the three current G190E apo prepared assets.

Run with PYTHONNOUSERSITE=1 in nnrti-prep. Outputs stay beside this script.
Exact parameter comparisons use canonical XML attributes, not file hashes
alone; solvent systems may legitimately differ in size and ion placement.
"""
from pathlib import Path
from collections import Counter
import csv, hashlib, json, itertools
import xml.etree.ElementTree as ET
import numpy as np
import mdtraj as md
from scipy.spatial import cKDTree

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
BASE=ROOT/'results/md_runs/apo/g190e'
POCKET={100,101,103,106,107,108,179,181,188,189,190,227,229,234,318}

def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def dump(name,value):
    (OUT/name).write_text(json.dumps(value,indent=2)+'\n')

def csvout(name,rows):
    with (OUT/name).open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)

signatures={}; protein=[];summaries=[];geometry=[];charges=[];hashes=[]
for rep in [1,2,3]:
    print('Reading replicate',rep,flush=True)
    run=BASE/f'rep_{rep:02d}';pdb=run/'assets'/f'g190e_apo_md_rep{rep:02d}_start.pdb'
    xml=run/'assets'/f'g190e_apo_md_rep{rep:02d}_system.xml'
    for p in [pdb,xml]:
        hashes.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    t=md.load_pdb(str(pdb));top=t.top
    protix=np.array([a.index for c in list(top.chains)[:2] for a in c.atoms])
    n=len(protix)
    assert np.array_equal(protix,np.arange(n)) and n==15761
    pt=t.atom_slice(protix);protein.append(pt)
    atomlabels=[(a.residue.chain.index,a.residue.resSeq,a.residue.name,a.name,a.element.symbol) for a in pt.top.atoms]
    pbonds=sorted(tuple(sorted((a.index,b.index))) for a,b in pt.top.bonds)
    tree=ET.parse(xml);root=tree.getroot()
    masses=[p.attrib for p in root.find('Particles')]
    constraints=list(root.find('Constraints'))
    box=np.array([[float(v.attrib[k]) for k in ['x','y','z']] for v in root.find('PeriodicBoxVectors')])
    sig={'atom_labels':atomlabels,'topology_bonds':pbonds,'protein_masses':masses[:n]}
    sig['protein_constraints']=[e.attrib for e in constraints if all(int(e.attrib[k])<n for k in ['p1','p2'])]
    fsummary=[];exceptions=set();q=None;nbattrs={};counts={}
    for force in root.find('Forces'):
        typ=force.attrib['type'];fsummary.append(dict(force.attrib))
        sig[typ+'_settings']=dict(force.attrib)
        for group in force:
            entries=list(group)
            counts[typ+'/'+group.tag]=len(entries)
            if typ=='NonbondedForce' and group.tag=='Particles':
                sig['protein_nonbonded']=[e.attrib for e in entries[:n]]
                q=np.array([float(e.attrib['q']) for e in entries])
                nbattrs=dict(force.attrib)
            elif entries:
                selected=[]
                for e in entries:
                    ids=[int(v) for k,v in e.attrib.items() if k in {'p1','p2','p3','p4'}]
                    if ids and all(i<n for i in ids): selected.append(e.attrib)
                    if typ=='NonbondedForce' and group.tag=='Exceptions':
                        exceptions.add(tuple(sorted((int(e.attrib['p1']),int(e.attrib['p2'])))))
                sig[typ+'/'+group.tag]=selected
    assert q is not None
    signatures[rep]=sig
    protein_charges=[]
    for res in pt.top.residues:
        ri=[a.index for a in res.atoms]; net=float(q[ri].sum())
        charges.append(dict(replicate=rep,chain=res.chain.index,topology_residue=res.resSeq,
            canonical_p66_residue=res.resSeq+3 if res.chain.index==0 else '',name=res.name,charge_e=net,
            hydrogen_names=' '.join(a.name for a in res.atoms if a.element.symbol=='H')))
        protein_charges.append(net)
    res190=[r for r in pt.top.chain(0).residues if r.resSeq==187][0]
    ri=[a.index for a in res190.atoms]
    waters=[r for r in top.residues if r.name in {'HOH','WAT'}]
    ions=[a for a in top.atoms if a.element.symbol in {'Na','Cl','K'}]
    summary=dict(replicate=rep,total_atoms=t.n_atoms,protein_atoms=n,protein_residues=pt.n_residues,
        water_molecules=len(waters),ions=dict(Counter(a.element.symbol for a in ions)),
        other_residue_names=dict(Counter(r.name for r in top.residues if r.index>=pt.n_residues and r.name not in {'HOH','WAT'})),
        total_charge_e=float(q.sum()),protein_charge_e=float(q[:n].sum()),
        glu190_name=res190.name,glu190_charge_e=float(q[ri].sum()),glu190_atoms=[a.name for a in res190.atoms],
        box_vectors_nm=box.tolist(),box_volume_nm3=float(np.linalg.det(box)),
        pdb_box_vectors_nm=t.unitcell_vectors[0].tolist(),
        system_particle_count=len(masses),constraints=len(constraints),
        protein_constraint_count=len(sig['protein_constraints']),force_settings=fsummary,force_entry_counts=counts,
        serialized_openmm_version=root.attrib.get('openmmVersion'),
        virtual_sites=len(root.findall('.//VirtualSite')),
        protein_signature_hashes={k:digest(v) for k,v in sig.items()})
    summaries.append(summary)
    # Starting geometry. All coordinates are from the prepared solvated PDB.
    xyz=t.xyz[0];heavy=np.array([a.index for a in top.atoms if a.element.symbol!='H'])
    pheavy=heavy[heavy<n];sheavy=heavy[heavy>=n]
    boxlength=np.diag(box)
    assert np.allclose(box,np.diag(boxlength))
    wrap=np.mod(xyz,boxlength)
    neighbors=cKDTree(wrap[pheavy],boxsize=boxlength).query_pairs(.2,output_type='ndarray')
    clash=[]
    for i,j in neighbors:
        ai,aj=int(pheavy[i]),int(pheavy[j])
        if tuple(sorted((ai,aj))) not in exceptions:
            delta=xyz[ai]-xyz[aj];delta-=boxlength*np.round(delta/boxlength)
            clash.append((ai,aj,float(np.linalg.norm(delta)*10)))
    solventtree=cKDTree(wrap[sheavy],boxsize=boxlength)
    near,_=solventtree.query(wrap[pheavy],k=1)
    ca=[pt.top.select(f'chainid {c} and name CA') for c in [0,1]]
    pp=np.array(list(itertools.product(ca[0],ca[1])))
    ds=md.compute_distances(pt,pp,periodic=True)[0]
    ix=pt.top.select('chainid 0 and name CA');pocket=np.array([i for i in ix if pt.top.atom(int(i)).residue.resSeq+3 in POCKET])
    oe=[a.index for a in res190.atoms if a.name in {'OE1','OE2'}]
    waterox=np.array([a.index for r in waters for a in r.atoms if a.element.symbol=='O'])
    na=np.array([a.index for a in ions if a.element.symbol=='Na'])
    def nearest_from_oe(indices):
        return float(md.compute_distances(t,np.array(list(itertools.product(oe,indices))),periodic=True).min()*10) if len(indices) else None
    omega_indices,omega=md.compute_omega(pt)
    nonpro=[]
    for i,v in zip(omega_indices,omega[0]):
        # omega convention CA(i)-C(i)-N(i+1)-CA(i+1)
        nextres=pt.top.atom(int(i[2])).residue
        if abs(v)<np.pi/2 and nextres.name!='PRO': nonpro.append((nextres.chain.index,nextres.resSeq,float(np.degrees(v))))
    geometry.append(dict(replicate=rep,p66_ca_rg_A=float(md.compute_rg(pt.atom_slice(ca[0]))[0]*10),
        p51_ca_rg_A=float(md.compute_rg(pt.atom_slice(ca[1]))[0]*10),
        pocket_ca_rg_A=float(md.compute_rg(pt.atom_slice(pocket))[0]*10),
        interchain_ca_pairs_within8A=int(sum(ds<.8)),
        protein_nonexception_heavy_pairs_below2A=len(clash),
        minimum_protein_solvent_heavy_distance_A=float(near.min()*10),
        protein_atoms_with_solvent_heavy_neighbor_below2A=int(sum(near<.2)),
        glu190_nearest_water_oxygen_A=nearest_from_oe(waterox),
        glu190_nearest_sodium_A=nearest_from_oe(na),
        nonpro_cis_peptide_count=len(nonpro)))
    dump(f'rep{rep:02d}_geometry_details.json',dict(nonexception_heavy_clashes=clash,nonpro_cis_peptides=nonpro))
    del tree,root,t
    print('Finished replicate',rep,flush=True)

comparisons=[]
for a,b in [(1,2),(1,3),(2,3)]:
    sa,sb=signatures[a],signatures[b]
    differences={}
    for key in sorted(set(sa)|set(sb)):
        if digest(sa.get(key))!=digest(sb.get(key)):
            va,vb=sa.get(key),sb.get(key)
            if isinstance(va,list) and isinstance(vb,list):
                mismatches=[i for i,(x,y) in enumerate(zip(va,vb)) if digest(x)!=digest(y)]
                differences[key]=dict(length_a=len(va),length_b=len(vb),mismatch_count=len(mismatches),examples=[dict(index=i,a=va[i],b=vb[i]) for i in mismatches[:10]])
            else:differences[key]=dict(a=va,b=vb)
    comparisons.append(dict(replicate_a=a,replicate_b=b,identical_protein_parameters_and_force_settings=not differences,differences=differences))

structures=[]
for a,b in [(1,2),(1,3),(2,3)]:
    ta,tb=protein[a-1],protein[b-1]
    assert signatures[a]['atom_labels']==signatures[b]['atom_labels']
    selections={'all_protein_heavy':'not element H','all_ca':'name CA','p66_ca':'chainid 0 and name CA','p51_ca':'chainid 1 and name CA'}
    for label,sel in selections.items():
        ix=ta.top.select(sel);r=float(md.rmsd(ta,tb,atom_indices=ix)[0]*10)
        structures.append(dict(replicate_a=a,replicate_b=b,selection=label,atom_count=len(ix),independently_fitted_rmsd_A=r))
    pocket=np.array([x.index for x in ta.top.chain(0).atoms if x.name=='CA' and x.residue.resSeq+3 in POCKET])
    structures.append(dict(replicate_a=a,replicate_b=b,selection='pocket_ca',atom_count=len(pocket),independently_fitted_rmsd_A=float(md.rmsd(ta,tb,atom_indices=pocket)[0]*10)))

dump('system_summary.json',summaries);dump('parameter_comparison.json',comparisons);dump('source_hashes.json',hashes)
csvout('starting_geometry.csv',geometry);csvout('starting_structure_comparison.csv',structures);csvout('protein_residue_charges.csv',charges)
print('Wrote',OUT,flush=True)
