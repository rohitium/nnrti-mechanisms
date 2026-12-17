"""Static energy/force evaluation of prepared PDB/XML assets; no MD or minimization.

Uses CPU with two threads, one context at a time. Absolute total energies
are not directly comparable because solvent particle counts differ.
"""
from pathlib import Path
import json
import numpy as np
import openmm as mm
from openmm import app, unit as u

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
results=[]
for rep in [1,2,3]:
    assets=ROOT/f'results/md_runs/apo/g190e/rep_{rep:02d}/assets'
    pdb=app.PDBFile(str(assets/f'g190e_apo_md_rep{rep:02d}_start.pdb'))
    system=mm.XmlSerializer.deserialize((assets/f'g190e_apo_md_rep{rep:02d}_system.xml').read_text())
    for i in range(system.getNumForces()):system.getForce(i).setForceGroup(i)
    integ=mm.VerletIntegrator(.002*u.picosecond)
    context=mm.Context(system,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':'2'})
    context.setPositions(pdb.positions)
    state=context.getState(getEnergy=True,getForces=True)
    forces=state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer)
    norm=np.linalg.norm(forces,axis=1)
    protein=np.arange(15761)
    per_force={}
    for i in range(system.getNumForces()):
        e=context.getState(getEnergy=True,groups={i}).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
        per_force[system.getForce(i).__class__.__name__]=float(e)
    result=dict(replicate=rep,openmm_version=mm.__version__,platform='CPU',threads=2,
        n_particles=system.getNumParticles(),total_potential_kJ_mol=float(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)),
        potential_per_particle_kJ_mol=float(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)/system.getNumParticles()),
        per_force_kJ_mol=per_force,
        protein_rms_force_kJ_mol_nm=float(np.sqrt(np.mean(norm[protein]**2))),
        protein_max_force_kJ_mol_nm=float(norm[protein].max()),
        protein_max_force_atom_index=int(protein[np.argmax(norm[protein])]),
        all_atoms_max_force_kJ_mol_nm=float(norm.max()),
        finite_energy_and_forces=bool(np.isfinite(norm).all() and np.isfinite(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))))
    results.append(result)
    (OUT/'initial_energy.json').write_text(json.dumps(results,indent=2)+'\n')
    print(result,flush=True)
    del context,integ,system,pdb
