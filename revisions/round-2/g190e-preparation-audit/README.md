# G190E apo preparation comparison

Read-only audit completed 13 December 2026. Compared all three current
prepared PDB/XML pairs and traced their protein structures to the local
4NCG crystal source. No source assets or simulations were changed.

## Finding

No replicate-2-specific topology, protonation, force-field, restraint, severe
initial clash, or static starting-energy anomaly was found. However, **all
three preparations contain direct peptide bonds across four unresolved
segments of the crystal source**. This establishes a shared modeling choice,
not a demonstrated simulation failure or an explanation for replicate 2.
Its effects on the reported observables have not been quantified. The later
panel screen found no comparable structural deterioration in the other 119
production trajectories, which supports gross structural stability of these
models while leaving the specific impact of loop treatment untested.

## Exact system comparison

All three systems have exactly identical protein atom identities and order
(15,761 atoms; 955 residues), topology bonds, particle masses, charges,
Lennard-Jones parameters, nonbonded exceptions, harmonic bonds, angles,
torsions and 7,922 protein constraints. Force settings are also identical.
Glu190 is deprotonated, with residue charge −1 e, in all three. The protein
charge is +4 e, with neutral total solvated systems. All 13 histidines have
the same neutral Nδ1-protonated form in all three.

The serialized systems contain HarmonicBondForce, PeriodicTorsionForce,
NonbondedForce, CMMotionRemover and HarmonicAngleForce. None contains a
positional-restraint force. Nonbonded settings include PME with 1 nm cutoff
and Ewald tolerance 0.0005. The current MD runner adds its barostat and
temporary minimization restraints at runtime; their absence from prepared XML
is expected and is not proof of historical runtime configuration.

| Quantity | Replicate 1 | Replicate 2 | Replicate 3 |
| --- | ---: | ---: | ---: |
| Total particles | 200,926 | 199,400 | 199,226 |
| Waters | 61,609 | 61,101 | 61,043 |
| Na⁺ / Cl⁻ | 167 / 171 | 166 / 170 | 166 / 170 |
| Box volume (nm³) | 2093.74 | 2083.43 | 2081.66 |
| Starting pocket Cα Rg (Å) | 7.768 | 7.782 | 7.720 |
| Protein RMS force (kJ mol⁻¹ nm⁻¹) | 170.2 | 168.5 | 192.3 |

The solvent/box-size differences are small; replicate 2 closely resembles
replicate 3. These differences do not identify an obvious replicate-2 outlier.

## Starting structures and packing

Protein Cα RMSD after optimal global fitting is 0.454 Å for replicates 1/2,
0.543 Å for 1/3, and 0.402 Å for 2/3. Protein-heavy-atom RMSDs are 0.604,
0.721 and 0.568 Å, respectively. Replicate 2 is not the most divergent pair.

None has a nonexception protein-heavy-atom pair below 2 Å, or a protein-heavy
atom within 2 Å of a solvent-heavy atom. These are coarse severe-clash checks,
not a full stereochemical validation. Glu190's nearest water oxygen is 7.16,
6.37 and 6.16 Å away in replicates 1–3; its nearest sodium is 19.34, 22.14 and
24.51 Å away. Thus replicate 2 does not uniquely start with a close sodium or
a water hydrogen-bond contact to the Glu190 carboxylate. This does not prove
that the shared hydration/protonation model is physically adequate.

Static energy/force evaluations used local OpenMM 8.5.2, CPU, two threads, with
each prepared XML and PDB. No integration or minimization was performed.
All energies and forces were finite. Replicate 2's protein RMS force is lower
than either other replicate's, and its maximum protein force is similar to
replicate 1 and lower than replicate 3. Absolute total energies differ with
solvent size and should not be interpreted as relative stability measures.
These are starting-asset diagnostics, not reproductions of historical GPU
energies or evidence that subsequent trajectories are physically correct.

## Shared crystal-gap bridging

Residues are mapped from the original source by chain and observed-residue
ordinal, with count and endpoint-identity checks. The following distances
refer to the C atom of the preceding residue and N atom of the following
residue. Source labels use 4NCG author numbering, not the renumbered prepared
topology. Every bridge is explicitly present in each prepared XML's
HarmonicBondForce, with equilibrium distance 0.1335 nm and force constant
410032 kJ mol⁻¹ nm⁻².

| Subunit | Directly joined source residues | Omitted source residues | Source C–N distance | Prepared C–N distance, all three |
| --- | --- | --- | ---: | ---: |
| p66 | Lys65 → Thr69 | 66–68 | 3.97 Å | 1.334–1.337 Å |
| p51 | Lys65 → Ser68 | 66–67 | 5.21 Å | 1.331–1.339 Å |
| p51 | Thr215 → Tyr232 | 216–231 | 13.51 Å | 1.345–1.352 Å |
| p51 | Arg356 → Thr362 | 357–361 | 8.33 Å | 1.340–1.342 Å |

These models retain exactly the same observed protein-residue counts as the
crystal source, rather than restoring the unresolved segments. Missing loops
are effectively shortened to direct peptide connections. In particular, the
16-residue p51 gap is closed by a single bond. This changes protein connectivity
and may alter local geometry or domain coupling; the magnitude of any effect
on the reported results is untested. It is not merely a PBC display issue.

The current preparation code at `src/nnrti/md/openmm/structure.py` explicitly
clears `fixer.missingResidues` after finding missing residues, then adds missing
atoms. That behavior is consistent with the observed omitted segments, but
the current code does not establish which historical commit built each asset.
The already-minimized upstream holo inputs also contain the p66 Lys65–Thr69
shortcut (renumbered Lys65–Thr66), with cis geometry, so this feature precedes
apo solvation. A separate cis Pro345–Phe346 peptide is present in the original
crystal and should not be conflated with the omitted-loop treatment.

This shared feature does not explain why only replicate 2 deteriorates.
Neither a preparation artifact nor a biological G190E effect is established.
Comparative stability is evidence against widespread structural failure; it
does not quantify effects on native conformational populations or binding
energies. A targeted comparison with an alternative loop treatment could
test sensitivity if needed. No blanket requirement to repeat the simulations
follows from this connectivity audit. The separate panel-gap audit extends
the topology check to all genotypes and both states.

## Interpretation alongside the FEP results

The manuscript reports retrospective susceptibility-category agreement for
10 of 13 established phenotypes (3/4 susceptible and 7/9 resistant genotypes).
This is empirical evidence that the simulations retain useful information
about mutation-dependent binding effects within the shared structural model.
Together with the panel's structural stability, it supports the study's
scoped mechanistic interpretation. The shared loop approximation should be
reported as a modeling choice with unquantified sensitivity, not characterized
as a demonstrated fatal flaw. Limited quantitative fold-change correlation
and the exceptions remain part of the manuscript's stated limitations.

## Provenance limits and files

The comparison establishes what is in the current local prepared assets. It
does not prove their bytes match the assets originally loaded by every job,
nor establish historical integrator settings, GPU properties or random seeds.
The available replicate-2 portable restart has 199,400 positions, matching its
prepared system, and identifies OpenMM 8.1.1. Its late time does not provide a
record of the system at the onset of disruption. The prepared XMLs identify
serialization with OpenMM 8.4; version fields alone do not establish job dates
or explain the event.

- `audit.py`: exact protein-parameter comparison, packing and geometry checks.
- `initial_energy.py`: static CPU energy/force check; no MD steps.
- `trace_crystal_gaps.py`: reproduce all 12 explicit gap-bridge checks.
- `parameter_comparison.json`, `system_summary.json`: system comparison results.
- `starting_structure_comparison.csv`, `starting_geometry.csv`: geometry results.
- `protein_residue_charges.csv`: all residue charges and hydrogen names.
- `initial_energy.json`: static energies and force summaries.
- `all_crystal_gap_bridges.json`: atom indices, explicit bonds and distances.
- `shared_peptide_geometry.json`: cis geometry inherited from upstream holo inputs.
- `restart_particle_counts.json`: available portable-state particle count.
- `source_hashes.json`: SHA-256 hashes of examined assets and supporting sources.

Run the Python scripts with `PYTHONNOUSERSITE=1` in the local `nnrti-prep`
environment. Per-replicate geometry-detail JSON files are also retained.
