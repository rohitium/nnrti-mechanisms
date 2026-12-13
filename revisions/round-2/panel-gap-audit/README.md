# Missing-loop connection audit across the production panel

Completed 13 December 2026. Read-only examination of every current local apo
and holo production prepared-system PDB/XML pair. No source assets were
modified and no simulations were run.

## Result

**All four gap-spanning peptide bonds are present in every one of the 120
prepared systems: 60 apo and 60 holo, covering 20 genotypes with three
replicates per state.** All 480 explicit bond checks were positive, with no
missing assets or analysis errors. This includes WT, the 18 submitted mutant
genotypes, and the additional standalone F227C control.

All protein sequences align to the observed-residue sequences of the original
4NCG source without insertions or deletions. None of the missing segments was
restored in any preparation. Genotype substitutions appear as sequence
mismatches rather than alignment gaps.

| Subunit | Directly connected source residues | Missing author-numbered residues | Positive XML checks | Prepared C–N distance range |
| --- | --- | --- | ---: | ---: |
| p66 | Lys65 → Thr69 | 66–68 | 120/120 | 1.320–1.348 Å |
| p51 | Lys65 → Ser68 | 66–67 | 120/120 | 1.323–1.339 Å |
| p51 | Thr215 → Tyr232 | 216–231 | 120/120 | 1.340–1.464 Å |
| p51 | Arg356 → Thr362 | 357–361 | 120/120 | 1.324–1.348 Å |

Every identified connection has the same HarmonicBondForce equilibrium
distance, 0.1335 nm, and force constant, 410032 kJ mol⁻¹ nm⁻². These are
explicit serialized force terms, not inferred bonds or visualization artifacts.

## Genotype coverage

Each entry gives the number of prepared systems containing all four bonds.

| Genotype | Apo | Holo |
| --- | ---: | ---: |
| WT | 3/3 | 3/3 |
| A98G+F227C | 3/3 | 3/3 |
| F227C | 3/3 | 3/3 |
| G190A | 3/3 | 3/3 |
| G190E | 3/3 | 3/3 |
| G190S | 3/3 | 3/3 |
| K103N | 3/3 | 3/3 |
| K103N+M230L | 3/3 | 3/3 |
| K103N+P225H | 3/3 | 3/3 |
| L100I+K103N | 3/3 | 3/3 |
| V106A | 3/3 | 3/3 |
| V106A+F227L | 3/3 | 3/3 |
| V106A+L234I | 3/3 | 3/3 |
| V106A+P225H | 3/3 | 3/3 |
| V106I | 3/3 | 3/3 |
| V106I+F227C | 3/3 | 3/3 |
| V106M | 3/3 | 3/3 |
| Y181C | 3/3 | 3/3 |
| Y188L | 3/3 | 3/3 |
| Y318F | 3/3 | 3/3 |

## Methods and validation

1. Identify the four internal numbering gaps in the first two protein chains
   of the original local `data/structures/4NCG.cif` source.
2. Parse atom names, coordinates, residue identities and global atom indices
   from the first two protein chains of each prepared PDB. Do not use PDB
   serial numbers as XML particle indices; serials also count TER records.
3. Globally align each prepared protein sequence to the corresponding source
   observed-residue sequence with Biopython. Map both sides of each source gap
   through that alignment, avoiding assumptions about renumbered residue IDs.
4. Find the corresponding preceding carbonyl C and following amide N in the
   prepared PDB, measure their distance, and search the actual prepared XML
   HarmonicBondForce for their particle-index pair.
5. Check complete coverage: 120 unique systems, 20 genotypes, 60 systems per
   state, four checks per system, and no mapping gaps or inserted residues.
6. Independently deserialize WT apo replicate 1 and WT holo replicate 1 through
   the OpenMM API and verify all four force terms, confirming the XML streaming
   results by a separate access method.

All six systems for every genotype have all four connections. Source PDB/XML
hashes and the crystal-source hash are recorded (241 files). The comparison
establishes the contents of the current local assets, not an immutable record
of the bytes originally loaded by every historical job.

This shared topology feature is not unique to G190E, apo simulations, or the
disrupted replicate. Its presence across the panel does not establish that it
caused the G190E event, that it cancels between states/genotypes, or that its
effects on energetic and structural conclusions are negligible. Conversely,
connectivity differences alone do not demonstrate that the modeling choice
is unacceptable or that the simulations must be repeated. The other 119
production trajectories did not show comparable structural deterioration;
this supports gross structural stability. The impact of loop treatment on
native ensembles and the reported observables remains unquantified.

The submitted FEP results also provide empirical evidence of useful signal:
energetic categories agree with susceptibility categories for 10 of 13
genotypes with established phenotypes, although correlation with measured
fold-changes is weak and there are exceptions. This supports the narrower
claim that mutation-dependent binding effects can be captured within the
modeled ensemble. It is relevant to judging usefulness of the shared model;
it neither tests the effect of changing loop treatment nor establishes that
all resistance mechanisms are represented. The connectivity audit alone
does not overturn this benchmark evidence.

## Files

- `audit.py`: reproduce the panel check in `nnrti-prep` with
  `PYTHONNOUSERSITE=1`; no MD or source-file writes.
- `gap_connections.csv`: all 480 checks, with atom indices, distances and terms.
- `system_summary.csv`: sequence mapping, bridge count and paths for each system.
- `genotype_summary.csv`: complete genotype/state coverage.
- `inventory.csv`, `errors.json`: coverage and analysis errors (none).
- `independent_openmm_check.json`: WT apo/holo OpenMM API cross-checks.
- `source_hashes.json`: examined-source SHA-256 values.

See `../manuscript-wording-check.md` for what the submitted Methods actually
claim about missing atoms and missing residues.
