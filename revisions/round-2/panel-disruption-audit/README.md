# Cross-genotype structural-disruption audit

Completed 13 December 2026 for the second-round JCIM revision. This is a
read-only screen of current local coordinates, not a new simulation or an
estimate of biological dissociation rates.

## Scope and result

Screened all 120 available production trajectories: 20 genotypes, with three
apo and three DOR-bound replicates each. This includes the submitted panel
(WT plus 18 mutant genotypes) and the additional standalone F227C control.
Also screened all 16 local perturbed-pose RT trajectories. Two ligand-only
solvent trajectories were excluded as inapplicable. No RT trajectory failed
to load or analyze. Total: 32,433 frames. Backups and alchemical FEP
trajectories were not included.

**G190E apo replicate 2 is the only trajectory with severe interface loss,
large chain expansion, pocket disruption and progressive structural loss.**
Neither of the other G190E apo replicates nor any of its three holo replicates
shows a comparable event. One milder interface rearrangement occurs in
K103N+P225H apo replicate 3, described below.

Minimum retained reference interchain Cα contacts over every saved frame:

| Genotype | Apo rep 1 | Apo rep 2 | Apo rep 3 | Holo rep 1 | Holo rep 2 | Holo rep 3 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| WT | 96.2% | 98.2% | 99.5% | 99.5% | 99.3% | 99.4% |
| G190A | 98.9% | 96.8% | 96.8% | 98.8% | 98.1% | 98.1% |
| G190S | 98.3% | 99.4% | 96.6% | 96.4% | 96.0% | 98.9% |
| G190E | 97.8% | 0.0% | 99.4% | 98.8% | 98.2% | 99.4% |

The other 119 production trajectories have maximum pocket Cα Rg values of
7.37–8.45 Å; G190E apo replicate 2 reaches 42.14 Å. All other production
trajectories retain at least 96.7% of their initial p66 long-range intrachain
reference contacts and at least 97.7% of their p51 contacts under the distance
definition below. Their minimum combined helical/beta fraction stays above
92.4% of its early baseline. Thus, the negative result is supported by chain
compactness, internal contacts and secondary structure as well as pocket
geometry, rather than a pocket-volume exclusion alone.

## Milder event: K103N+P225H apo replicate 3

Original interchain contact retention first drops below 80% at frame 132
(zero-based; approximately 66.5 ns under the 200-frame/100 ns schedule),
reaches 55.8% at frame 147 (approximately 74 ns), and ends at 68.6%.
A common WT reference contact set corroborates this (minimum retention 56.5%).

Both chains remain compact: maximum p66 and p51 Cα Rg are 37.51 and 26.43 Å;
maximum pocket Cα Rg is 7.73 Å. Intrachain reference contact retention stays
at least 96.7% in p66 and 97.7% in p51. Combined helical/beta fraction stays
at least 95.2% of its early baseline. This supports an interface/conformational
rearrangement without G190E replicate 2's widespread structural deterioration.
Its biological relevance remains unestablished. Its other five production
replicates do not show comparable reference-interface loss.

Apart from these two trajectories, all 118 other production trajectories
retain at least 91.5% of their original interchain reference contacts at every
saved frame. None of the 16 perturbed-pose trajectories shows severe disruption.

## Methods

- Load each current raw DCD with its matching analysis topology. Reconstruct
  whole molecules afresh in memory using MDTraj. Do not reuse PBC sidecars or
  overwrite source files. No frames, including previously excluded G190E
  frames, are filtered out.
- Define run-specific interchain reference contacts as Cα pairs within 8 Å
  in the first saved frame. A contact is retained if its distance remains
  below 12 Å. All contact distances use periodic minimum-image distances.
  Also measure retention of a common contact set from WT apo replicate 2's
  first frame, mapped by chain index and residue number.
- Define intrachain reference contacts analogously, excluding residue pairs
  separated by three or fewer residues. Compute chain Cα Rg, pocket-lining
  Cα Rg, and simplified DSSP secondary structure per frame. Pocket numbering
  follows the submitted analysis (topology residue +3).
- The `flagged` field is a conservative severe-disruption screen: at least
  three consecutive frames with <50% interchain retention, >1.5-fold chain
  Rg expansion, pocket Rg >10 Å, <70% initial intrachain retention, or <70%
  early structured fraction. Rg/secondary-structure baselines are medians of
  the first ten frames. These screening thresholds are descriptive, not
  statistical tests. Three frames do not represent equal elapsed time across
  reporting schedules. Ranked continuous metrics were inspected as well,
  identifying the milder K103N+P225H rearrangement above the severe threshold.
- All raw covalent bond lengths remain below 2.0 Å across the production panel.

## Coverage and interpretation limits

The screen covers all available saved frames, not a proven uniform 100 ns
coordinate record for every run. Some state logs are stale and some DCDs have
appended reporting segments. Frame indices are retained as the primary axis;
metadata and state-log discontinuities are reported separately. G190E holo
replicate 3 contains only 139 frames: its repaired axis ends at about 77.65 ns
although its state log reaches 100 ns. It is stable over the available frames;
the missing late coordinate interval was not screened. Pose-test metadata
also require scrutiny before kinetic use (e.g. pose_alt_02's appended record).
The script uses source DCD box vectors; their correspondence to the barostat
state has not been independently validated in this screen.

A singleton event cannot distinguish a rare mutation-associated transition
from a run-specific preparation, simulation or data-provenance issue. Absence
of recurrence weakens a claim of reproducible G190E-driven disruption but
neither establishes an artifact nor excludes an increased mutation-specific
probability. These trajectories do not support estimating event rates.

## Interpretation alongside the preparation and FEP audits

The same four loop connections occur in all 120 prepared production systems.
Only G190E apo replicate 2 shows the severe deterioration described here;
the other 119 trajectories support gross structural stability of the modeled
systems. Separately, FEP classifications agree with susceptibility categories
for 10 of 13 established phenotypes, providing empirical evidence of useful
mutation-dependent binding information. These results support a scoped
mechanistic interpretation within the shared model. The connectivity finding
alone does not establish an unacceptable design, invalidate the results,
identify the cause of the G190E event, or require repeating simulations.
The impact of alternative loop treatment remains unquantified, and limited
quantitative phenotype agreement remains a stated limitation.

## Files and reproduction

- `screen.py`: read-only screen; run with `PYTHONNOUSERSITE=1` in `nnrti-prep`.
- `replicate_summary.csv`: one row per trajectory, with source paths, extrema,
  flags, frame counts and timing metadata.
- `frame_metrics.csv`: all measured frame-level values.
- `genotype_summary.csv`: production results grouped by genotype.
- `inventory.csv`: 136 RT trajectories screened; two solvent controls excluded.
- `plot.py`, `panel_screen.png`: per-replicate interface and pocket comparison.

All source MD files and the frozen November submission remain unchanged.
