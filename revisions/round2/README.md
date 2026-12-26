# Manuscript and Supporting Information

- [Accepted manuscript](Manuscript-Clean.docx)
- [Supporting Information (PDF)](Supporting-Information-Clean.pdf)
- Supplementary Tables [1](Supplementary-Table-1.xlsx), [2](Supplementary-Table-2.xlsx), [3](Supplementary-Table-3.xlsx), [4](Supplementary-Table-4.xlsx), [5](Supplementary-Table-5.xlsx), [6](Supplementary-Table-6.xlsx) and [7](Supplementary-Table-7.xlsx)
- [Response to reviewers](Response-to-Reviewers.docx) and [marked manuscript](Manuscript-Marked.docx)

The [supplementary analyses](analysis/) examine trajectory stability and the treatment of unresolved segments in the starting structures. The document-building scripts in that directory predate the authors’ final edits.

## Cross-genotype disruption screen

`analysis/panel-gap-audit/` checks the actual prepared XML force terms for all 120
production systems. Every apo and holo replicate contains all four direct
connections across unresolved crystal segments. `analysis/manuscript-wording-check.md`
compares this finding with the submitted and selected archived Methods wording.

`analysis/panel-disruption-audit/` screens all 120 current local production RT
trajectories and 16 perturbed-pose trajectories. Its README documents the
methods, coverage limitations, severe G190E apo replicate 2 event, and the
milder interface rearrangement in K103N+P225H apo replicate 3.

## G190E apo replicate 2 investigation

`analysis/g190e-preparation-audit/` compares all three prepared G190E apo systems and
starting structures. It finds no obvious replicate-2-specific setup anomaly,
but identifies four direct peptide connections across unresolved crystal
segments in all three systems. See its README for explicit bond evidence and
the distinction between the shared modeling approximation and an established cause
of the replicate-2 disruption.

`analysis/g190e-event-audit/` contains a preliminary coordinate audit prompted by
Reviewer 1's question about the excluded unliganded frames:

- `audit.py`: reproducible, read-only analysis of the existing raw and
  PBC-corrected trajectories; run from any directory with the local
  `nnrti-prep` Python and `PYTHONNOUSERSITE=1`.
- `metrics.csv`: per-frame chain Cα radii of gyration, retained reference
  interchain contacts, maximum raw bond length, and DSSP residue counts.
- `event_metrics.png`, `event_snapshots.png`: diagnostic figures.

Source trajectories remain in `results/md_runs/apo/g190e/rep_02/` at the
repository root. No raw trajectories or checkpoints are copied here.

The audit finds loss of the reference p66–p51 interface around 20–22 ns,
followed by chain expansion and loss of secondary structure. The interchain
contact calculation uses periodic minimum-image distances. This is an
observation about this trajectory, not evidence that G190E biologically causes
RT dissociation; preparation, simulation, and trajectory provenance still need
investigation. Times follow the submitted 0.5 ns/frame mapping.
