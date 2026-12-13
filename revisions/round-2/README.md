# JCIM second-round revisions

Working area for the revision requested on 9 December 2026 for manuscript
ci-2026-030865.R1. The requested resubmission date is 23 December 2026.

Keep second-round analyses, drafts, and response materials here while work is
in progress. The November submission in `../submission-ready/` remains frozen.

## Cross-genotype disruption screen

`panel-disruption-audit/` screens all 120 current local production RT
trajectories and 16 perturbed-pose trajectories. Its README documents the
methods, coverage limitations, severe G190E apo replicate 2 event, and the
milder interface rearrangement in K103N+P225H apo replicate 3.

## G190E apo replicate 2 investigation

`g190e-preparation-audit/` compares all three prepared G190E apo systems and
starting structures. It finds no obvious replicate-2-specific setup anomaly,
but identifies four direct peptide connections across unresolved crystal
segments in all three systems. See its README for explicit bond evidence and
the distinction between shared preparation concerns and an established cause
of the replicate-2 disruption.

`g190e-event-audit/` contains a preliminary coordinate audit prompted by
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
