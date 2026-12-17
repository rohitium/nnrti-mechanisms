# JCIM second-round revisions

Working area for the revision requested on 9 December 2026 for manuscript
ci-2026-030865.R1. The requested resubmission date is 23 December 2026.

Keep second-round analyses, drafts, and response materials here while work is
in progress. The November submission in `../round1/` remains frozen.

## Working submission files

The current clean drafts are `Manuscript-Clean.docx` and `Supporting-Information-Clean.docx`. They include postal codes, numbered equations (1)–(15), Scheme 1, the local pose-recovery result, and Supplementary Section 10 / Figure 8 comparing all six G190E trajectories. `Response-to-Reviewers.docx` is the new second-round response in the prior response’s format. The SI cover page now lists Figure 8 and includes the postal code. The regenerated SI PDF matches the current clean SI document.

`Manuscript-Marked.docx` is the current Word comparison. Its accepted text matches `Manuscript-Clean.docx` exactly; it contains tracked insertions and deletions and no comments. The seven supplementary workbooks and standalone TOC files remain unchanged copies.

The first-round documents are preserved byte for byte under `../round1/`. Changes in this folder have not been uploaded to the ACS portal. `analysis/manuscript-edits/` contains the initial document-building scripts, the six-replicate figure and data, and validation notes. The submission documents include subsequent manual author edits; do not regenerate them with the initial builder.

## Interpretation of the audits

The loop connections are a shared modeling approximation across the panel.
Their identification is not, by itself, evidence that the design is
unacceptable, the scientific results are invalid, or simulations must be
repeated. No comparable structural deterioration was observed in the other
119 production trajectories. The FEP classifications also agree with measured
susceptibility categories for 10 of 13 established phenotypes, supporting
useful mutation-dependent binding information within the modeled ensemble.

These observations support the manuscript's scoped, retrospective mechanistic
interpretation. Quantitative fold-change agreement is limited, and the effect
of alternative loop treatment has not been isolated. The documentation should
describe the approximation precisely and keep that uncertainty separate from
demonstrated errors. The cause of the isolated G190E apo event remains unknown.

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
