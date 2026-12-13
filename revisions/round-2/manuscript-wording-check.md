# Submitted wording versus missing-loop handling

Checked 13 December 2026 against the frozen November submission and selected
earlier manuscript files. No submitted documents were changed.

## Exact submitted Methods wording

The structure-preparation paragraph in
`../submission-ready/Manuscript-Clean.docx` states:

> Missing heavy atoms were added, nonstandard residues were standardized, and
> hydrogens were rebuilt consistently across WT and mutant systems.

This is a statement about atom completion and standardization, not an explicit
claim that missing residues or unresolved loops were rebuilt. The original
submission manuscript and archived first-revision working manuscript contain
the same sentence. No explicit missing-loop reconstruction claim was found in
the submitted SI or reviewer response, or in their selected archived working
counterparts.

## What the assets show

All 120 current production prepared systems omit the same four unresolved
segments and contain direct peptide force terms joining their endpoints.
The missing residues were not restored. The current preparation code calls
`findMissingResidues()`, then clears `fixer.missingResidues`, before adding
missing atoms. This is consistent with omission of unresolved residues, but
current source code alone does not establish historical execution provenance.

There is therefore no direct contradiction of an explicit claim that loops
were rebuilt: no such claim was found in the checked documents. Rather, the
Methods do not explicitly describe this aspect of the model: how unresolved segments
were omitted and how the resulting chain connectivity was treated. Saying
only that missing residues were 'not modeled' would also be incomplete if it
failed to disclose the direct endpoint connections.

## Other relevant scope limitation

The SI's independent crystal/cryo-EM comparison validates the local DOR pose
and selected pocket geometry in experimental structures. It does not validate
the connectivity of the subsequently prepared simulation systems. Its claim
that the starting geometry is not an artifact of one crystal form should not
be extended to imply validation of the full prepared protein topology.

The all-atom description does not itself imply a full-length sequence; it
describes representation of the modeled atoms. Nevertheless, the modeled
sequence and unresolved-segment treatment need transparent reporting. The
connectivity audit does not establish that the modeling choice invalidates
the results or requires repeating the simulations. Whether a targeted
sensitivity comparison is needed depends on the claims and the available
structural evidence. The observed stability of the other 119 production
trajectories is relevant supporting evidence, although it cannot alone
establish native conformational populations or energetic accuracy.

The manuscript's retrospective FEP agreement with susceptibility categories
is additional empirical evidence that the model retains information about
mutation-dependent binding effects. This supports its scoped mechanistic
claims while leaving the impact of alternative loop treatment untested. The
appropriate reporting correction is to describe the approximation precisely,
not to assert from connectivity alone that the scientific results are invalid.
This is a request for transparent model description, not a finding that the
loop treatment was an unacceptable design decision. No requirement to rebuild
the loops or repeat the panel follows from this wording check.

## Documents checked

- Frozen `Manuscript-Clean.docx`, `Supporting-Information-Clean.docx`, and
  `Response-to-Reviewers.docx` in `revisions/submission-ready/`.
- Original-submission manuscript and Supplementary Text.
- Archived working `Manuscript-Revision-1.docx`,
  `Supplementary-Text-Revision-1.docx`, and `Response to Reviewers.docx`.

The current live or externally edited collaboration copies were not accessed.
