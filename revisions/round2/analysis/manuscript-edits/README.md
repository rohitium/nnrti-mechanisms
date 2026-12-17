# Second-round manuscript edits

## Clean documents

The initial editor starts from the immutable `../../../round1/` files and
writes the working copies in `../../`. It preserves original citation-field
instructions, embedded artwork and the abstract. Changes are:

- Add Stanford postal code 94305 to the front affiliations in the manuscript,
  SI and SI cover page, matching the existing author-information addresses.
- Number 15 displayed equations, including three statistical definitions
  previously inline and the single binding reaction as eq (7). Grouped
  definitions remain under one display number. The original binding reaction is retained, with ΔGbind above its
  right-pointing arrow. Explicit equation-cell widths prevent Word from
  compressing formulas into half-width columns. Label the previously
  unlabelled Methods thermodynamic cycle Scheme 1 and cite it in the text.
- Quantify local pose recovery in the Results (10/16; every perturbation below
  3 Å RMSD) following minimization and 2 ns MD, while retaining the six failures
  and the distinction from exhaustive sampling.
- Add a Methods pointer and Discussion text on the single G190E apo unfolding event,
  Supplementary Section 10 and Figure 8; update SI contents descriptions.
- Retain the existing final-page TOC graphic and remove its standalone label
  to satisfy the decision letter's no-caption requirement.
- Fix line breaks separating the Figure 2 and Supplementary Figure 7 captions
  from their inline images; their initial letters otherwise joined image lines
  in the LibreOffice rendering. No original figure artwork was altered.
- Create the new second-round response using the prior response's formatting.
  The current marked manuscript is the author-generated Word comparison; its
  accepted text matches the latest clean manuscript.

## Guidelines and literature check

[JCIM author guidelines](https://researcher-resources.acs.org/publish/author_guidelines?coden=jcisd8)
require numbered/labeled display components. They identify schemes as
sequences of reactions and allow brief captions. The Methods cycle therefore
receives its own Scheme 1 label, while the single binding relation is numbered
with the equations. The existing multi-panel Figure 2 retains its figure label.

The biological interpretation uses the existing manuscript references 79 and
95: [Huang et al., 2003](https://doi.org/10.1128/jvi.77.2.1512-1523.2003)
and [Dunn et al., 2015](https://doi.org/10.1016/j.virol.2015.05.020).
These support impaired RT activity/replication, altered polyprotein processing,
and increased susceptibility of RT to degradation by viral protease. The text
distinguishes these observations from a claim that RT itself has proteolytic
activity. The simulation event is presented as qualitatively consistent with
structural instability, not proof of a mutation-specific unfolding rate,
maturation mechanism, or proteolytic pathway.

## Figure and data

`plot_g190e_comparison.py` uses the existing all-frame panel audit and current
archived timing metadata. It plots each replicate individually, without
exclusions or averaging: three apo records of 200 frames, two holo records of
180 frames and one holo record of 139 frames (1,099 total). Holo replicate 3
ends at approximately 77.65 ns and is not extended to 100 ns. For a fair
secondary-structure comparison, only protein residues contribute to the DSSP
fraction denominator; the nonprotein DOR residue is excluded.

The saved PNG (400 dpi), vector PDF and CSV share the stem
`G190E-six-replicate-event-metrics`. Interface contacts are defined separately
from each replicate's first saved frame, rather than from the 15.5 ns reference
used in the original single-trajectory exploratory plot. All plotted quantities
and their definitions are described in the new SI section and caption.

## Validation and reproduction

- Run the plotting script with `PYTHONNOUSERSITE=1` in `nnrti-prep`.
- Run `verify_documents.py` with the bundled documents Python for final checks.
  `edit_documents.py` records the initial build only: do not rerun it over the
  final documents, which incorporate subsequent author edits, Zotero citations,
  and the final figure placement.
- The relocated frozen-package checker passes all 15 publication-file hashes.
  The additional preservation manifest includes the original README and
  excludes OS metadata. The 16 existing manuscript-artifact/reproduction tests
  passed after updating their frozen-source paths.
- The final manuscript, SI, response and cover were rendered and all pages
  visually inspected. Initial counts were 55, 16, 2 and 1 pages respectively.
  The two caption fixes changed only manuscript page 21 and SI page S14 in
  the rendered output; those pages were re-inspected. Previews stay in the
  temporary rendering directory; the SI PDF in the working package is current.

No portal uploads, new MD simulations, or edits to first-round files were made.
