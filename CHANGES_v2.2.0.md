# Changes in v2.2.0

Prepared alongside the revision submitted to *Scientific Reports*. The aim of
this release is that nothing in the repository contradicts the paper.

## Added

- `manuscript/` — the figures, LaTeX source and compiled PDF of the revised
  manuscript, with figures numbered exactly as in the paper, including
  `Supplementary Figure S5.pdf`, which was missing from the repository.
- `manuscript/README.md`, `analysis/README.md`, `figures/README.md` — each
  states what the folder is for and what supersedes it.
- A repository map and a short "which numbers are authoritative" section in the
  front-page `README.md`.

## Removed

- `analysis/ANALYSIS_STATUS.md` and the nine per-stage `STATUS.md` files, plus
  the duplicate copies under `docs/analysis_log/`. These described superseded
  results as final. Among other things they stated that LSDV is the outgroup to
  the SPPV+GTPV clade on the strength of bootstrap support at that split, gave
  α = 0.604 as the primary result, reported 323 rather than 336 isolates
  entering curation, and recorded an ingroup of 227 as 240 minus 20 vaccine
  genomes.
- `analysis/README_v1.md` and `analysis/README_v1.fa.txt` — superseded front
  pages.
- Duplicate figure files at the top of `figures/`, and
  `figures/revision_2026-11/*_Final.*`, whose names did not match the figure
  numbers used in the paper. The current figures are in `manuscript/figures/`.

## Changed

- `CITATION.cff` — corrected the archive DOI, which disagreed with the DOI on
  the front page and in the paper; updated the manuscript title and the author
  order to match the submission; version 2.2.0.
- `README.md` — closed an unterminated code fence that broke the rendering of
  the quick-start section, and repaired a malformed install command.
- `docs/scripts.md` — the summary table now gives the maximum-likelihood
  polarized α as the primary estimate, with the outgroup-consensus estimate
  alongside it, and marks the pan-GWAS counts as pre-validation.
- `docs/CAVEATS.md` — corrected the description of which vaccine-derived
  genomes are excluded from the MK ingroup, and added a note that entries
  predating the revision are superseded by it.
- Intermediate panel figures moved to `figures/panels/`.

## Unchanged

- The Nextflow pipeline, `supplementary_files/`, `revision_2026-11/`, and every
  data output and `CODE_USED.md` under `analysis/`. Commands are recorded as
  they were run and are not edited to match later results.

## Added after the first draft of this release

- `revision_2026-11/17_ASR_MK/03_summary/mk_asr_robustness.csv` and
  `mk_asr_bootstrap_ci.txt` — the summary outputs of the ML-polarized MK test.
  These are the values quoted in Table 2A of the manuscript and were missing
  from the repository, which held only the per-gene IQ-TREE reconstructions.
