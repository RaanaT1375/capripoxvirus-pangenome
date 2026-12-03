# Changes in v2.3.0

Prepared with the revision submitted to *Scientific Reports*. This release adds
one analysis and revises a conclusion that it overturns.

## Added

- `revision_2026-11/30_Gene_Content_ASR_DNA/` — ancestral gene-content
  reconstruction repeated on the nucleotide-level presence/absence matrix.
  Stage 18 ran the same reconstruction on the gene-call matrix, which stages 20
  and 27 show to carry systematic annotation dropout. This stage holds the
  topology, the binary `GTR2+FO` model, the compartment thresholds and the
  event classification identical, so that any difference between the two
  reconstructions is attributable to the matrix alone.

## Changed

- **A conclusion of the manuscript has been revised.** On the gene-call matrix
  37 of 49 inferred cloud gains (75.5 %) fall on terminal branches across the
  public assemblies, which would place gene acquisition on recent,
  lineage-restricted branches. On the nucleotide-level matrix the pattern does
  not survive: 26 of the 29 remaining cloud orthogroups are the
  provenance-exclusive set and contribute 303 of the 305 terminal gains, 14 of
  the 50 gene-call cloud orthogroups prove to be present in at least 99 % of
  genomes, and the public-assembly cloud reduces from 20 orthogroups to three
  carrying four gains in total. The manuscript no longer presents the cloud
  compartment as a record of short-lived, lineage-restricted acquisition, and
  reports the comparison as a methodological result instead.
- `revision_2026-11/README.md` — the stage-18 section now states that its
  result does not survive validation and points to stage 30; a stage-30 section
  has been added with the corrected figures.
- `supplementary_files/Supplementary File S6.xlsx` — four new sheets carrying
  the nucleotide-level reconstruction for both datasets, the per-orthogroup
  events and a side-by-side comparison of the two matrices.
- `manuscript/main.tex`, `manuscript/Manuscript_revised.pdf` — the Results,
  Discussion and Methods passages concerned, and the Data availability section,
  which now cites release v2.2.1 and the current archive DOI.
- `CITATION.cff` — version 2.3.0.

## Unchanged

Everything else: the Nextflow pipeline, the other revision stages, the
archived analysis, and stage 18 itself, which is kept as the record of what was
run.
