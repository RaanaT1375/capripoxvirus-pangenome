# Archived analysis (stages 00–16)

The stage-by-stage analysis as it was run, preserved as a provenance record.
Directory numbering follows the order in which the stages were executed, not
the order of the Methods section.

## How to read this folder

**Do not cite numbers from this folder.** Use the manuscript
([`../manuscript/`](../manuscript)) and the supplementary data files
([`../supplementary_files/`](../supplementary_files)). This folder shows how a
published number was produced; it does not define it.

Several stages were revisited during the November 2026 revision, and where the
two disagree the revision supersedes this folder. In particular:

| Stage here | Superseded by |
|---|---|
| `11_Scoary` (gene-call pan-GWAS) | `../revision_2026-11/27_DNA_Level_GWAS` — no biological association is reported in the paper; the associations track assembly provenance and annotation dropout |
| `14_MK_Test` (α from outgroup consensus) | `../revision_2026-11/17_ASR_MK` — the primary estimate is now the maximum-likelihood polarized α, with the consensus estimate reported alongside it |
| `05_Phylogeny` (root read from the species tree) | `../revision_2026-11/24_Root_Inference` — bootstrap support at the species split is a property of an unrooted bipartition and carries no information about the root, which is evaluated separately under non-reversible models |
| `04_Pangenome_Statistics` (gene-call presence/absence) | `../revision_2026-11/20_Presence_Validation` — the gene-call matrix carries systematic annotation dropout |
| `09_Temporal_Signal` | `../revision_2026-11/29_Temporal_Reconciliation` |

Genome counts in the earliest stages predate the final curation step and are
lower than the 336 isolates reported in the paper, which yield the final set of
290 genomes.

Each stage keeps its `CODE_USED.md`, recording the commands exactly as run.
Those files are a historical record and are not edited to match later results.

To re-run the analysis on new data, use the Nextflow workflow in the repository
root rather than this folder.
