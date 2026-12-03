#!/usr/bin/env python3
"""Stage 30 — ancestral gene-content reconstruction on the DNA-level matrix.

Stage 18 answered Reviewer 2, comment 1 by reconstructing ancestral gene
content on the gene-call presence/absence matrix. Stages 20 and 27 then showed
that this matrix carries systematic annotation dropout: across the 206
orthogroups, total presences rise by 10.2% when the same genomes are searched
at the nucleotide level, and 25 orthogroups gain 50 or more genomes.

That error has a direction. A gene that is present in every genome but called
by the annotation pipeline in only one of them enters the reconstruction as a
single terminal gain in the cloud compartment, which is the same mechanism
that produces terminal-only loss in the strict core. The terminal excess among
cloud gains reported in stage 18 is therefore an upper bound.

This stage repeats the stage-18 reconstruction without changing anything
except the matrix: same tree, same binary model, same compartment thresholds,
same event classification, same two datasets. Any difference between the two
runs is attributable to the matrix alone.

Outputs
  02_results/gene_content_events_dna_all290.csv
  02_results/gene_content_events_dna_genbank237.csv
  03_summary/gene_content_summary_dna.csv
  03_summary/gene_content_genecall_vs_dna.csv
  03_summary/01_gene_content_asr_dna.log
"""
import os
import sys


def _locate_common():
    env = os.environ.get("COMMON_DIR")
    if env and os.path.exists(os.path.join(env, "_common.py")):
        return env
    d = os.path.dirname(os.path.abspath(__file__))
    for _ in range(8):
        if os.path.exists(os.path.join(d, "_common.py")):
            return d
        p = os.path.dirname(d)
        if p == d:
            break
        d = p
    raise SystemExit("could not locate _common.py; set COMMON_DIR")


sys.path.insert(0, _locate_common())
from _common import (CORE_TREE, ANNOT_ALL, REV, stage_dir,       # noqa: E402
                     run_iqtree, iqtree_bin, is_sra)
import numpy as np                                               # noqa: E402
import pandas as pd                                              # noqa: E402
from Bio import Phylo                                            # noqa: E402

MODEL = os.environ.get("PA_MODEL", "GTR2+FO")          # identical to stage 18
DNA_PA = os.environ.get(
    "DNA_PA", os.path.join(REV, "27_DNA_Level_GWAS", "02_results",
                           "presence_dna.csv"))
GENECALL_SUMMARY = os.path.join(REV, "18_Gene_Content_ASR", "03_summary",
                                "gene_content_summary.csv")

D = stage_dir("30_Gene_Content_ASR_DNA")
LOG = open(os.path.join(D, "03_summary", "01_gene_content_asr_dna.log"), "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")


say(f"IQ-TREE: {iqtree_bin()} | binary model: {MODEL}")
say(f"DNA-level matrix: {DNA_PA}")
PA = pd.read_csv(DNA_PA, index_col=0).astype(int)
PA.index.name = "Gene"
ann = pd.read_csv(ANNOT_ALL).set_index("Orthogroup")["product"]
say(f"presence/absence matrix: {PA.shape[0]} orthogroups x {PA.shape[1]} genomes")
say(f"total presences: {int(PA.values.sum())}")


def classify(freq, n):
    return pd.cut(freq / n, [-.01, .15, .95, .99, 1.01],
                  labels=["cloud", "shell", "soft_core", "core"])


def reconstruct(tag, cols):
    sub = PA[cols]
    sub = sub.loc[sub.sum(axis=1) > 0]            # drop orthogroups absent here
    n = len(cols)
    cls = classify(sub.sum(axis=1), n)
    work = os.path.join(D, "02_results", tag)
    os.makedirs(work, exist_ok=True)

    t = Phylo.read(CORE_TREE, "newick")
    for tip in [x for x in t.get_terminals() if x.name not in set(cols)]:
        t.prune(tip)
    tre = f"{work}/tree.nwk"
    Phylo.write(t, tre, "newick")

    tips = [x.name for x in t.get_terminals()]
    phy = f"{work}/pa.phy"
    with open(phy, "w") as fh:
        fh.write(f"{len(tips)} {sub.shape[0]}\n")
        for x in tips:
            fh.write(f"{x}  {''.join(sub[x].astype(str))}\n")

    run_iqtree(["-s", phy, "-te", tre, "-m", MODEL, "-asr", "-T", "1",
                "--prefix", f"{work}/pa", "--quiet", "-redo"],
               log=os.path.join(D, "logs", f"iqtree_{tag}.log"))
    if not os.path.exists(f"{work}/pa.state"):
        raise SystemExit(f"IQ-TREE produced no .state for {tag}; see logs/")

    st = pd.read_csv(f"{work}/pa.state", sep="\t", comment="#")
    st["call"] = (st["p_1"] >= 0.5).astype(int)
    anc = st.pivot(index="Node", columns="Site", values="call")

    t2 = Phylo.read(f"{work}/pa.treefile", "newick")
    for cl in t2.get_nonterminals():
        if cl.name is None and cl.confidence is not None:
            cl.name = str(cl.confidence)

    def state(node, site):
        return (int(sub.iloc[site - 1][node.name]) if node.is_terminal()
                else int(anc.loc[node.name, site]))

    rows = []
    for site in range(1, sub.shape[0] + 1):
        og = sub.index[site - 1]
        gt = gi = lt = li = 0
        for parent in t2.get_nonterminals():
            ps = state(parent, site)
            for child in parent.clades:
                cs = state(child, site)
                if cs == ps:
                    continue
                term = child.is_terminal()
                if ps == 0 and cs == 1:
                    gt += term; gi += (not term)
                else:
                    lt += term; li += (not term)
        rows.append(dict(Orthogroup=og, n_present=int(sub.loc[og].sum()),
                         pangenome_class=str(cls[og]),
                         gain_terminal=gt, gain_internal=gi,
                         loss_terminal=lt, loss_internal=li,
                         product=str(ann.get(og, ""))[:80]))
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(D, "02_results",
                            f"gene_content_events_dna_{tag}.csv"), index=False)

    agg = res.groupby("pangenome_class", observed=True)[
        ["gain_terminal", "gain_internal", "loss_terminal",
         "loss_internal"]].sum()
    agg["n_orthogroups"] = res.groupby("pangenome_class", observed=True).size()
    agg["gains"] = agg.gain_terminal + agg.gain_internal
    agg["losses"] = agg.loss_terminal + agg.loss_internal
    agg["pct_gains_terminal"] = (
        100 * agg.gain_terminal / agg.gains.replace(0, np.nan)).round(1)
    agg.insert(0, "dataset", tag)
    say(f"\n=== {tag}: {n} genomes, {sub.shape[0]} orthogroups present ===")
    say(agg[["dataset", "n_orthogroups", "gains", "losses", "gain_terminal",
             "gain_internal", "pct_gains_terminal"]].to_string())
    return agg.reset_index()


cols_all = list(PA.columns)
cols_gb = [c for c in PA.columns if not is_sra(c)]
out = pd.concat([reconstruct("all290", cols_all),
                 reconstruct("genbank237", cols_gb)], ignore_index=True)
out.to_csv(os.path.join(D, "03_summary", "gene_content_summary_dna.csv"),
           index=False)

# ---- side-by-side comparison with the stage-18 gene-call reconstruction -----
if os.path.exists(GENECALL_SUMMARY):
    gc = pd.read_csv(GENECALL_SUMMARY)
    key = ["dataset", "pangenome_class"]
    keep = key + ["n_orthogroups", "gains", "losses", "gain_terminal",
                  "pct_gains_terminal"]
    cmp = gc[keep].merge(out[keep], on=key, suffixes=("_genecall", "_dna"))
    cmp["delta_pct_terminal"] = (cmp.pct_gains_terminal_dna
                                 - cmp.pct_gains_terminal_genecall).round(1)
    cmp.to_csv(os.path.join(D, "03_summary",
                            "gene_content_genecall_vs_dna.csv"), index=False)
    say("\n=== gene-call vs DNA-level reconstruction ===")
    say(cmp.to_string(index=False))
    say("\nwritten: 03_summary/gene_content_genecall_vs_dna.csv")
else:
    say(f"\nstage-18 summary not found at {GENECALL_SUMMARY}; "
        "comparison table skipped")

say("\nwritten: 03_summary/gene_content_summary_dna.csv")
LOG.close()
