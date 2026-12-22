#!/usr/bin/env python
"""
Write regulons as a decoupler network: a TSV with columns source (TF), target, weight.

  --regulons matched     consensus regulons cut to the TF's targets in its best-matching
                         co-expression modules (as compare_regulons_by_celltype.py --regulons matched)
  --regulons consensus   full consensus regulons (multi_seed/recurrence/<cond>_consensus_regulons_long.tsv)

All weights are +1 (SCENIC regulons are activating). The TF itself is not listed as its own target.
Output: <wdir>/multi_seed/recurrence/decoupler/<cond>_<regulons>[_<match-run>]_network.tsv

Run in any env with pandas:
    python export_decoupler_network.py --condition disease --regulons matched
    python export_decoupler_network.py --condition disease --regulons consensus
"""
import argparse
import os

import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--wdir", default="/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas")
    p.add_argument("--condition", default="disease")
    p.add_argument("--regulons", choices=["matched", "consensus"], default="matched")
    p.add_argument("--match-run", default="study_d025")
    p.add_argument("--match-top", type=int, default=2)
    a = p.parse_args()
    rec = os.path.join(a.wdir, "multi_seed", "recurrence")
    outdir = os.path.join(rec, "decoupler")
    os.makedirs(outdir, exist_ok=True)

    if a.regulons == "consensus":
        long = pd.read_csv(os.path.join(rec, f"{a.condition}_consensus_regulons_long.tsv"), sep="\t")
        net = long[long.target != long.TF][["TF", "target"]].rename(columns={"TF": "source"})
        name = f"{a.condition}_consensus_network.tsv"
    else:
        m = pd.read_csv(os.path.join(rec, "plots", f"{a.condition}_regulon_module_matches_{a.match_run}.tsv"),
                        sep="\t")
        best = m.sort_values("p").groupby("TF").head(a.match_top)
        rows = [(tf, g) for tf, d in best.groupby("TF")
                for g in sorted(set(",".join(d.overlap_genes).split(","))) if g != tf]
        net = pd.DataFrame(rows, columns=["source", "target"])
        name = f"{a.condition}_matched_{a.match_run}_network.tsv"
    net = net.drop_duplicates().assign(weight=1)
    out = os.path.join(outdir, name)
    net.to_csv(out, sep="\t", index=False)
    print(f"{out}: {net.source.nunique()} regulons, {len(net)} edges")
    print(net.groupby("source").size().to_string())


if __name__ == "__main__":
    main()
