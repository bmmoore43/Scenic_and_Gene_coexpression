#!/usr/bin/env python
"""
Export pySCENIC regulons (a pickled list of ctxcore Regulon objects) to plain-text tables.

For each <name>_regulons_tracks.pkl this writes:
  <name>_regulons_long.tsv     one row per regulon x target: regulon, TF, target, weight
                               (weight = GRNBoost2 importance; the TF itself gets weight 1.0)
  <name>_regulons_summary.tsv  one row per regulon: n_targets and a comma-separated target list
  <name>_regulons.gmt          gene-set format for GSEA / decoupler / other tools

Run in the pyscenic env (unpickling needs ctxcore installed):
    python export_regulons.py                       # healthy and disease in the default wdir
    python export_regulons.py path/to/x_regulons.pkl
"""
import os
import pickle
import sys
import warnings

import pandas as pd

warnings.filterwarnings("ignore", category=UserWarning)

DEFAULT = [f"/w5home/bmoore/sequencing/MSpurgeon/{n}_regulons_tracks.pkl" for n in ("healthy", "disease")]


def export(pkl):
    with open(pkl, "rb") as f:
        regulons = pickle.load(f)
    stem = pkl.removesuffix("_tracks.pkl").removesuffix(".pkl")

    long = pd.DataFrame(
        [(r.name, r.transcription_factor, g, w) for r in regulons for g, w in r.gene2weight.items()],
        columns=["regulon", "TF", "target", "weight"],
    ).sort_values(["regulon", "weight"], ascending=[True, False])
    long.to_csv(f"{stem}_long.tsv", sep="\t", index=False)

    summary = (long.groupby(["regulon", "TF"])["target"]
                   .agg(n_targets="size", targets=lambda s: ",".join(s))
                   .reset_index().sort_values("n_targets", ascending=False))
    summary.to_csv(f"{stem}_summary.tsv", sep="\t", index=False)

    with open(f"{stem}.gmt", "w") as f:
        for r in regulons:
            f.write("\t".join([r.name, r.transcription_factor, *sorted(r.genes)]) + "\n")

    print(f"{os.path.basename(pkl)}: {len(regulons)} regulons, {len(long)} TF-target links -> {stem}_*")


if __name__ == "__main__":
    for p in sys.argv[1:] or DEFAULT:
        export(p)
