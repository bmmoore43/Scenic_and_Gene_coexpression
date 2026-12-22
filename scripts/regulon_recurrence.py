#!/usr/bin/env python
"""
Regulon recurrence across GRNBoost2 seeds, and consensus regulons.

Uses the notebook's run (<cond>_regulons_tracks.pkl, seed 777) plus every
multi_seed/<cond>_regulons_seed<seed>.pkl from multi_seed_grn.py. GRNBoost2 is stochastic and
cisTarget keeps modules only above NES 3, so a regulon or a target found in one run may be a
borderline call. Counting how often each one recurs separates stable regulons from noise.

Per condition, in <wdir>/multi_seed/recurrence/:
    <cond>_regulon_recurrence.tsv      per TF: runs with a regulon, fraction, median size,
                                       consensus targets
    <cond>_target_recurrence.tsv       per TF x target: runs, fraction, mean weight, consensus flag
    <cond>_consensus_regulons.pkl      consensus regulons (ctxcore Regulon objects, for AUCell)
    <cond>_consensus_regulons_long.tsv same as long TSV: regulon, TF, target, weight, n_runs
    <cond>_consensus_regulons.gmt
and healthy_vs_disease_consensus.tsv comparing the two conditions' consensus regulons.

Consensus: the regulon is found in >= --min-frac of runs, and each target is kept if it is in the
TF's regulon in >= --min-frac of runs (counted over all runs). The TF itself is always kept.
Regulons with fewer than --min-targets consensus targets are dropped.

Run in the pyscenic env:
    python regulon_recurrence.py                 # 80%: >= 5 of 6 runs
    python regulon_recurrence.py --min-frac 0.5
    python regulon_recurrence.py --rundir bcc_ganier --conditions healthy bcc   # subset networks
With --rundir other than multi_seed, outputs go to <wdir>/<rundir>/recurrence/, all runs come from
that folder, and the comparison table is <cond1>_vs_<cond2>_consensus.tsv.
"""
import argparse
import glob
import os
import pickle
import re
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=UserWarning)
from ctxcore.genesig import Regulon  # noqa: E402


def load_runs(wdir, cond, rundir="multi_seed"):
    files = {"777": os.path.join(wdir, f"{cond}_regulons_tracks.pkl")} if rundir == "multi_seed" else {}
    # seed runs may sit in a subfolder of rundir (e.g. multi_seed/seed_runs/)
    for f in sorted(glob.glob(os.path.join(wdir, rundir, "**", f"{cond}_regulons_seed*.pkl"), recursive=True)):
        files[re.search(r"seed(\d+)\.pkl$", f).group(1)] = f
    runs = {}
    for seed, f in files.items():
        with open(f, "rb") as fh:
            runs[seed] = {r.transcription_factor: r for r in pickle.load(fh)}
    return runs


def recurrence(runs, min_frac, min_targets):
    n = len(runs)
    need = int(np.ceil(min_frac * n - 1e-9))
    rows = []
    for seed, regs in runs.items():
        for tf, r in regs.items():
            for g, w in r.gene2weight.items():
                rows.append((tf, g, seed, w))
    edges = pd.DataFrame(rows, columns=["TF", "target", "seed", "weight"])

    tg = (edges.groupby(["TF", "target"])
               .agg(n_runs=("seed", "nunique"), mean_weight=("weight", "mean"))
               .reset_index())
    tg["frac_runs"] = tg["n_runs"] / n
    tg["consensus"] = (tg["n_runs"] >= need) | (tg["TF"] == tg["target"])

    sizes = edges.groupby(["TF", "seed"]).size()
    reg = pd.DataFrame({
        "n_runs": edges.groupby("TF")["seed"].nunique(),
        "median_size": sizes.groupby("TF").median(),
        "min_size": sizes.groupby("TF").min(),
        "max_size": sizes.groupby("TF").max(),
    })
    reg["frac_runs"] = reg["n_runs"] / n
    reg["runs"] = edges.groupby("TF")["seed"].apply(lambda s: ",".join(sorted(set(s), key=int)))
    cons = tg[tg["consensus"] & (tg["TF"] != tg["target"])]
    reg["consensus_targets"] = cons.groupby("TF").size().reindex(reg.index, fill_value=0)
    reg["consensus"] = (reg["n_runs"] >= need) & (reg["consensus_targets"] >= min_targets)
    reg = reg.sort_values(["n_runs", "consensus_targets"], ascending=False)
    return reg, tg, need


def write_consensus(reg, tg, outstem):
    keep = reg.index[reg["consensus"]]
    c = tg[tg["consensus"] & tg["TF"].isin(keep)].copy()
    c["regulon"] = c["TF"] + "(+)"
    c = c.sort_values(["regulon", "mean_weight"], ascending=[True, False])
    c[["regulon", "TF", "target", "mean_weight", "n_runs"]].rename(columns={"mean_weight": "weight"}) \
        .to_csv(outstem + "_consensus_regulons_long.tsv", sep="\t", index=False)

    regulons = []
    for tf, d in c.groupby("TF"):
        g2w = dict(zip(d["target"], d["mean_weight"]))
        g2w[tf] = 1.0
        regulons.append(Regulon(name=f"{tf}(+)", gene2weight=g2w, transcription_factor=tf,
                                gene2occurrence={}, context=frozenset({"activating", "consensus"})))
    with open(outstem + "_consensus_regulons.pkl", "wb") as f:
        pickle.dump(regulons, f)
    with open(outstem + "_consensus_regulons.gmt", "w") as f:
        for r in regulons:
            f.write("\t".join([r.name, r.transcription_factor, *sorted(r.genes)]) + "\n")
    return {r.transcription_factor: set(r.genes) for r in regulons}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--wdir", default="/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas")
    p.add_argument("--min-frac", type=float, default=0.8)
    p.add_argument("--min-targets", type=int, default=10)
    p.add_argument("--rundir", default="multi_seed", help="folder with the seed runs, relative to --wdir")
    p.add_argument("--conditions", nargs=2, default=["healthy", "disease"])
    a = p.parse_args()
    outdir = os.path.join(a.wdir, a.rundir, "recurrence")
    os.makedirs(outdir, exist_ok=True)
    c1, c2 = a.conditions

    consensus = {}
    for cond in a.conditions:
        runs = load_runs(a.wdir, cond, a.rundir)
        reg, tg, need = recurrence(runs, a.min_frac, a.min_targets)
        stem = os.path.join(outdir, cond)
        reg.to_csv(stem + "_regulon_recurrence.tsv", sep="\t")
        tg.sort_values(["TF", "n_runs", "mean_weight"], ascending=[True, False, False]) \
            .to_csv(stem + "_target_recurrence.tsv", sep="\t", index=False)
        consensus[cond] = write_consensus(reg, tg, stem)
        print(f"{cond}: {len(runs)} runs (seeds {', '.join(runs)}), {len(reg)} TFs with a regulon in any run; "
              f"{(reg.n_runs >= need).sum()} in >= {need} runs; {reg.consensus.sum()} consensus regulons "
              f"(>= {a.min_targets} targets in >= {need} runs)")

    # consensus regulons of the two conditions compared
    rows = []
    for tf in sorted(set(consensus[c1]) | set(consensus[c2])):
        h, d = consensus[c1].get(tf, set()), consensus[c2].get(tf, set())
        h.discard(tf); d.discard(tf)
        rows.append({"TF": tf, f"in_{c1}": bool(h), f"in_{c2}": bool(d), f"n_{c1}": len(h), f"n_{c2}": len(d),
                     "n_shared": len(h & d), "jaccard": len(h & d) / len(h | d) if h | d else np.nan,
                     f"{c1}_only_targets": ",".join(sorted(h - d)),
                     f"{c2}_only_targets": ",".join(sorted(d - h)),
                     "shared_targets": ",".join(sorted(h & d))})
    cmp = pd.DataFrame(rows, columns=["TF", f"in_{c1}", f"in_{c2}", f"n_{c1}", f"n_{c2}", "n_shared", "jaccard",
                                      f"{c1}_only_targets", f"{c2}_only_targets", "shared_targets"])
    cmp.to_csv(os.path.join(outdir, f"{c1}_vs_{c2}_consensus.tsv"), sep="\t", index=False)
    i1, i2 = cmp[f"in_{c1}"].astype(bool), cmp[f"in_{c2}"].astype(bool)
    print(f"consensus regulons: {(i1 & i2).sum()} in both, {(i1 & ~i2).sum()} {c1} only, "
          f"{(~i1 & i2).sum()} {c2} only; outputs in {outdir}")


if __name__ == "__main__":
    main()
