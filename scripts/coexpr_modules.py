#!/usr/bin/env python
"""
Co-expression modules with ClusterONE, following the mr2mods workflow
(Gene_coexpression_MR: Pearson -> mutual rank -> exp decay edge weights -> ClusterONE),
vectorised with numpy so it runs on ~14k genes in minutes instead of days.

Two edge sources (one network per condition):

  mr   gene-gene Pearson correlation across metacells (from build_metacells.py).
       MR(a,b) = sqrt(rank of b in a's list x rank of a in b's list), ranks 1-based, self excluded
       (same as calc_mr_pcc.py, which ranks self at 0).
  grn  GRNBoost2 TF->target importance (no cisTarget pruning), averaged over all seed runs
       (an edge missing from a run counts as 0). MR(TF,target) = sqrt(rank of target among the
       TF's targets x rank of TF among the target's regulators), which puts TFs with very
       different importance scales on one footing.

  mr options: chrY, mitochondrial (MT-) and cytosolic ribosomal (RPL/RPS) genes are always
       dropped; --center study|sample subtracts each gene's mean within each study (GSE) or
       sample, so only variation within that group drives the correlations.

Both: weight = exp(-(MR - 1) / decay), edges with weight < 0.01 dropped
(same as create_network_and_modules.py), ClusterONE with default settings.

Output in <wdir>/coexpression/<source>[_center-<mode>]/, per condition and decay:
    <cond>_<source>_d<decay>.abc                     edge list given to ClusterONE
    <cond>_<source>_d<decay>.modules.csv             raw ClusterONE output
    <cond>_<source>_d<decay>.modules.txt             mr2mods format: module, quality, p, genes
    <cond>_<source>_d<decay>.modules_long.tsv        module, gene, is_TF, has_regulon
    <cond>_<source>_d<decay>.module_summary.tsv      size, quality, p, TFs, best-matching SCENIC regulon
Module names follow mr2mods: <H|D>_N<decay>M<number>.

Run in the coexpr env (needs java for ClusterONE):
    python coexpr_modules.py mr --center study
    python coexpr_modules.py mr --center sample
    python coexpr_modules.py grn

For a subset run, point --wdir at the subset folder (build_metacells.py --rundir wrote its
metacells there) and --regulons at that run's consensus regulons:
    python coexpr_modules.py mr --wdir <wdir>/bcc_ganier --conditions healthy bcc \\
        --regulons recurrence/{cond}_consensus_regulons_long.tsv --decays 25
"""
import argparse
import glob
import os
import subprocess
import time

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

CLUSTERONE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "mr2mods", "cluster_one-1.0.jar")
TF_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resources", "allTFs_hg38.txt")
MIN_WEIGHT = 0.01
CHRY_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resources",
                         "chrY_genes_GRCh38_ens108.txt")
RIBO_REGEX = r"RP[LS]\d+[AXYL]?\d*|RPLP\d|RPSA"


# ----------------------------------------------------------------------------- edges
def excluded_genes(genes):
    """chrY, mitochondrial and cytosolic ribosomal genes: donor sex / cell quality, not regulation."""
    chry = set(open(CHRY_FILE).read().split())
    is_mt = genes.str.startswith("MT-")
    is_ribo = genes.str.fullmatch(RIBO_REGEX)
    is_y = genes.isin(chry)
    print(f"  dropping {is_y.sum()} chrY, {is_mt.sum()} mitochondrial, {is_ribo.sum()} ribosomal genes",
          flush=True)
    return is_y | is_mt | is_ribo


def mr_edges_from_matrix(matrix_file, meta_file, center, min_frac, decays, min_group):
    X = pd.read_csv(matrix_file, sep="\t", index_col=0)
    X = X[~excluded_genes(X.index.to_series())]

    if center != "none":
        # per gene, subtract its mean across each group's metacells (group = study or sample);
        # groups with too few metacells carry no within-group signal and are dropped
        meta = pd.read_csv(meta_file).set_index("metacell").loc[X.columns]
        key = meta["GSE" if center == "study" else "sample"]
        size = key.map(key.value_counts())
        X = X.loc[:, (size >= min_group).to_numpy()]
        key = key[size >= min_group]
        print(f"  centring by {center}: {key.nunique()} groups with >= {min_group} metacells, "
              f"{X.shape[1]} metacells kept", flush=True)

    # expression filter on the uncentred values
    X = X[(X > 0).mean(axis=1) >= min_frac]
    if center != "none":
        X = X - X.T.groupby(key.to_numpy()).transform("mean").T.to_numpy()
    X = X[X.var(axis=1) > 0]
    genes = X.index.to_numpy()
    print(f"  {len(genes)} genes (detected in >= {min_frac:.0%} of {X.shape[1]} metacells)", flush=True)

    Z = X.to_numpy(np.float64)
    Z = (Z - Z.mean(axis=1, keepdims=True)) / Z.std(axis=1, keepdims=True)
    C = (Z @ Z.T) / Z.shape[1]
    del Z
    np.fill_diagonal(C, -np.inf)                       # self ranks last, i.e. excluded
    order = np.argsort(-C, axis=1, kind="stable")
    R = np.empty(C.shape, dtype=np.float64)
    np.put_along_axis(R, order, np.arange(1, C.shape[0] + 1, dtype=np.float64)[None, :], axis=1)
    del order
    MR = np.sqrt(R * R.T)
    del R

    out = {}
    for d in decays:
        max_mr = 1 + d * np.log(1 / MIN_WEIGHT)
        i, j = np.nonzero(np.triu(MR <= max_mr, k=1))
        out[d] = pd.DataFrame({"a": genes[i], "b": genes[j],
                               "weight": np.exp(-(MR[i, j] - 1) / d),
                               "pcc": C[i, j]})
    return out, set(genes)


def mr_edges_from_grn(adj_files, decays):
    runs = [pd.read_csv(f, sep="\t") for f in adj_files]
    adj = pd.concat(runs).groupby(["TF", "target"], as_index=False)["importance"].sum()
    adj["importance"] /= len(runs)
    print(f"  {len(runs)} runs, {len(adj)} TF-target pairs", flush=True)
    adj["r_tf"] = adj.groupby("TF")["importance"].rank(ascending=False, method="first")
    adj["r_tg"] = adj.groupby("target")["importance"].rank(ascending=False, method="first")
    adj["mr"] = np.sqrt(adj["r_tf"] * adj["r_tg"])
    out = {}
    for d in decays:
        e = adj[adj["mr"] <= 1 + d * np.log(1 / MIN_WEIGHT)].copy()
        e["weight"] = np.exp(-(e["mr"] - 1) / d)
        # undirected for ClusterONE: TF pairs that point both ways keep the stronger edge
        e["a"] = e[["TF", "target"]].min(axis=1)
        e["b"] = e[["TF", "target"]].max(axis=1)
        e = e.sort_values("weight", ascending=False).drop_duplicates(["a", "b"])
        out[d] = e[["a", "b", "weight", "importance"]]
    return out, set(adj["TF"]) | set(adj["target"])


# ----------------------------------------------------------------------------- modules
def run_clusterone(edges, stem):
    abc = stem + ".abc"
    edges[["a", "b", "weight"]].to_csv(abc, sep="\t", header=False, index=False)
    with open(stem + ".modules.csv", "w") as fo:
        res = subprocess.run(["java", "-Xmx32g", "-jar", CLUSTERONE, abc, "--output-format", "csv"],
                             stdout=fo, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:  # stderr is only a progress bar unless something went wrong
        raise RuntimeError(f"ClusterONE failed on {abc}:\n{res.stderr[-2000:]}")
    m = pd.read_csv(stem + ".modules.csv")
    m["genes"] = m["Members"].str.split()
    return m


def annotate(m, prefix, d, stem, universe, regulons, all_tfs, max_p):
    m["module"] = [f"{prefix}_N{d:03d}M{int(c):05d}" for c in m["Cluster"]]
    m = m[m["P-value"] <= max_p].copy()

    with open(stem + ".modules.txt", "w") as fo:   # same layout as mr2mods
        for _, r in m.iterrows():
            fo.write(f"{r.module}\t{r.Quality}\t{r['P-value']}\t{' '.join(r.genes)}\n")

    reg_tfs = set(regulons)
    long = m[["module", "genes"]].explode("genes").rename(columns={"genes": "gene"})
    long["is_TF"] = long["gene"].isin(all_tfs)
    long["has_regulon"] = long["gene"].isin(reg_tfs)
    long.to_csv(stem + ".modules_long.tsv", sep="\t", index=False)

    # best-matching SCENIC regulon per module (hypergeometric over genes in the network)
    N = len(universe)
    reg_sets = {r: set(g) & universe for r, g in regulons.items()}
    rows = []
    for _, r in m.iterrows():
        gs = set(r.genes)
        best = None
        for reg, rs in reg_sets.items():
            k = len(gs & rs)
            if k == 0:
                continue
            p = hypergeom.sf(k - 1, N, len(rs), len(gs))
            if best is None or p < best[1]:
                best = (reg, p, k, k / len(gs | rs))
        tfs = sorted(g for g in gs if g in all_tfs)
        rows.append(dict(module=r.module, size=r.Size, density=r.Density, quality=r.Quality,
                         pval=r["P-value"], n_TF=len(tfs),
                         regulon_TFs_in_module=",".join(sorted(gs & reg_tfs)),
                         best_regulon=best[0] if best else "", best_regulon_overlap=best[2] if best else 0,
                         best_regulon_jaccard=best[3] if best else 0.0,
                         best_regulon_p=best[1] if best else 1.0,
                         TFs=",".join(tfs), genes=",".join(sorted(gs))))
    s = pd.DataFrame(rows)
    s.to_csv(stem + ".module_summary.tsv", sep="\t", index=False)
    return s


# ----------------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("source", choices=["mr", "grn"])
    p.add_argument("--wdir", default="/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas")
    p.add_argument("--conditions", nargs="+", default=["healthy", "disease"])
    p.add_argument("--decays", type=int, nargs="+", default=[5, 25])
    p.add_argument("--min-frac", type=float, default=0.05,
                   help="mr: keep genes detected in at least this fraction of metacells")
    p.add_argument("--max-p", type=float, default=0.05, help="keep ClusterONE modules with p <= this")
    p.add_argument("--center", choices=["none", "study", "sample"], default="none",
                   help="mr: per gene, subtract its mean within each study (GSE) or sample before correlating")
    p.add_argument("--min-group", type=int, default=3,
                   help="mr with --center: drop studies/samples with fewer metacells than this")
    p.add_argument("--regulons", default="{cond}_regulons_long.tsv",
                   help="regulons used only to annotate modules; path under --wdir, {cond} is the "
                        "condition. For a subset run: recurrence/{cond}_consensus_regulons_long.tsv")
    a = p.parse_args()

    run_name = a.source if a.source == "grn" or a.center == "none" else f"{a.source}_center-{a.center}"
    outdir = os.path.join(a.wdir, "coexpression", run_name)
    os.makedirs(outdir, exist_ok=True)
    all_tfs = set(open(TF_FILE).read().split())

    for cond in a.conditions:
        t0 = time.time()
        print(f"{cond} ({a.source}) ...", flush=True)
        if a.source == "mr":
            edges, universe = mr_edges_from_matrix(
                os.path.join(a.wdir, "coexpression", f"{cond}_metacells.matrix"),
                os.path.join(a.wdir, "coexpression", f"{cond}_metacells_meta.csv"),
                a.center, a.min_frac, a.decays, a.min_group)
        else:
            adj_files = [os.path.join(a.wdir, f"{cond}_adj.tsv")] + sorted(
                glob.glob(os.path.join(a.wdir, "multi_seed", f"{cond}_adj_seed*.tsv")))
            edges, universe = mr_edges_from_grn(adj_files, a.decays)

        reg = pd.read_csv(os.path.join(a.wdir, a.regulons.format(cond=cond)), sep="\t")
        regulons = reg.groupby("TF")["target"].apply(list).to_dict()

        for d in a.decays:
            stem = os.path.join(outdir, f"{cond}_{run_name}_d{d:03d}")
            e = edges[d]
            m = run_clusterone(e, stem)
            s = annotate(m, cond[0].upper(), d, stem, universe, regulons, all_tfs, a.max_p)
            print(f"  decay {d}: {len(e)} edges, {len(m)} ClusterONE modules, {len(s)} with p <= {a.max_p} "
                  f"(median size {s['size'].median() if len(s) else 0:.0f}); {(time.time() - t0) / 60:.1f} min",
                  flush=True)


if __name__ == "__main__":
    main()
