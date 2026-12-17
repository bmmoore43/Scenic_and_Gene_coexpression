#!/usr/bin/env python
"""
Repeat GRNBoost2 + cisTarget pruning with different seeds, for regulon recurrence analysis.

Same cells (<cond>_grn_cells.txt), genes (grn_genes.txt), TF list and pruning settings as
skin_disease_atlas_scenic.ipynb; only the GRNBoost2 seed changes. The notebook's run
(seed 777) is the first run; this script adds the others.

Per seed, in <wdir>/multi_seed/:
    <cond>_adj_seed<seed>.tsv
    <cond>_reg_tracks_seed<seed>.csv
    <cond>_regulons_seed<seed>.pkl
A seed whose regulon pickle already exists is skipped, so the script can be restarted.

Run in the pyscenic env, one condition per process:
    python multi_seed_grn.py --condition healthy --seeds 101 102 103 104 105 --workers 20
"""
import argparse
import os
import pickle
import time
import warnings

import anndata as ad
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=UserWarning)
from arboreto.algo import grnboost2  # noqa: E402
from ctxcore.rnkdb import FeatherRankingDatabase as RankingDatabase  # noqa: E402
from dask.diagnostics import ProgressBar  # noqa: E402
from dask.distributed import Client, LocalCluster  # noqa: E402
from pyscenic.prune import df2regulons, prune2df  # noqa: E402
from pyscenic.utils import modules_from_adjacencies  # noqa: E402

REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
TF_FILE = os.path.join(REPO, "resources", "allTFs_hg38.txt")
DB = os.path.join(REPO, "databases", "chipseq", "encode_20190621__ChIP_seq_transcription_factor."
                  "hg38__refseq-r80__10kb_up_and_down_tss.max.genes_vs_tracks.rankings.feather")
TRACKS = os.path.join(REPO, "databases", "track2tf", "encode_project_20190621__ChIP-seq_transcription_"
                      "factor.homo_sapiens.hg38.bigwig_signal_pvalue.track_to_tf_in_motif_to_tf_format.tsv")


def load_expression(wdir, cond, gene_names):
    """Dense cells x genes matrix for the condition's GRN cells, cached as .npy after the first read."""
    cache = os.path.join(wdir, "multi_seed", f"{cond}_grn_expr.npy")
    cells = pd.read_csv(os.path.join(wdir, f"{cond}_grn_cells.txt"), header=None)[0].tolist()
    if os.path.exists(cache):
        return pd.DataFrame(np.load(cache), index=cells, columns=gene_names)
    adata = ad.read_h5ad(os.path.join(wdir, "adata_webportal.h5ad"), backed="r")
    rows = adata.obs_names.get_indexer(cells)
    cols = adata.var_names.get_indexer(gene_names)
    assert (rows >= 0).all() and (cols >= 0).all()
    order = np.argsort(rows)  # h5py needs increasing indices
    X = np.empty((len(cells), len(cols)), dtype=np.float32)
    X[order] = adata.X[rows[order]][:, cols].toarray().astype(np.float32)
    np.save(cache, X)
    return pd.DataFrame(X, index=cells, columns=gene_names)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--wdir", default="/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas")
    p.add_argument("--condition", required=True, choices=["healthy", "disease"])
    p.add_argument("--seeds", type=int, nargs="+", required=True)
    p.add_argument("--workers", type=int, default=20)
    a = p.parse_args()

    outdir = os.path.join(a.wdir, "multi_seed")
    os.makedirs(outdir, exist_ok=True)
    gene_names = pd.read_csv(os.path.join(a.wdir, "grn_genes.txt"), header=None)[0].tolist()
    tfs = [t for t in open(TF_FILE).read().split() if t in set(gene_names)]
    ex_df = load_expression(a.wdir, a.condition, gene_names)
    print(f"{a.condition}: {ex_df.shape[0]} cells x {ex_df.shape[1]} genes, {len(tfs)} TFs", flush=True)
    dbs = [RankingDatabase(fname=DB, name=os.path.splitext(os.path.basename(DB))[0])]

    for seed in a.seeds:
        stem = os.path.join(outdir, f"{a.condition}_%s_seed{seed}")
        if os.path.exists(stem % "regulons" + ".pkl"):
            print(f"seed {seed}: done already, skipping", flush=True)
            continue
        t0 = time.time()

        adj_file = stem % "adj" + ".tsv"
        if os.path.exists(adj_file):
            adj = pd.read_csv(adj_file, sep="\t")
        else:
            cluster = LocalCluster(n_workers=a.workers, threads_per_worker=1, dashboard_address=None)
            client = Client(cluster)
            adj = grnboost2(ex_df.to_numpy(), gene_names=gene_names, tf_names=tfs,
                            client_or_address=client, seed=seed, verbose=False)
            client.close(); cluster.close()
            adj.to_csv(adj_file, sep="\t", index=False)
        print(f"seed {seed}: {len(adj)} adjacencies ({(time.time() - t0) / 60:.0f} min)", flush=True)

        modules = list(modules_from_adjacencies(adj, ex_df))
        with ProgressBar():
            reg_df = prune2df(dbs, modules, TRACKS,
                              client_or_address="custom_multiprocessing", num_workers=a.workers)
        reg_df.to_csv(stem % "reg_tracks" + ".csv")
        regulons = df2regulons(reg_df)
        with open(stem % "regulons" + ".pkl", "wb") as f:
            pickle.dump(regulons, f)
        print(f"seed {seed}: {len(modules)} modules -> {len(regulons)} regulons "
              f"({(time.time() - t0) / 60:.0f} min total)", flush=True)


if __name__ == "__main__":
    main()
