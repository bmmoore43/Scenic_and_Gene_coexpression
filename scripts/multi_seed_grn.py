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

Subset networks (e.g. one study, one disease): give --study and/or --status and a new --outdir.
The cells are selected from the AnnData (lesional cells only unless --status Healthy; cells with
no cell type dropped), written to <outdir>/<condition>_grn_cells.txt, and genes from grn_genes.txt
detected in fewer than --min-gene-cells of them are dropped (<condition>_grn_genes.txt). There is
no notebook run for a subset, so include 777 in --seeds to get 6 runs. --match-to <condition>
subsamples this subset to the same number of cells per cell type as another subset (all cells of a
type if it has fewer), so the two networks have the same size and composition:
    python multi_seed_grn.py --condition bcc --study Ganier --status BCC --outdir bcc_ganier \
        --seeds 777 101 102 103 104 105
    python multi_seed_grn.py --condition healthy --study Ganier --status Healthy --outdir bcc_ganier \
        --match-to bcc --seeds 777 101 102 103 104 105
Then: python regulon_recurrence.py --rundir bcc_ganier --conditions healthy bcc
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


CELLTYPE_COL = "celltype_skinspecific_nomenclature"


def select_subset(wdir, outdir, cond, study, status, match_to, seed):
    """Pick the subset's cells from the AnnData and write <outdir>/<cond>_grn_cells.txt."""
    obs = ad.read_h5ad(os.path.join(wdir, "adata_webportal.h5ad"), backed="r").obs
    ok = obs[CELLTYPE_COL].notna()
    if study:
        ok &= obs["GSE"].isin(study)
    if status:
        ok &= obs["Patient_status"].isin(status)
    if not status or status != ["Healthy"]:
        ok &= (obs["Patient_status"] == "Healthy") | (obs["lesional_vs_nonlesional"] == "Lesional")
    sel = obs.loc[ok.to_numpy(), [CELLTYPE_COL]]
    if match_to:
        ref = pd.read_csv(os.path.join(outdir, f"{match_to}_grn_cells.txt"), header=None)[0]
        want = obs.loc[ref, CELLTYPE_COL].value_counts()
        rng = np.random.default_rng(seed)
        keep = []
        for ct, d in sel.groupby(CELLTYPE_COL, observed=True):
            n = int(want.get(ct, 0))
            keep += list(d.index if len(d) <= n else rng.choice(d.index, n, replace=False))
        sel = sel.loc[sorted(keep, key=obs.index.get_loc)]
    print(f"{cond}: {len(sel)} cells selected\n" + sel[CELLTYPE_COL].value_counts().to_string(), flush=True)
    sel.index.to_series().to_csv(os.path.join(outdir, f"{cond}_grn_cells.txt"), header=False, index=False)


def load_expression(wdir, outdir, cond, gene_names, cells_file, min_gene_cells):
    """Dense cells x genes matrix for the condition's GRN cells, cached as .npy after the first read.
    With min_gene_cells > 0, genes detected in fewer cells are dropped (list cached alongside)."""
    cache = os.path.join(outdir, f"{cond}_grn_expr.npy")
    genes_file = os.path.join(outdir, f"{cond}_grn_genes.txt")
    cells = pd.read_csv(cells_file, header=None)[0].tolist()
    if os.path.exists(cache):
        if min_gene_cells > 0:
            gene_names = pd.read_csv(genes_file, header=None)[0].tolist()
        return pd.DataFrame(np.load(cache), index=cells, columns=gene_names)
    adata = ad.read_h5ad(os.path.join(wdir, "adata_webportal.h5ad"), backed="r")
    rows = adata.obs_names.get_indexer(cells)
    cols = adata.var_names.get_indexer(gene_names)
    assert (rows >= 0).all() and (cols >= 0).all()
    order = np.argsort(rows)  # h5py needs increasing indices
    X = np.empty((len(cells), len(cols)), dtype=np.float32)
    X[order] = adata.X[rows[order]][:, cols].toarray().astype(np.float32)
    if min_gene_cells > 0:
        keep = (X > 0).sum(axis=0) >= min_gene_cells
        X, gene_names = X[:, keep], [g for g, k in zip(gene_names, keep) if k]
        pd.Series(gene_names).to_csv(genes_file, header=False, index=False)
    np.save(cache, X)
    return pd.DataFrame(X, index=cells, columns=gene_names)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--wdir", default="/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas")
    p.add_argument("--condition", required=True,
                   help="healthy or disease (the notebook's cells), or a name for a subset")
    p.add_argument("--seeds", type=int, nargs="+", required=True)
    p.add_argument("--workers", type=int, default=20)
    p.add_argument("--outdir", default="multi_seed", help="relative to --wdir")
    p.add_argument("--study", nargs="+", help="subset: GSE value(s)")
    p.add_argument("--status", nargs="+", help="subset: Patient_status value(s)")
    p.add_argument("--match-to", help="subset: match cells per cell type to this condition in --outdir")
    p.add_argument("--min-gene-cells", type=int, default=10,
                   help="subset: drop genes detected in fewer cells")
    p.add_argument("--subsample-seed", type=int, default=0)
    a = p.parse_args()

    outdir = os.path.join(a.wdir, a.outdir)
    os.makedirs(outdir, exist_ok=True)
    subset = bool(a.study or a.status)
    if subset:
        assert a.outdir != "multi_seed", "give subsets their own --outdir"
        cells_file = os.path.join(outdir, f"{a.condition}_grn_cells.txt")
        if not os.path.exists(cells_file):
            select_subset(a.wdir, outdir, a.condition, a.study, a.status, a.match_to, a.subsample_seed)
    else:
        assert a.condition in ("healthy", "disease"), "unknown condition: give --study/--status for a subset"
        cells_file = os.path.join(a.wdir, f"{a.condition}_grn_cells.txt")
    gene_names = pd.read_csv(os.path.join(a.wdir, "grn_genes.txt"), header=None)[0].tolist()
    ex_df = load_expression(a.wdir, outdir, a.condition, gene_names, cells_file,
                            a.min_gene_cells if subset else 0)
    gene_names = ex_df.columns.tolist()
    tfs = [t for t in open(TF_FILE).read().split() if t in set(gene_names)]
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
