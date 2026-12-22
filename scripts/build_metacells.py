#!/usr/bin/env python
"""
Build metacells for gene-gene co-expression, one matrix per condition.

Cells are grouped by condition x sample x cell type (same healthy / lesional-disease cells
and the same sample parsing as compare_regulons_by_celltype.py). Within each group, cells are
k-means clustered in the existing scVI latent space (obsm["X_scvi"]) into groups of about
--cells-per-metacell cells. Raw counts (layers["counts"]) are summed per metacell, scaled to
10,000 counts per metacell and log1p transformed. Groups smaller than --min-cells are dropped.

Genes: grn_genes.txt (the genes SCENIC used), so modules and regulons are directly comparable.

Output in <wdir>/coexpression/:
    <cond>_metacells.matrix     genes x metacells, tab-separated (mr2mods .matrix format)
    <cond>_metacells_meta.csv   metacell -> condition, sample, GSE, cell type, n_cells

Run in the pyscenic env:
    python build_metacells.py

Subset networks (--rundir): instead of deriving healthy/lesional-disease cells from the
AnnData, take each condition's cells and genes from the subset run that multi_seed_grn.py
wrote, so the modules match that run's regulons exactly. Output goes to
<wdir>/<rundir>/coexpression/. A subset has far fewer cells, so use a smaller
--cells-per-metacell to keep enough metacells for the correlations:
    python build_metacells.py --rundir bcc_ganier --conditions healthy bcc \
        --cells-per-metacell 12 --min-cells 8
"""
import argparse
import os
import warnings

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import sparse_dataset
from sklearn.cluster import KMeans

warnings.filterwarnings("ignore", category=UserWarning)
from compare_regulons_by_celltype import CELLTYPE_COL, sample_from_cell  # noqa: E402

SEED = 777


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--wdir", default="/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas")
    p.add_argument("--conditions", nargs="+", default=["healthy", "disease"])
    p.add_argument("--rundir", help="subset run folder under --wdir holding <cond>_grn_cells.txt "
                                    "(and optionally <cond>_grn_genes.txt); output goes to "
                                    "<rundir>/coexpression/")
    p.add_argument("--cells-per-metacell", type=int, default=30)
    p.add_argument("--min-cells", type=int, default=15)
    p.add_argument("--chunk", type=int, default=20000)
    a = p.parse_args()
    rundir = os.path.join(a.wdir, a.rundir) if a.rundir else a.wdir
    outdir = os.path.join(rundir, "coexpression")
    os.makedirs(outdir, exist_ok=True)
    h5 = os.path.join(a.wdir, "adata_webportal.h5ad")

    print("Reading obs / scVI embedding ...", flush=True)
    adata = ad.read_h5ad(h5, backed="r")
    obs = adata.obs
    scvi = np.asarray(adata.obsm["X_scvi"])

    # genes: the subset run's own list per condition when there is one, else grn_genes.txt
    def gene_list(cond_name):
        f = os.path.join(rundir, f"{cond_name}_grn_genes.txt")
        if not (a.rundir and os.path.exists(f)):
            f = os.path.join(a.wdir, "grn_genes.txt")
        return pd.read_csv(f, header=None)[0].tolist()

    genes_of = {c: gene_list(c) for c in a.conditions}
    gene_names = sorted(set().union(*genes_of.values()))  # counts are summed over the union
    gene_idx = adata.var_names.get_indexer(gene_names)
    assert (gene_idx >= 0).all()
    gene_pos = {g: i for i, g in enumerate(gene_names)}

    if a.rundir:
        # take each condition's cells from the subset run, so they match its regulons exactly
        cond = pd.Series("", index=obs.index)
        for c in a.conditions:
            cells = pd.read_csv(os.path.join(rundir, f"{c}_grn_cells.txt"), header=None)[0]
            missing = len(cells) - obs.index.isin(cells).sum()
            assert missing == 0, f"{c}: {missing} cells not in the AnnData"
            cond[obs.index.isin(cells)] = c
    else:
        status, lesion = obs["Patient_status"], obs["lesional_vs_nonlesional"]
        cond = pd.Series(np.select([status == "Healthy",
                                    (status != "Healthy") & (lesion == "Lesional")],
                                   ["healthy", "disease"], default=""), index=obs.index)
        cond[~cond.isin(a.conditions)] = ""
    keep = (cond != "") & obs[CELLTYPE_COL].notna()
    meta = pd.DataFrame({"condition": cond[keep],
                         "GSE": obs.loc[keep, "GSE"].astype(str),
                         "celltype": obs.loc[keep, CELLTYPE_COL].astype(str)})
    meta["sample"] = meta["GSE"] + ":" + [sample_from_cell(c) for c in meta.index]
    meta["row"] = np.flatnonzero(keep.to_numpy())

    # assign cells to metacells
    print("Clustering cells into metacells ...", flush=True)
    mc_of_row = np.full(adata.n_obs, -1, dtype=np.int64)
    mc_rows = []
    for (c, s, ct), g in meta.groupby(["condition", "sample", "celltype"], sort=True):
        if len(g) < a.min_cells:
            continue
        k = max(1, round(len(g) / a.cells_per_metacell))
        labels = (np.zeros(len(g), dtype=int) if k == 1 else
                  KMeans(n_clusters=k, n_init=3, random_state=SEED).fit_predict(scvi[g["row"].to_numpy()]))
        for lab in range(k):
            rows = g["row"].to_numpy()[labels == lab]
            mc_of_row[rows] = len(mc_rows)
            mc_rows.append(dict(metacell=f"{c[0].upper()}MC{len(mc_rows):05d}", condition=c, sample=s,
                                GSE=g["GSE"].iloc[0], celltype=ct, n_cells=len(rows)))
    mcs = pd.DataFrame(mc_rows)
    print(mcs.groupby("condition")["n_cells"].agg(["size", "sum", "median"]).rename(
        columns={"size": "metacells", "sum": "cells", "median": "median_cells"}), flush=True)

    # sum raw counts per metacell, reading the backed counts layer in row chunks
    print("Summing counts ...", flush=True)
    sums = np.zeros((len(mcs), len(gene_names)))
    libsize = np.zeros(len(mcs))
    with h5py.File(h5, "r") as f:
        counts = sparse_dataset(f["layers/counts"])
        for start in range(0, adata.n_obs, a.chunk):
            stop = min(start + a.chunk, adata.n_obs)
            mc = mc_of_row[start:stop]
            sel = np.flatnonzero(mc >= 0)
            if len(sel) == 0:
                continue
            X = counts[start:stop][sel]
            A = sp.csr_matrix((np.ones(len(sel)), (mc[sel], np.arange(len(sel)))),
                              shape=(len(mcs), len(sel)))
            libsize += np.asarray(A @ X.sum(axis=1)).ravel()
            sums += (A @ X[:, gene_idx]).toarray()
            print(f"  {stop}/{adata.n_obs} rows", flush=True)

    logexp = np.log1p(sums / libsize[:, None] * 1e4)
    for c, g in mcs.groupby("condition"):
        cols = [gene_pos[x] for x in genes_of[c]]  # back to this condition's own gene list
        mat = pd.DataFrame(logexp[np.ix_(g.index, cols)].T, index=genes_of[c], columns=g["metacell"])
        mat.index.name = "gene"
        mat.to_csv(os.path.join(outdir, f"{c}_metacells.matrix"), sep="\t", float_format="%.4f")
        g.to_csv(os.path.join(outdir, f"{c}_metacells_meta.csv"), index=False)
        print(f"{c}: {mat.shape[0]} genes x {mat.shape[1]} metacells written", flush=True)


if __name__ == "__main__":
    main()
