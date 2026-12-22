#!/usr/bin/env python
"""
Compare SCENIC regulon activity between healthy and lesional disease skin, per cell type.

Follows skin_disease_atlas_scenic.ipynb, which built one regulon set per condition.
The AUCell files from that notebook score each condition with its own regulons, so a
regulon such as STAT1(+) has different target genes in each file and the two cannot be
compared directly. This script:

  1. Rescores every healthy and lesional cell with ONE common regulon set: the union of the
     healthy and disease regulons, each tagged with the network it came from
     ("STAT1(+)|healthy", "STAT1(+)|disease"). It uses the same genes, AUCell settings and
     seed as the notebook. The result is cached, so later runs skip this step.
  2. Differential activity: averages AUC per (sample, cell type) (pseudobulk), then runs a
     Mann-Whitney U test of healthy vs disease samples for each regulon x cell type, with
     BH FDR. Cells from one sample are not independent, so tests between samples avoid the
     inflated p-values that tests between cells give.
  3. RSS (regulon specificity score, Suo et al. 2018) per cell type, computed separately in
     each condition on a subsample balanced by cell type, and the change (disease - healthy).

Run in the pyscenic conda env:
    conda activate pyscenic
    python compare_regulons_by_celltype.py                         # all lesional diseases
    python compare_regulons_by_celltype.py --disease Psoriasis     # one disease vs healthy
    python compare_regulons_by_celltype.py --within-study          # only studies with both conditions;
                                                                   # also writes the study-adjusted test
    python compare_regulons_by_celltype.py --regulons consensus    # consensus regulons across seeds
    python compare_regulons_by_celltype.py --regulons matched      # consensus targets confirmed by
                                                                   # co-expression modules

For a subset run (multi_seed_grn.py --outdir), --rundir points at the run folder and --sources
names its two networks. The cells come from that run's own <src>_grn_cells.txt, so the comparison
covers exactly the cells the networks were built on, and the AUC cache is kept in the run folder:
    python compare_regulons_by_celltype.py --rundir bcc_ganier --sources healthy bcc \
        --regulons matched --match-run none_d025
Outputs still use the labels healthy / disease for the first and second network.

Sample IDs: obs has no donor/sample column, so the sample is taken from the cell name
(barcode removed, e.g. "ACGT..._GSM7157930" -> "GSM7157930") and prefixed with GSE.
Check samples_by_study.csv in the output to confirm this parsing looks right.
"""
import argparse
import os
import pickle
import re
import time
import warnings

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

warnings.filterwarnings("ignore", category=UserWarning, module="ctxcore")
from pyscenic.aucell import aucell  # noqa: E402

CELLTYPE_COL = "celltype_skinspecific_nomenclature"
SOURCES = ["healthy", "disease"]  # the two networks compared; set from --sources in main()
CONDITIONS = ["healthy", "disease"]  # the condition labels in meta, whatever the networks are called
SEED = 777


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--wdir", default="/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas")
    p.add_argument("--regulons", choices=["single", "consensus", "matched"], default="single",
                   help="single: the notebook's run (<cond>_regulons_tracks.pkl); consensus: "
                        "multi_seed/recurrence/<cond>_consensus_regulons.pkl from regulon_recurrence.py; "
                        "matched: each consensus regulon cut to the TF plus its targets that lie in its "
                        "best-matching co-expression modules (plot_regulon_modules.R); regulons with no "
                        "matching module are dropped")
    p.add_argument("--rundir", default="multi_seed",
                   help="run folder under --wdir holding recurrence/ (consensus regulons and module "
                        "match tables). A subset run (e.g. bcc_ganier) also restricts the cells to "
                        "its own <src>_grn_cells.txt, so the comparison uses exactly the cells its "
                        "networks were built on.")
    p.add_argument("--sources", nargs=2, default=["healthy", "disease"],
                   metavar=("BASELINE", "CONDITION"),
                   help="the two networks to compare, as named in the run folder, e.g. healthy bcc. "
                        "The first is the baseline; outputs still label them healthy / disease.")
    p.add_argument("--match-run", default="study_d025",
                   help="matched: which <cond>_regulon_module_matches_<run>.tsv to use")
    p.add_argument("--match-top", type=int, default=2,
                   help="matched: use the overlap genes of this many best modules per regulon")
    p.add_argument("--adata", default="adata_webportal.h5ad", help="relative to --wdir")
    p.add_argument("--outdir", default=None, help="default: <wdir>/regulon_celltype_compare_<timestamp>")
    p.add_argument("--disease", nargs="+", default=None,
                   help="Patient_status value(s) to use as disease (default: all lesional disease)")
    p.add_argument("--within-study", action="store_true",
                   help="keep only GSE studies that have both healthy and disease samples")
    p.add_argument("--min-cells", type=int, default=20,
                   help="minimum cells for a (sample, cell type) pseudobulk to count")
    p.add_argument("--min-samples", type=int, default=3,
                   help="minimum samples per condition to test a cell type")
    p.add_argument("--rss-cells-per-type", type=int, default=2000,
                   help="cells per cell type per condition for RSS (0 = all cells)")
    p.add_argument("--fdr", type=float, default=0.05)
    p.add_argument("--num-workers", type=int, default=20)
    p.add_argument("--chunk", type=int, default=25000)
    return p.parse_args()


# ----------------------------------------------------------------------------- scoring
AUC_CACHE = {"single": "common_aucell_tracks.csv", "consensus": "consensus_aucell_tracks.csv",
             "matched": "matched_{run}_top{top}_aucell_tracks.csv"}


def regulon_file(wdir, rundir, kind, src):
    if kind == "single":
        return os.path.join(wdir, f"{src}_regulons_tracks.pkl")
    return os.path.join(wdir, rundir, "recurrence", f"{src}_consensus_regulons.pkl")


def matches_file(wdir, rundir, src, run):
    return os.path.join(wdir, rundir, "recurrence", "plots",
                        f"{src}_regulon_module_matches_{run}.tsv")


def load_matched_regulons(wdir, rundir, run, top):
    """Consensus regulons cut to the TF + the targets shared with their best-matching modules."""
    regs = []
    for src in SOURCES:
        with open(regulon_file(wdir, rundir, "consensus", src), "rb") as f:
            cons = {r.transcription_factor: r for r in pickle.load(f)}
        m = pd.read_csv(matches_file(wdir, rundir, src, run), sep="\t")
        best = m.sort_values("p").groupby("TF").head(top)
        for tf, d in best.groupby("TF"):
            keep = set(",".join(d.overlap_genes).split(",")) | {tf}
            r = cons[tf]
            regs.append(r.copy(name=f"{r.name}|{src}",
                               gene2weight={g: w for g, w in r.gene2weight.items() if g in keep}))
        print(f"  {src}: {len(best.TF.unique())} of {len(cons)} consensus regulons have a matching module: "
              + ", ".join(f"{r.transcription_factor} {len(r.gene2weight)}" for r in regs if r.name.endswith(src)))
    return regs


def load_common_regulons(wdir, rundir, kind, run=None, top=None):
    if kind == "matched":
        return load_matched_regulons(wdir, rundir, run, top)
    regs = []
    for src in SOURCES:
        with open(regulon_file(wdir, rundir, kind, src), "rb") as f:
            regs += [r.rename(f"{r.name}|{src}") for r in pickle.load(f)]
    return regs


def score_common_regulons(adata, keep, gene_names, regs, chunk, num_workers):
    """AUCell on all kept cells, reading the backed matrix in contiguous row blocks."""
    gene_idx = adata.var_names.get_indexer(gene_names)
    assert (gene_idx >= 0).all(), "grn_genes.txt has genes missing from the AnnData"
    parts = []
    n = adata.n_obs
    for start in range(0, n, chunk):
        stop = min(start + chunk, n)
        sel = np.flatnonzero(keep[start:stop])
        if len(sel) == 0:
            continue
        X = adata.X[start:stop][sel][:, gene_idx]
        df = pd.DataFrame(X.toarray().astype(np.float32),
                          index=adata.obs_names[start:stop][sel], columns=gene_names)
        parts.append(aucell(df, regs, seed=SEED, num_workers=num_workers))
        print(f"  AUCell: {stop}/{n} rows read", flush=True)
    return pd.concat(parts)


# ----------------------------------------------------------------------------- metadata
BARCODE = re.compile(r"(^|_)[ACGTN]{12,16}(?=_|$)")


def sample_from_cell(name):
    s = BARCODE.sub("", name, count=1).strip("_")
    return re.sub(r"_\d+$", "", s)  # drop make_unique-style "_1" suffixes


def cell_metadata(obs, cells, condition=None):
    meta = obs.loc[cells, ["GSE", "Patient_status", "lesional_vs_nonlesional", CELLTYPE_COL]].copy()
    unlabeled = meta[CELLTYPE_COL].isna()
    if unlabeled.any():  # also left out of the notebook's per-cell-type GRN subsample
        print(f"Dropping {unlabeled.sum()} cells with no {CELLTYPE_COL}")
        meta = meta[~unlabeled]
    if condition is not None:  # subset run: the networks' own cell lists decide
        meta = meta[meta.index.isin(condition.index)]
        meta["condition"] = condition.reindex(meta.index).to_numpy()
    else:
        meta["condition"] = np.where(meta["Patient_status"] == "Healthy", "healthy", "disease")
    meta["sample"] = meta["GSE"].astype(str) + ":" + [sample_from_cell(c) for c in meta.index]
    meta["celltype"] = meta[CELLTYPE_COL].astype(str)
    return meta[["condition", "sample", "GSE", "Patient_status", "celltype"]]


# ----------------------------------------------------------------------------- analysis
def differential_activity(auc, meta, min_cells, min_samples):
    df = auc.join(meta[["condition", "sample", "celltype"]])
    g = df.groupby(["condition", "sample", "celltype"], observed=True)
    pb = g[auc.columns.tolist()].mean()
    pb["n_cells"] = g.size()
    pb = pb[pb["n_cells"] >= min_cells].reset_index()

    rows = []
    for ct, d in pb.groupby("celltype"):
        h, dz = d[d.condition == "healthy"], d[d.condition == "disease"]
        if len(h) < min_samples or len(dz) < min_samples:
            print(f"  skip {ct}: {len(h)} healthy / {len(dz)} disease samples with >= {min_cells} cells")
            continue
        for reg in auc.columns:
            p = mannwhitneyu(dz[reg], h[reg], alternative="two-sided").pvalue
            mh, md = h[reg].mean(), dz[reg].mean()
            rows.append(dict(celltype=ct, regulon=reg, network=reg.split("|")[1],
                             tf=reg.split("|")[0], n_healthy=len(h), n_disease=len(dz),
                             mean_auc_healthy=mh, mean_auc_disease=md, delta_auc=md - mh,
                             log2fc=np.log2((md + 1e-4) / (mh + 1e-4)), pval=p))
    res = pd.DataFrame(rows)
    res["fdr"] = multipletests(res["pval"], method="fdr_bh")[1]
    return pb, res.sort_values("pval")


def study_adjusted(pb, regs, min_samples):
    """Per regulon x cell type: OLS AUC ~ condition + study on the pseudobulk, so the disease effect is
    estimated within studies. coef = disease - healthy after adjustment; p from its t-test; BH FDR."""
    import statsmodels.formula.api as smf
    pb = pb.assign(GSE=pb["sample"].str.split(":").str[0])
    rows = []
    for ct, d in pb.groupby("celltype"):
        if (d.condition == "healthy").sum() < min_samples or (d.condition == "disease").sum() < min_samples:
            continue
        for reg in regs:
            f = smf.ols('y ~ C(condition, Treatment("healthy")) + C(GSE)', d.rename(columns={reg: "y"})).fit()
            k = [x for x in f.params.index if "condition" in x][0]
            rows.append((ct, reg, f.params[k], f.pvalues[k]))
    res = pd.DataFrame(rows, columns=["celltype", "regulon", "coef", "p"])
    res["fdr"] = multipletests(res["p"], method="fdr_bh")[1]
    return res


def rss_by_celltype(auc, labels):
    """1 - Jensen-Shannon distance between each regulon's AUC distribution and each cell type."""
    P = auc.to_numpy(np.float64)
    P = P / P.sum(axis=0, keepdims=True)
    out = {}
    for ct in sorted(labels.unique()):
        q = (labels.to_numpy() == ct).astype(np.float64)
        q /= q.sum()
        out[ct] = 1.0 - jensenshannon(P, q[:, None], axis=0)
    return pd.DataFrame(out, index=auc.columns).T  # cell type x regulon


def balanced_subsample(meta, n, seed):
    if n <= 0:
        return meta.index
    return (meta.groupby("celltype", group_keys=False)
                .apply(lambda d: d.sample(min(len(d), n), random_state=seed)).index)


# ----------------------------------------------------------------------------- plots
CHAR_W = 0.075  # approximate width of one character, inches, at the default font size
CBAR_W = 1.9    # colour bar plus its label


def heatmap_figsize(m, cbar_label="", xrot=45):
    """Figure size that leaves room for the tick labels, the colour bar and the title.
    x labels are rotated by xrot degrees, so they cost sin(xrot) of their length in height.
    The colour bar label runs vertically, so the figure must be at least as tall as it is long,
    or it is clipped however tight the saved bounding box is."""
    ylab = CHAR_W * max((len(str(i)) for i in m.index), default=0)
    xlab = CHAR_W * max((len(str(c)) for c in m.columns), default=0) * np.sin(np.radians(xrot))
    h = max(2 + 0.22 * m.shape[0] + xlab, CHAR_W * len(cbar_label) + xlab + 1)
    return (1 + 0.6 * m.shape[1] + ylab + CBAR_W, h)


def finish_heatmap(fig, ax, xrot=45):
    ax.set_xlabel(""); ax.set_ylabel("")
    plt.setp(ax.get_xticklabels(), rotation=xrot, ha="right", rotation_mode="anchor")
    plt.setp(ax.get_yticklabels(), rotation=0)
    fig.tight_layout()


def plot_delta_heatmap(res, fdr, pdf):
    delta = res.pivot(index="regulon", columns="celltype", values="delta_auc")
    sig = res.pivot(index="regulon", columns="celltype", values="fdr").reindex_like(delta)
    order = delta.abs().max(axis=1).sort_values(ascending=False).index
    delta, sig = delta.loc[order], sig.loc[order]
    annot = np.where(sig < fdr, "*", "")
    lim = np.nanmax(np.abs(delta.values))
    cbar_label = "mean AUC, disease - healthy"
    fig, ax = plt.subplots(figsize=heatmap_figsize(delta, cbar_label))
    sns.heatmap(delta, cmap="RdBu_r", center=0, vmin=-lim, vmax=lim, annot=annot, fmt="",
                cbar_kws={"label": cbar_label}, ax=ax)
    ax.set_title(f"Regulon activity change per cell type, sample level (* FDR < {fdr})")
    finish_heatmap(fig, ax)
    pdf.savefig(fig, bbox_inches="tight"); plt.close(fig)


def plot_rss(rss, title, pdf, center=None):
    rss = rss.T  # regulon x cell type
    fig, ax = plt.subplots(figsize=heatmap_figsize(rss, "RSS"))
    kw = dict(cmap="RdBu_r", center=0) if center is not None else dict(cmap="viridis")
    sns.heatmap(rss, ax=ax, cbar_kws={"label": "RSS"}, **kw)
    ax.set_title(title)
    finish_heatmap(fig, ax)
    pdf.savefig(fig, bbox_inches="tight"); plt.close(fig)


def plot_top_hits(pb, res, pdf, n=12):
    top = res.head(n)
    ncol = 4
    nrow = int(np.ceil(len(top) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3.5 * nrow), squeeze=False)
    for ax, (_, r) in zip(axes.flat, top.iterrows()):
        d = pb[pb.celltype == r.celltype]
        sns.boxplot(data=d, x="condition", y=r.regulon, order=CONDITIONS, ax=ax,
                    showfliers=False, color="lightgrey")
        sns.stripplot(data=d, x="condition", y=r.regulon, order=CONDITIONS, ax=ax, size=3)
        ax.set_title(f"{r.regulon}\n{r.celltype}\nFDR={r.fdr:.2g}", fontsize=8)
        ax.set_xlabel(""); ax.set_ylabel("mean AUC per sample")
    for ax in axes.flat[len(top):]:
        ax.axis("off")
    fig.tight_layout(); pdf.savefig(fig, bbox_inches="tight"); plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    global SOURCES
    a = parse_args()
    SOURCES = list(a.sources)
    tag = {"single": "", "consensus": "consensus_", "matched": f"matched_{a.match_run}_"}[a.regulons]
    outdir = a.outdir or os.path.join(a.wdir, f"regulon_celltype_compare_{tag}{time.strftime('%Y%m%d_%H%M%S')}")
    os.makedirs(outdir, exist_ok=True)

    print("Reading AnnData (backed) ...", flush=True)
    adata = ad.read_h5ad(os.path.join(a.wdir, a.adata), backed="r")
    obs = adata.obs
    status, lesion = obs["Patient_status"], obs["lesional_vs_nonlesional"]

    # A subset run carries the cells each of its networks was built on. Use those, so the
    # comparison covers exactly those cells and the condition comes from the lists, not from
    # Patient_status (the second network may be one disease, or any other subset).
    cell_lists = [os.path.join(a.wdir, a.rundir, f"{src}_grn_cells.txt") for src in SOURCES]
    subset = all(os.path.exists(f) for f in cell_lists)
    condition = None
    if subset:
        parts = []
        for src, f, lab in zip(SOURCES, cell_lists, ["healthy", "disease"]):
            cells = pd.read_csv(f, header=None)[0]
            parts.append(pd.Series(lab, index=cells))
            print(f"  {a.rundir}/{src}: {len(cells)} cells -> {lab}")
        condition = pd.concat(parts)
        assert not condition.index.duplicated().any(), "a cell is in both networks' cell lists"
        keep = obs.index.isin(condition.index)
    else:
        # same cell definitions as the notebook; the AUC cache always covers all of these
        keep = ((status == "Healthy") | ((status != "Healthy") & (lesion == "Lesional"))).to_numpy()

    cache_dir = os.path.join(a.wdir, a.rundir) if subset else a.wdir
    auc_cache = os.path.join(cache_dir, AUC_CACHE[a.regulons].format(run=a.match_run, top=a.match_top))
    if os.path.exists(auc_cache):
        print(f"Using cached AUC: {auc_cache}")
        auc = pd.read_csv(auc_cache, index_col=0)
    else:
        regs = load_common_regulons(a.wdir, a.rundir, a.regulons, a.match_run, a.match_top)
        gene_names = pd.read_csv(os.path.join(a.wdir, "grn_genes.txt"), header=None)[0].tolist()
        print(f"Scoring {keep.sum()} cells with {len(regs)} regulons ...", flush=True)
        auc = score_common_regulons(adata, keep, gene_names, regs, a.chunk, a.num_workers)
        auc.to_csv(auc_cache)
        print(f"Saved {auc_cache}")

    meta = cell_metadata(obs, auc.index, condition)
    if a.disease:
        bad = set(a.disease) - set(meta["Patient_status"])
        assert not bad, f"unknown --disease value(s): {bad}"
        meta = meta[(meta.condition == "healthy") | meta["Patient_status"].isin(a.disease)]
    if a.within_study:
        both = meta.groupby("GSE", observed=True)["condition"].nunique()
        meta = meta[meta["GSE"].isin(both[both == 2].index)]
    auc = auc.loc[meta.index]

    # what went in
    meta.groupby(["GSE", "condition"], observed=True)["sample"].nunique().unstack(fill_value=0) \
        .to_csv(os.path.join(outdir, "samples_by_study.csv"))
    meta.groupby(["celltype", "condition"])["sample"].agg(["size", "nunique"]).unstack(fill_value=0) \
        .rename(columns={"size": "n_cells", "nunique": "n_samples"}) \
        .to_csv(os.path.join(outdir, "cells_and_samples_by_celltype.csv"))
    print(meta.groupby("condition")["sample"].agg(["size", "nunique"]).rename(
        columns={"size": "cells", "nunique": "samples"}))

    # cell-level means, for reference
    auc.join(meta[["condition", "celltype"]]).groupby(["celltype", "condition"]).mean() \
        .to_csv(os.path.join(outdir, "celltype_mean_auc_cell_level.csv"))

    print("Differential activity (pseudobulk) ...", flush=True)
    pb, res = differential_activity(auc, meta, a.min_cells, a.min_samples)
    pb.to_csv(os.path.join(outdir, "pseudobulk_auc.csv"), index=False)
    res.to_csv(os.path.join(outdir, "differential_regulon_activity.csv"), index=False)
    print(f"  {(res.fdr < a.fdr).sum()} / {len(res)} regulon x cell type tests at FDR < {a.fdr}")
    if a.within_study:
        adj = study_adjusted(pb, auc.columns.tolist(), a.min_samples)
        adj.to_csv(os.path.join(outdir, "differential_regulon_activity_study_adjusted.csv"), index=False)
        print(f"  study-adjusted (AUC ~ condition + study): {(adj.fdr < a.fdr).sum()} / {len(adj)} at FDR < {a.fdr}")

    print("RSS ...", flush=True)
    rss = {}
    for cond in CONDITIONS:
        m = meta[meta.condition == cond]
        cells = balanced_subsample(m, a.rss_cells_per_type, SEED)
        rss[cond] = rss_by_celltype(auc.loc[cells], m.loc[cells, "celltype"])
        rss[cond].to_csv(os.path.join(outdir, f"rss_{cond}.csv"))
    rss_delta = rss["disease"].sub(rss["healthy"])  # only cell types present in both
    rss_delta.to_csv(os.path.join(outdir, "rss_delta_disease_minus_healthy.csv"))

    with PdfPages(os.path.join(outdir, "regulon_celltype_compare.pdf")) as pdf:
        plot_delta_heatmap(res, a.fdr, pdf)
        plot_top_hits(pb, res, pdf)
        plot_rss(rss["healthy"], "RSS, healthy", pdf)
        plot_rss(rss["disease"], "RSS, disease", pdf)
        plot_rss(rss_delta.dropna(how="all"), "RSS change, disease - healthy", pdf, center=0)

    with open(os.path.join(outdir, "run_args.txt"), "w") as f:
        f.write("\n".join(f"{k}={v}" for k, v in vars(a).items()) + "\n")
    print(f"Done: {outdir}")


if __name__ == "__main__":
    main()
