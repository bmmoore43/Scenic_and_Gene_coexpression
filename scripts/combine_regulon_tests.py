#!/usr/bin/env python
"""
Combine the three healthy vs disease tests of compare_regulons_by_celltype.py into one table and heatmap.

The three tests (pseudobulk = mean AUC per sample x cell type):
  all       Mann-Whitney U, all samples                      (<all_dir>/differential_regulon_activity.csv)
  within    Mann-Whitney U, studies with both conditions     (<within_dir>/differential_regulon_activity.csv)
  adjusted  OLS AUC ~ condition + study, same samples        (<within_dir>/differential_regulon_activity_study_adjusted.csv)
Each has its own BH FDR. A test counts for a regulon x cell type if FDR < --fdr and its change has
the same sign as the plotted change.

Heatmap: colour = change in mean AUC, disease - healthy, from --color (default: all samples).
Marks: * / ** / *** = significant in 1 / 2 / 3 tests in the plotted direction; "x" = a significant
test in the opposite direction; grey = not tested (too few samples).

Outputs in --out (default <within_dir>):
    combined_regulon_tests.csv   one row per regulon x cell type: changes, FDRs, n_sig, conflict
    combined_regulon_tests.pdf

Run in the pyscenic env (or any env with pandas, matplotlib, seaborn):
    python combine_regulon_tests.py --all <dir> --within <dir_withinstudy>
"""
import argparse
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402

from compare_regulons_by_celltype import CBAR_W, CHAR_W  # noqa: E402

COLOR = {"all": "delta_all", "within": "delta_within", "adjusted": "coef_adjusted"}
LABEL = {"all": "all samples", "within": "within-study", "adjusted": "study-adjusted"}


def load(all_dir, within_dir):
    a = pd.read_csv(os.path.join(all_dir, "differential_regulon_activity.csv"))
    w = pd.read_csv(os.path.join(within_dir, "differential_regulon_activity.csv"))
    j = pd.read_csv(os.path.join(within_dir, "differential_regulon_activity_study_adjusted.csv"))
    a = a[["celltype", "regulon", "n_healthy", "n_disease", "mean_auc_healthy", "mean_auc_disease",
           "delta_auc", "fdr"]].rename(columns={"delta_auc": "delta_all", "fdr": "fdr_all",
                                                 "n_healthy": "n_healthy_all", "n_disease": "n_disease_all"})
    w = w[["celltype", "regulon", "n_healthy", "n_disease", "delta_auc", "fdr"]].rename(
        columns={"delta_auc": "delta_within", "fdr": "fdr_within",
                 "n_healthy": "n_healthy_within", "n_disease": "n_disease_within"})
    j = j[["celltype", "regulon", "coef", "fdr"]].rename(columns={"coef": "coef_adjusted", "fdr": "fdr_adjusted"})
    return a.merge(w, on=["celltype", "regulon"], how="outer").merge(j, on=["celltype", "regulon"], how="outer")


def score(m, color, fdr):
    ref = np.sign(m[COLOR[color]])
    tests = [("delta_all", "fdr_all"), ("delta_within", "fdr_within"), ("coef_adjusted", "fdr_adjusted")]
    sig = [(m[f] < fdr) for _, f in tests]
    same = [s & (np.sign(m[d]) == ref) for (d, _), s in zip(tests, sig)]
    opp = [s & (np.sign(m[d]) == -ref) for (d, _), s in zip(tests, sig)]
    m["n_sig"] = sum(x.astype(int) for x in same)
    m["conflict"] = sum(x.astype(int) for x in opp) > 0
    for (d, f), name in zip(tests, ["all", "within", "adjusted"]):
        m[f"sig_{name}"] = m[f] < fdr
    return m


def plot(m, color, fdr, path, title):
    val = m.pivot(index="regulon", columns="celltype", values=COLOR[color])
    order = val.abs().max(axis=1).sort_values(ascending=False).index
    val = val.loc[order]
    n = m.pivot(index="regulon", columns="celltype", values="n_sig").reindex_like(val)
    c = m.pivot(index="regulon", columns="celltype", values="conflict").reindex_like(val)
    annot = np.full(val.shape, "", dtype=object)
    for i in range(val.shape[0]):
        for k in range(val.shape[1]):
            if c.iat[i, k] is True or c.iat[i, k] == 1:
                annot[i, k] = "x"
            elif pd.notna(n.iat[i, k]) and n.iat[i, k] > 0:
                annot[i, k] = "*" * int(n.iat[i, k])
    lim = np.nanmax(np.abs(val.values))
    xrot = 45
    ylab = CHAR_W * max((len(str(i)) for i in val.index), default=0)
    xlab = CHAR_W * max((len(str(c)) for c in val.columns), default=0) * np.sin(np.radians(xrot))
    fig, ax = plt.subplots(figsize=(2.5 + 0.75 * val.shape[1] + ylab + CBAR_W,
                                    2.8 + 0.3 * val.shape[0] + xlab))
    ax.set_facecolor("0.85")  # not tested
    sns.heatmap(val, cmap="RdBu_r", center=0, vmin=-lim, vmax=lim, annot=annot, fmt="",
                annot_kws={"fontsize": 9, "fontweight": "bold"}, linewidths=0.4, linecolor="white",
                cbar_kws={"label": f"mean AUC, disease - healthy ({LABEL[color]})"}, ax=ax)
    ax.set_title(title, fontsize=10)
    ax.set_xlabel(""); ax.set_ylabel("")
    plt.setp(ax.get_xticklabels(), rotation=xrot, ha="right", rotation_mode="anchor")
    plt.setp(ax.get_yticklabels(), rotation=0)
    fig.text(0.01, 0.005, f"* / ** / *** = FDR < {fdr} in 1 / 2 / 3 tests (all samples, within-study, "
             "study-adjusted), same direction; x = a significant test in the opposite direction; "
             "grey = not tested", fontsize=7)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, bbox_inches="tight"); plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--all", required=True, help="compare_regulons_by_celltype.py output, all samples")
    p.add_argument("--within", required=True, help="compare_regulons_by_celltype.py output, --within-study")
    p.add_argument("--out", default=None, help="output folder [default: --within]")
    p.add_argument("--color", choices=list(COLOR), default="all", help="which change to colour by")
    p.add_argument("--fdr", type=float, default=0.05)
    p.add_argument("--title", default=None)
    a = p.parse_args()
    out = a.out or a.within
    os.makedirs(out, exist_ok=True)

    m = score(load(a.all, a.within), a.color, a.fdr)
    m = m.sort_values(["n_sig", "regulon", "celltype"], ascending=[False, True, True])
    m.to_csv(os.path.join(out, "combined_regulon_tests.csv"), index=False)
    title = a.title or (f"Regulon activity, disease vs healthy: {os.path.basename(os.path.normpath(a.all))} "
                        f"+ {os.path.basename(os.path.normpath(a.within))}")
    plot(m, a.color, a.fdr, os.path.join(out, "combined_regulon_tests.pdf"), title)
    tested = m[COLOR[a.color]].notna()
    print(f"{tested.sum()} regulon x cell type pairs; significant in 3 / 2 / 1 tests: "
          f"{(m.n_sig == 3).sum()} / {(m.n_sig == 2).sum()} / {(m.n_sig == 1).sum()}; "
          f"conflicting direction: {m.conflict.sum()} -> {out}")


if __name__ == "__main__":
    main()
