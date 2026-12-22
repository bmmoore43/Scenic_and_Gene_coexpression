# Scenic_and_Gene_coexpression

Gene regulatory networks (pySCENIC) and gene co-expression modules (mutual rank + ClusterONE)
from single-cell RNA-seq, built for comparing healthy and diseased tissue by cell type.
The first application is a skin fibroblast disease atlas (healthy skin vs lesional skin from
~20 diseases), but the scripts work on any AnnData object with condition, sample and cell-type
annotations.

Two complementary views of the same data:

| | SCENIC regulons | Co-expression modules |
|---|---|---|
| Question | Which TFs drive which targets? | Which genes move together? |
| Edges | GRNBoost2 TF → target, kept only if the targets are enriched for the TF's own ChIP-seq binding (cisTarget pruning) | Gene–gene Pearson correlation → mutual rank (MR), or GRNBoost2 TF → target without pruning |
| Units | One regulon per TF | ClusterONE modules (overlapping gene sets) |
| Strength | Direct-binding support | Not limited to genes with known binding sites |

## Layout

```
notebooks/skin_disease_atlas_scenic.ipynb   GRNBoost2 -> cisTarget -> AUCell, one network per condition
scripts/
  compare_regulons_by_celltype.py   rescore all cells with one shared regulon set; per-cell-type
                                    healthy vs disease test on per-sample means (Mann-Whitney + BH),
                                    RSS per cell type; --within-study and --disease options
  combine_regulon_tests.py          one heatmap/table of the three healthy vs disease tests per regulon x
                                    cell type
  export_regulons.py                regulon .pkl -> long TSV, summary TSV, GMT
  export_decoupler_network.py       regulons -> source/target/weight TSV for decoupleR (bulk RNA-seq)
  multi_seed_grn.py                 repeat GRNBoost2 + pruning with new seeds (recurrence analysis);
                                    subset mode builds a network from one study / disease, with
                                    healthy cells matched on cell-type composition
  regulon_recurrence.py             count how often each regulon and target recurs across runs;
                                    writes consensus regulons (.pkl, long TSV, GMT)
  build_metacells.py                kNN/k-means metacells in scVI space, per sample x cell type
  coexpr_modules.py                 MR edges (metacell Pearson, or GRNBoost2 importance) -> ClusterONE
                                    modules, annotated with TFs and best-matching SCENIC regulon
R/
  common_args.R                     option parsing shared by the three plotting scripts
  plot_regulon_ggnet.R              whole-network plots per condition; regulon TFs coloured by whether
                                    they are found in both networks or one
  plot_regulons_individual.R        one page per regulon, all targets labelled, TF targets coloured,
                                    targets that have their own regulon expanded as satellites; --consensus
                                    for the consensus regulons
  plot_regulon_modules.R            consensus regulon vs. its best-matching MR co-expression modules
                                    (hypergeometric overlap); one network page per regulon x module
mr2mods/                            original mutual-rank -> ClusterONE workflow (see below), incl.
                                    cluster_one-1.0.jar
envs/                               conda environment specs (pyscenic, coexpr, ggnet)
resources/
  allTFs_hg38.txt, allTFs_mm.txt, allTFs_dmel.txt   TF lists used by GRNBoost2 (Aerts lab)
  motifs.tbl                        motif -> TF annotations (for motif-based pruning)
  chrY_genes_GRCh38_ens108.txt      chrY gene names (Ensembl 108), excluded from MR modules
databases/
  download_databases.sh             fetch the cisTarget .feather ranking databases (checksum-verified)
  chipseq/, cistarget/              .feather databases go here (git-ignored, 160-343 MB each)
  track2tf/                         ChIP-seq track -> TF annotation table
```

## Workflow

Environments: `pyscenic` (Python, SCENIC + AnnData), `coexpr` (numpy/scipy/pandas + Java for
ClusterONE), `ggnet` (R plotting). Create with `conda env create -f envs/<name>.yml`.

1. **SCENIC networks** (`pyscenic`): run `notebooks/skin_disease_atlas_scenic.ipynb`. It subsamples
   up to 2,000 cells per cell type per condition, runs GRNBoost2, cisTarget pruning against ENCODE
   ChIP-seq tracks, and AUCell. Outputs `<cond>_adj.tsv`, `<cond>_reg_tracks.csv`,
   `<cond>_regulons_tracks.pkl`, `<cond>_aucell_tracks.csv`, `grn_genes.txt`, `<cond>_grn_cells.txt`.
2. **Export regulons** (`pyscenic`): `python scripts/export_regulons.py`
3. **Compare activity by cell type** (`pyscenic`):
   `python scripts/compare_regulons_by_celltype.py [--within-study] [--disease Psoriasis]`
4. **Regulon recurrence** (`pyscenic`, ~70 min per seed per condition at 20 workers):
   ```bash
   python scripts/multi_seed_grn.py --condition healthy --seeds 101 102 103 104 105 --workers 20
   python scripts/multi_seed_grn.py --condition disease --seeds 101 102 103 104 105 --workers 20
   python scripts/regulon_recurrence.py            # consensus: >= 5 of 6 runs (--min-frac 0.8)
   ```
   Then rerun step 3 on the consensus regulons:
   `python scripts/compare_regulons_by_celltype.py --regulons consensus [--within-study]`
   With `--within-study` the script also fits `AUC ~ condition + study` (study-adjusted test). To see
   all three tests together (all samples, within-study, study-adjusted) in one table and heatmap:
   `python scripts/combine_regulon_tests.py --all <all-samples dir> --within <within-study dir>`
   (`*`/`**`/`***` = significant in 1/2/3 tests in the same direction, `x` = opposite directions).
   After step 6's `plot_regulon_modules.R`, `--regulons matched` scores each consensus regulon cut to
   the TF plus its targets in the best-matching co-expression modules (`--match-run study_d025`,
   `--match-top 2`); regulons with no matching module are left out.

   **Subset networks.** To build a network for one study or disease instead of all cells, use the
   subset options. The healthy comparison is drawn to match the subset's per-cell-type counts, so
   both networks see the same composition and the same number of cells:
   ```bash
   python scripts/multi_seed_grn.py --outdir bcc_ganier --condition bcc \
       --study Ganier --status BCC --seeds 777 101 102 103 104 105
   python scripts/multi_seed_grn.py --outdir bcc_ganier --condition healthy \
       --study Ganier --status Healthy --match-to bcc --seeds 777 101 102 103 104 105
   python scripts/regulon_recurrence.py --rundir bcc_ganier --conditions healthy bcc
   ```
   Cells are one fixed draw per run, so the seeds measure GRNBoost2 stochasticity only. Below a few
   thousand cells the draw matters as much as the seed: rerun with another `--subsample-seed` into a
   different `--outdir` to check how much of the consensus is draw-dependent.

   **Scoring the regulons on bulk RNA-seq.** `export_decoupler_network.py` writes consensus or
   matched regulons as a `source`/`target`/`weight` TSV for
   [decoupleR](https://saezlab.github.io/decoupleR/), which scores a known network against DESeq2
   contrasts (no network inference, so it works with few replicates):
   ```bash
   python scripts/export_decoupler_network.py --condition disease --regulons matched \
       --match-run study_d025
   ```
   Run it with `decoupler.R` in [stewart-lab/seqtools](https://github.com/stewart-lab/seqtools).
5. **Co-expression modules**:
   ```bash
   python scripts/build_metacells.py               # pyscenic env
   python scripts/coexpr_modules.py mr --center study   # coexpr env; decays 5 and 25 by default
   python scripts/coexpr_modules.py mr --center none    # optional: uncentred, sensitivity check
   python scripts/coexpr_modules.py mr --center sample  # optional: within-donor variation only
   python scripts/coexpr_modules.py grn                 # optional: GRNBoost2 edges, no pruning
   ```
   For a subset network from step 4, build its metacells from that run's own cells and genes, so
   the modules and its regulons cover the same genes. A subset has far fewer cells, so lower
   `--cells-per-metacell` to keep enough metacells for the correlations:
   ```bash
   python scripts/build_metacells.py --rundir bcc_ganier --conditions healthy bcc \
       --cells-per-metacell 12 --min-cells 8
   python scripts/coexpr_modules.py mr --wdir <wdir>/bcc_ganier --conditions healthy bcc \
       --regulons recurrence/{cond}_consensus_regulons_long.tsv --decays 25
   ```
   Centring by study does nothing for a single-study subset; use `--center none` or `sample`.
6. **Plots** (`ggnet`). All three take `--wdir` (the data directory), `--conditions` (the two
   networks, default `healthy disease`), `--outdir`, and `--help`. `--consensus` with `--rundir`
   reads the consensus regulons of any run folder, so the same scripts work on the subset networks
   from step 4. An unknown option is an error, not ignored.
   ```bash
   Rscript R/plot_regulon_ggnet.R --wdir <wdir>                 # whole networks, single run
   Rscript R/plot_regulons_individual.R --wdir <wdir> --top 60  # one page per regulon
   Rscript R/plot_regulons_individual.R --wdir <wdir> --top 0 --tfs STAT1 CREB3L1
   Rscript R/plot_regulons_individual.R --wdir <wdir> --consensus
   # a subset run from step 4:
   Rscript R/plot_regulons_individual.R --wdir <wdir> --consensus \
       --rundir bcc_ganier --conditions healthy bcc
   ```
   `plot_regulon_modules.R` needs steps 4 and 5 and writes to
   `<wdir>/<rundir>/recurrence/plots/` (change with `--outdir`):
   ```bash
   Rscript R/plot_regulon_modules.R --wdir <wdir>                   # study-centred MR, decay 25
   Rscript R/plot_regulon_modules.R --wdir <wdir> --center none     # uncentred, to compare
   Rscript R/plot_regulon_modules.R --wdir <wdir> --center study --decay 5 --top 3
   ```
   For a subset run whose co-expression lives in its own folder, add `--coexpr-dir`; to match a
   subset's regulons against a *different* condition's co-expression run (e.g. before that subset
   has one of its own), use `--coexpr-cond`, which takes one name or one per `--conditions`:
   ```bash
   # bcc regulons vs. the subset's own co-expression run
   Rscript R/plot_regulon_modules.R --wdir <wdir> --rundir bcc_ganier \
       --conditions healthy bcc --coexpr-dir bcc_ganier/coexpression --center none
   # bcc regulons vs. the whole-atlas disease modules (a coherence filter, not BCC-specific:
   # Ganier is ~2% of the disease metacells and the run is study-centred)
   Rscript R/plot_regulon_modules.R --wdir <wdir> --rundir bcc_ganier \
       --conditions healthy bcc --coexpr-cond healthy disease
   ```
   Options: `--center study|sample|none` (which `coexpr_modules.py mr` run to read), `--decay 5|25`,
   `--top` (modules plotted per regulon, default 2), `--fdr` (0.05), `--min-size` (smallest module
   tested, 5), `--min-overlap` (fewest shared genes, 3). Output per condition:
   `<cond>_regulon_module_matches_<center>_d<decay>.tsv` (all significant regulon x module
   overlaps) and `<cond>_regulon_modules_<center>_d<decay>.pdf`. Regulons with no significant
   module are listed on the console.

## Inputs not in this repo

- The cisTarget ranking databases: run `bash databases/download_databases.sh` (ChIP-seq databases,
  ~320 MB, what the notebook uses) or `--all` (adds the motif databases, ~1.5 GB in total). They
  are too large for GitHub, so they are git-ignored; the script checks each file against the
  Aerts lab's published SHA-1.
- The AnnData object (`adata_webportal.h5ad`): log-normalised `X`, raw `layers["counts"]`,
  `obsm["X_scvi"]`, and obs columns `Patient_status`, `lesional_vs_nonlesional`, `GSE`,
  `celltype_skinspecific_nomenclature`. Sample IDs are parsed from cell names
  (`<barcode>_<sample>`); check `samples_by_study.csv` from step 3 if your naming differs.
The TF lists, motif table and track annotations are in the repo, and scripts find them relative
to their own location. The data directory (`--wdir`, and `wdir` in the notebook and R scripts)
defaults to the Stewart Lab file system; change it for other data.

## Method notes

- **Comparing regulon activity between conditions.** Each condition's network has its own regulons,
  so the same TF can have different targets in each. `compare_regulons_by_celltype.py` scores every
  cell with the union of both sets (`TF(+)|healthy`, `TF(+)|disease`) and tests per-sample means,
  not individual cells.
- **Mutual rank.** MR(a,b) = sqrt(rank of b among a's partners × rank of a among b's partners);
  edge weight = exp(-(MR − 1)/decay), edges below 0.01 dropped (decays 5 and 25 by default).
  `coexpr_modules.py` computes this with matrix operations; the original per-pair scripts in
  `mr2mods/` are kept for small datasets and reference.
- **Excluded genes and centring (MR).** chrY (donor sex), mitochondrial and cytosolic ribosomal
  genes are dropped before correlating. Without centring, the strongest modules reflect donor and
  study differences. `--center study` subtracts each gene's mean within each study (removes batch,
  keeps differences between donors); `--center sample` subtracts it within each sample (keeps only
  variation within a donor, e.g. between cell types and states). Modules found with both are the
  most robust.
- **Which co-expression setting.** Study-centred MR at decay 25 is the default for comparing
  regulons with modules. In the skin atlas most disease studies contain a single disease, so
  without centring, disease and study batch move together and cannot be told apart; centring
  removes both, and tests whether a regulon's targets co-vary within studies. Decay 25 gives
  modules of ~40 genes (decay 5: ~10). Regulons that match under both centred and uncentred MR
  are the most robust.
- **Consensus regulons.** GRNBoost2 is stochastic and cisTarget keeps modules only above NES 3, so
  one run's regulons include borderline calls. `regulon_recurrence.py` keeps a regulon only if it
  is found in >= 80% of runs (5 of 6), and within it only targets found in >= 80% of runs, and
  drops regulons with fewer than 10 consensus targets.
- **Regulon vs. module matching** (`plot_regulon_modules.R`). Each consensus regulon is tested for
  overlap with every ClusterONE module of >= 5 genes (hypergeometric, universe = genes in the
  co-expression network, BH over all pairs). On each page, nodes are the module genes plus the
  regulon TF (hub). Edges:
  | Edge | Meaning |
  |---|---|
  | grey, solid | co-expression between module genes (width = MR weight) |
  | green, solid | TF co-expressed with a gene that is not a consensus target |
  | purple, solid | TF co-expressed with a consensus target |
  | red, dashed | consensus target with no co-expression edge to the TF |

  Only edge width encodes co-expression strength; the layout (Fruchterman-Reingold) uses which
  genes are connected, not how strongly. SCENIC requires only a weak positive TF-target
  correlation (rho > 0.03), so a regulon can have no matching module; its targets then do not
  form a co-expressed group.
- **Metacells** reduce single-cell dropout noise before correlation: ~30 cells each, never
  crossing sample or cell-type boundaries.

## Credits

- `mr2mods/` is the mutual-ranks-to-modules workflow by Jen Wisecaver
  (Wisecaver et al. 2017, *Plant Cell*), from [[https://github.itap.purdue.edu/jwisecav/mr2mods](https://github.itap.purdue.edu/jwisecav/mr2mods)];
  its original README is in `mr2mods/README_mr2mods.md`.
- ClusterONE: Nepusz, Yu & Paccanaro 2012, *Nature Methods*
  (https://paccanarolab.org/cluster-one/). The bundled jar is distributed under its own licence (GPL).
- pySCENIC: Van de Sande et al. 2020, *Nature Protocols*.
- Mutual rank: Obayashi & Kinoshita 2009, *DNA Research*.
