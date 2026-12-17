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
  export_regulons.py                regulon .pkl -> long TSV, summary TSV, GMT
  multi_seed_grn.py                 repeat GRNBoost2 + pruning with new seeds (recurrence analysis)
  build_metacells.py                kNN/k-means metacells in scVI space, per sample x cell type
  coexpr_modules.py                 MR edges (metacell Pearson, or GRNBoost2 importance) -> ClusterONE
                                    modules, annotated with TFs and best-matching SCENIC regulon
R/
  plot_regulon_ggnet.R              whole-network plots per condition; regulon TFs coloured by whether
                                    they are found in both networks or one
  plot_regulons_individual.R        one page per regulon, all targets labelled, TF targets coloured,
                                    targets that have their own regulon expanded as satellites
mr2mods/                            original mutual-rank -> ClusterONE workflow (see below), incl.
                                    cluster_one-1.0.jar
envs/                               conda environment specs (pyscenic, coexpr, ggnet)
resources/chrY_genes_GRCh38_ens108.txt   chrY gene names (Ensembl 108), excluded from MR modules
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
   `python scripts/multi_seed_grn.py --condition healthy --seeds 101 102 103 104 105 --workers 20`
5. **Co-expression modules**:
   `python scripts/build_metacells.py` (`pyscenic`), then
   `python scripts/coexpr_modules.py mr --center study|sample|none` and
   `python scripts/coexpr_modules.py grn` (`coexpr`)
6. **Plots** (`ggnet`): `Rscript R/plot_regulon_ggnet.R`,
   `Rscript R/plot_regulons_individual.R [top_n] [TF ...]`

## Inputs not in this repo

- The AnnData object (`adata_webportal.h5ad`): log-normalised `X`, raw `layers["counts"]`,
  `obsm["X_scvi"]`, and obs columns `Patient_status`, `lesional_vs_nonlesional`, `GSE`,
  `celltype_skinspecific_nomenclature`. Sample IDs are parsed from cell names
  (`<barcode>_<sample>`); check `samples_by_study.csv` from step 3 if your naming differs.
- pySCENIC resources from https://resources.aertslab.org/cistarget/ : the hg38 TF list
  (`allTFs_hg38.txt`), the ENCODE ChIP-seq ranking database
  (`encode_20190621__ChIP_seq_transcription_factor.hg38__refseq-r80__10kb_up_and_down_tss.max.genes_vs_tracks.rankings.feather`)
  and its track-to-TF annotation table.

Default paths (`--wdir`, the TF list, databases) point to the Stewart Lab file system; change them
with the command-line options or the constants at the top of each script.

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
- **Metacells** reduce single-cell dropout noise before correlation: ~30 cells each, never
  crossing sample or cell-type boundaries.

## Credits

- `mr2mods/` is the mutual-ranks-to-modules workflow by Jen Wisecaver
  (Wisecaver et al. 2017, *Plant Cell*), from https://github.com/bmmoore43/Gene_coexpression_MR;
  its original README is in `mr2mods/README_mr2mods.md`.
- ClusterONE: Nepusz, Yu & Paccanaro 2012, *Nature Methods*
  (https://paccanarolab.org/cluster-one/). The bundled jar is distributed under its own licence (GPL).
- pySCENIC: Van de Sande et al. 2020, *Nature Protocols*.
- Mutual rank: Obayashi & Kinoshita 2009, *DNA Research*.
