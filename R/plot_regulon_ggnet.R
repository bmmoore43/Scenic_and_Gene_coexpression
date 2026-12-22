# Whole-network plot per condition: every regulon TF and its top targets. Regulon TFs are
# coloured by whether they also have a regulon in the other network.
#
# Usage (ggnet env):
#   Rscript plot_regulon_ggnet.R --wdir /path/to/data
#   Rscript plot_regulon_ggnet.R --wdir /path/to/data --conditions healthy bcc --rundir bcc_ganier
#   Rscript plot_regulon_ggnet.R --wdir /path/to/data --consensus --top 25
# Output: <cond>_regulons_network.pdf in --outdir (default: the working directory).

suppressMessages({
    library(GGally); library(network); library(sna)
    library(ggplot2); library(dplyr); library(readr)
})
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(), value = TRUE)[1]))), "common_args.R"))

usage <- "Usage: Rscript plot_regulon_ggnet.R [options]
  --wdir DIR         data directory [default /w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas]
  --conditions A B   the two networks to compare [default healthy disease]
  --consensus        use consensus regulons from <rundir>/recurrence/ instead of the single run
  --rundir DIR       with --consensus: run folder under --wdir [default multi_seed]
  --top N            targets per regulon, by weight [default 15]
  --seed N           layout seed [default 777]
  --outdir DIR       where to write the PDFs [default .]"

opt <- parse_opts(list(
    wdir = "/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas",
    conditions = c("healthy", "disease"),
    rundir = "multi_seed", top = 15, seed = 777, outdir = "."
), flags = "consensus", usage = usage)

wdir <- opt$wdir
conditions <- opt$conditions
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

regulon_file <- function(name) {
    if (opt$consensus) {
        file.path(wdir, opt$rundir, "recurrence", paste0(name, "_consensus_regulons_long.tsv"))
    } else {
        file.path(wdir, paste0(name, "_regulons_long.tsv"))
    }
}
read_regulons <- function(name) {
    f <- regulon_file(name)
    if (!file.exists(f)) stop("no such file: ", f, call. = FALSE)
    read_tsv(f, show_col_types = FALSE) |>
        filter(TF != target) # drop the TF -> itself entry (weight 1.0)
}
all_edges <- lapply(setNames(conditions, conditions), read_regulons)

# regulon TFs found in both networks vs only one (uses all regulons, before any filtering)
shared_tfs <- Reduce(intersect, lapply(all_edges, function(e) unique(e$TF)))
cat("Regulon TFs in both networks:", length(shared_tfs), "\n")
for (name in conditions) {
    only <- setdiff(unique(all_edges[[name]]$TF), shared_tfs)
    cat(sprintf("Only in %s (%d): %s\n", name, length(only), paste(sort(only), collapse = ", ")))
}

cols <- c("TF: both networks" = "red",
          "TF: this network only" = "royalblue",
          "target" = "grey70")

for (name in conditions) {
    edges <- all_edges[[name]] |>
        group_by(regulon) |>
        slice_max(weight, n = opt$top, with_ties = FALSE) |>
        ungroup() # top --top targets per regulon

    # optional: pick regulons of interest
    # edges <- filter(edges, TF %in% c("STAT1", "CREB3L1", "NR2F2", "OSR2"))

    net <- network(edges[, c("TF", "target")],
        matrix.type = "edgelist",
        directed = TRUE, ignore.eval = FALSE
    )
    net %e% "weight" <- edges$weight

    v <- network.vertex.names(net)
    is_tf <- v %in% edges$TF
    net %v% "type" <- ifelse(!is_tf, "target",
                      ifelse(v %in% shared_tfs, "TF: both networks", "TF: this network only"))
    net %v% "size" <- ifelse(is_tf, "TF", "target")

    set.seed(opt$seed)
    p <- ggnet2(net,
        color = "type", palette = cols,
        size = "size", size.palette = c(TF = 8, target = 3), size.legend = FALSE,
        label = v[is_tf], label.size = 3, # label only TFs
        edge.size = "weight", edge.color = "grey80",
        arrow.size = 3, arrow.gap = 0.02,
        mode = "fruchtermanreingold"
    ) +
        labs(title = paste(name, if (opt$consensus) "consensus regulons" else "regulons"),
             subtitle = sprintf("top %d targets per regulon; red = regulon TF also found in the other network", opt$top)) +
        guides(size = "none") +
        theme(legend.title = element_blank())
    out <- file.path(opt$outdir, paste0(name, if (opt$consensus) "_consensus" else "", "_regulons_network.pdf"))
    ggsave(out, p, width = 12, height = 10)
    cat("Saved", out, "\n")
}
