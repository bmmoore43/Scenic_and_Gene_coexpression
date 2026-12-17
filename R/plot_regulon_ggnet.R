library(GGally)
library(network)
library(sna)
library(ggplot2)
library(dplyr)
library(readr)

wdir <- "/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas"
conditions <- c("healthy", "disease")

read_regulons <- function(name) {
    read_tsv(file.path(wdir, paste0(name, "_regulons_long.tsv")), show_col_types = FALSE) |>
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
        slice_max(weight, n = 15) |>
        ungroup() # top 15 targets per regulon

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

    set.seed(777)
    p <- ggnet2(net,
        color = "type", palette = cols,
        size = "size", size.palette = c(TF = 8, target = 3), size.legend = FALSE,
        label = v[is_tf], label.size = 3, # label only TFs
        edge.size = "weight", edge.color = "grey80",
        arrow.size = 3, arrow.gap = 0.02,
        mode = "fruchtermanreingold"
    ) +
        labs(title = paste(name, "regulons"),
             subtitle = "top 15 targets per regulon; red = regulon TF also found in the other network") +
        guides(size = "none") +
        theme(legend.title = element_blank())
    ggsave(paste0(name, "_regulons_network.pdf"), p, width = 12, height = 10)
    cat("Saved", paste0(name, "_regulons_network.pdf"), "\n")
}
