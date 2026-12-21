# Co-expression modules that correspond to each consensus regulon.
#
# For each condition, every consensus regulon (regulon_recurrence.py) is tested for overlap with
# every ClusterONE co-expression module from coexpr_modules.py mr (hypergeometric test against
# the genes in the co-expression network, BH FDR over all regulon x module pairs). The best
# matching modules per regulon are drawn as networks:
#   nodes        module genes, plus the regulon TF as a hub (red)
#   node colour  orange = consensus target of the regulon, grey = other module gene
#   grey edges   co-expression (mutual-rank edge weight from the .abc file, width = weight)
#   red dashed   regulon TF -> its consensus targets in the module
#   labels       TF genes in bold blue
# All ClusterONE modules of size >= --min-size are considered, not only those with ClusterONE
# p <= 0.05: that p tests how separate a module is from the rest of the network, not whether its
# genes are co-expressed. It is shown on each page.
#
# Usage (ggnet env):
#   Rscript plot_regulon_modules.R                               # study-centred, decay 5
#   Rscript plot_regulon_modules.R --center sample --decay 25 --top 3
# Output in <wdir>/multi_seed/recurrence/plots/ (change with --outdir):
#   <cond>_regulon_module_matches_<center>_d<decay>.tsv   all significant regulon x module overlaps
#   <cond>_regulon_modules_<center>_d<decay>.pdf   one page per regulon x module

suppressMessages({
    library(GGally); library(network); library(sna)
    library(ggplot2); library(dplyr); library(readr)
})

wdir <- "/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas"
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
tf_file <- file.path(script_dir, "..", "resources", "allTFs_hg38.txt")

opt <- list(center = "study", decay = 5, top = 2, fdr = 0.05, `min-size` = 5, `min-overlap` = 3,
            outdir = file.path(wdir, "multi_seed", "recurrence", "plots"))
args <- commandArgs(trailingOnly = TRUE)
for (i in seq_len(length(args) / 2) * 2 - 1) {
    key <- sub("^--", "", args[i])
    stopifnot(key %in% names(opt))
    opt[[key]] <- if (is.numeric(opt[[key]])) as.numeric(args[i + 1]) else args[i + 1]
}
run <- if (opt$center == "none") "mr" else paste0("mr_center-", opt$center)
all_tfs <- readLines(tf_file)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
tag <- sprintf("%s_d%03d", opt$center, as.integer(opt$decay))

node_cols <- c("regulon TF" = "tomato", "regulon target" = "darkorange", "module gene" = "grey60")

match_modules <- function(regulons, modules, universe) {
    N <- length(universe)
    res <- list()
    for (tf in names(regulons)) {
        rs <- intersect(regulons[[tf]], universe)
        for (m in names(modules)) {
            ms <- modules[[m]]
            k <- length(intersect(rs, ms))
            if (k < opt$`min-overlap`) next
            res[[length(res) + 1]] <- data.frame(
                TF = tf, module = m, overlap = k, regulon_size = length(rs), module_size = length(ms),
                p = phyper(k - 1, length(rs), N - length(rs), length(ms), lower.tail = FALSE),
                overlap_genes = paste(sort(intersect(rs, ms)), collapse = ","))
        }
    }
    out <- bind_rows(res)
    n_tests <- length(regulons) * length(modules)  # BH over every pair, not just those with overlap
    out$fdr <- pmin(1, p.adjust(c(out$p, rep(1, n_tests - nrow(out))), method = "BH")[seq_len(nrow(out))])
    arrange(out, p)
}

plot_match <- function(mt, genes, edges, targets, c1) {
    tf <- mt$TF
    co <- edges |> filter(a %in% genes, b %in% genes) |> mutate(kind = "coexpression")
    tg <- intersect(targets, genes)
    reg_e <- data.frame(a = tf, b = setdiff(tg, tf), weight = NA_real_, kind = "regulon")
    e <- bind_rows(co, reg_e) |> filter(a != b) |> distinct(a, b, .keep_all = TRUE)
    nodes <- union(tf, genes)

    net <- network.initialize(length(nodes), directed = FALSE)
    network.vertex.names(net) <- nodes
    add.edges(net, tail = match(e$a, nodes), head = match(e$b, nodes))
    type <- ifelse(nodes == tf, "regulon TF", ifelse(nodes %in% tg, "regulon target", "module gene"))
    net %v% "type" <- type
    wmax <- max(co$weight, 0.01)

    set.seed(777)
    p <- ggnet2(net, mode = "fruchtermanreingold",
                color = "type", palette = node_cols,
                size = ifelse(nodes == tf, 14, 4), max_size = 14, size.legend = FALSE,
                edge.size = ifelse(e$kind == "regulon", 0.5, 0.3 + 2.5 * e$weight / wmax),
                edge.color = ifelse(e$kind == "regulon", "tomato", "grey70"),
                edge.lty = ifelse(e$kind == "regulon", "dashed", "solid"))
    d <- p$data
    lab <- d[d$label != tf, ]
    is_tf <- lab$label %in% all_tfs
    hub <- d[d$label == tf, ]

    p + geom_text(data = lab, aes(x, y, label = label), nudge_y = 0.03, size = if (nrow(lab) > 40) 2.2 else 2.8,
                  colour = ifelse(is_tf, "royalblue", "grey20"), fontface = ifelse(is_tf, "bold", "plain")) +
        annotate("text", x = hub$x, y = hub$y, label = tf, colour = "white", fontface = "bold",
                 size = 3 * min(1, 6 / nchar(tf))) +
        coord_cartesian(clip = "off") +
        labs(title = sprintf("%s(+) regulon vs. co-expression module %s", tf, mt$module),
             subtitle = sprintf(paste0("%d of %d module genes are consensus targets (regulon: %d genes in network); ",
                                       "overlap p = %.1e, FDR = %.1e; %s\nClusterONE: quality %.2f, p = %.2f; ",
                                       "co-expression: %s, decay %d; grey edge width = mutual-rank weight"),
                                mt$overlap, mt$module_size, mt$regulon_size, mt$p, mt$fdr,
                                if (tf %in% genes) paste(tf, "is in the module") else paste(tf, "itself is not in the module"),
                                c1$Quality, c1$`P-value`, opt$center, opt$decay)) +
        guides(size = "none", colour = guide_legend(override.aes = list(size = 4))) +
        theme(legend.position = "bottom", legend.title = element_blank())
}

for (cond in c("healthy", "disease")) {
    stem <- file.path(wdir, "coexpression", run, sprintf("%s_%s_d%03d", cond, run, opt$decay))
    edges <- read_tsv(paste0(stem, ".abc"), col_names = c("a", "b", "weight"), show_col_types = FALSE)
    c1 <- read_csv(paste0(stem, ".modules.csv"), show_col_types = FALSE) |>
        filter(Size >= opt$`min-size`) |>
        mutate(module = sprintf("%s_N%03dM%05d", toupper(substr(cond, 1, 1)), as.integer(opt$decay), Cluster))
    modules <- setNames(strsplit(c1$Members, " "), c1$module)
    universe <- union(edges$a, edges$b)

    reg <- read_tsv(file.path(wdir, "multi_seed", "recurrence", paste0(cond, "_consensus_regulons_long.tsv")),
                    show_col_types = FALSE)
    reg <- filter(reg, target != TF)    # pySCENIC lists each TF in its own regulon; count targets only
    regulons <- split(reg$target, reg$TF)

    matches <- match_modules(regulons, modules, universe) |> filter(fdr < opt$fdr)
    write_tsv(matches, file.path(opt$outdir, sprintf("%s_regulon_module_matches_%s.tsv", cond, tag)))
    best <- matches |> group_by(TF) |> slice_min(p, n = opt$top, with_ties = FALSE) |> ungroup() |> arrange(TF, p)

    out <- file.path(opt$outdir, sprintf("%s_regulon_modules_%s.pdf", cond, tag))
    pdf(out, width = 11, height = 11)
    for (i in seq_len(nrow(best))) {
        mt <- best[i, ]
        suppressMessages(print(plot_match(mt, modules[[mt$module]], edges, regulons[[mt$TF]],
                                          filter(c1, module == mt$module))))
    }
    dev.off()
    unmatched <- setdiff(names(regulons), best$TF)
    message(sprintf("%s: %d significant regulon x module overlaps; plotted %d pages -> %s%s", cond,
                    nrow(matches), nrow(best), out,
                    if (length(unmatched)) paste0("; no matching module: ", paste(unmatched, collapse = ", ")) else ""))
}
