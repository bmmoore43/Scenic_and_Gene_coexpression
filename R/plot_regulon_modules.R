# Co-expression modules that correspond to each consensus regulon.
#
# For each condition, every consensus regulon (regulon_recurrence.py) is tested for overlap with
# every ClusterONE co-expression module from coexpr_modules.py mr (hypergeometric test against
# the genes in the co-expression network, BH FDR over all regulon x module pairs). The best
# matching modules per regulon are drawn as networks:
#   nodes        module genes, plus the regulon TF as a hub (red)
#   node colour  orange = consensus target of the regulon, grey = other module gene
#   edges        solid = co-expression (mutual-rank edge from the .abc file, width = weight):
#                  grey between module genes, green from the TF hub, purple from the TF hub to a
#                  consensus target (co-expressed and in the regulon);
#                dashed red = TF -> consensus target with no co-expression edge
#                The TF's co-expression edges are shown even when the TF is not in the module.
#   labels       TF genes in bold blue
# All ClusterONE modules of size >= --min-size are considered, not only those with ClusterONE
# p <= 0.05: that p tests how separate a module is from the rest of the network, not whether its
# genes are co-expressed. It is shown on each page.
#
# Usage (ggnet env):
#   Rscript plot_regulon_modules.R --wdir /path/to/data          # study-centred, decay 25 (default)
#   Rscript plot_regulon_modules.R --wdir DIR --center none      # uncentred, as a sensitivity check
#   Rscript plot_regulon_modules.R --wdir DIR --center sample --decay 5 --top 3
#   Rscript plot_regulon_modules.R --wdir DIR --rundir bcc_ganier --conditions healthy bcc
# Output in <wdir>/<rundir>/recurrence/plots/ (change with --outdir):
#   <cond>_regulon_module_matches_<center>_d<decay>.tsv   all significant regulon x module overlaps
#   <cond>_regulon_modules_<center>_d<decay>.pdf   one page per regulon x module

suppressMessages({
    library(GGally); library(network); library(sna)
    library(ggplot2); library(dplyr); library(readr)
})
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(), value = TRUE)[1]))), "common_args.R"))

usage <- "Usage: Rscript plot_regulon_modules.R [options]
  --wdir DIR         data directory [default /w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas]
  --conditions A B   networks to plot [default healthy disease]
  --rundir DIR       run folder with recurrence/ under --wdir [default multi_seed]
  --center WHICH     co-expression centring: none, study or sample [default study]
  --decay N          mutual-rank decay of the co-expression run [default 25]
  --top N            modules shown per regulon [default 2]
  --fdr P            BH FDR for a regulon x module overlap [default 0.05]
  --min-size N       smallest ClusterONE module considered [default 5]
  --min-overlap N    fewest shared genes for a match [default 3]
  --coexpr-dir DIR   co-expression runs under --wdir [default coexpression]
  --coexpr-cond C    co-expression condition name(s) to match against, if they differ from
                     --conditions: one name for all, or one per condition. Use this when a
                     subset network has no co-expression run of its own, e.g.
                     --rundir bcc_ganier --conditions healthy bcc --coexpr-cond healthy disease
  --tf-list FILE     TF list used to label TFs [default ../resources/allTFs_hg38.txt]
  --outdir DIR       where to write [default <wdir>/<rundir>/recurrence/plots]"

opt <- parse_opts(list(
    wdir = "/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas",
    conditions = c("healthy", "disease"), rundir = "multi_seed",
    center = "study", decay = 25, top = 2, fdr = 0.05, `min-size` = 5, `min-overlap` = 3,
    `coexpr-dir` = "coexpression", `coexpr-cond` = character(0),
    `tf-list` = file.path(script_dir(), "..", "resources", "allTFs_hg38.txt"),
    outdir = ""
), usage = usage)

wdir <- opt$wdir
tf_file <- opt$`tf-list`
if (!nzchar(opt$outdir)) opt$outdir <- file.path(wdir, opt$rundir, "recurrence", "plots")
run <- if (opt$center == "none") "mr" else paste0("mr_center-", opt$center)
# which co-expression run each condition is matched against
cx <- if (!length(opt$`coexpr-cond`)) opt$conditions else
      if (length(opt$`coexpr-cond`) == 1) rep(opt$`coexpr-cond`, length(opt$conditions)) else
      opt$`coexpr-cond`
if (length(cx) != length(opt$conditions))
    stop("--coexpr-cond needs one name, or one per --conditions", call. = FALSE)
names(cx) <- opt$conditions
all_tfs <- readLines(tf_file)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
tag <- sprintf("%s_d%03d", opt$center, as.integer(opt$decay))

edge_cols <- c("coexpression" = "grey70", "regulon only" = "tomato",
               "TF coexpression" = "forestgreen", "TF coexpression + regulon" = "purple")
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
    nodes <- union(tf, genes)
    tg <- setdiff(intersect(targets, genes), tf)
    co <- edges |> filter(a %in% nodes, b %in% nodes, a != b) |>
        mutate(other = ifelse(a == tf, b, a),
               kind = case_when(a != tf & b != tf ~ "coexpression",
                                other %in% tg ~ "TF coexpression + regulon",
                                TRUE ~ "TF coexpression")) |> select(-other)
    tf_co <- co |> filter(kind != "coexpression") |> mutate(o = ifelse(a == tf, b, a)) |> pull(o)
    ro <- setdiff(tg, tf_co)
    reg_e <- data.frame(a = rep(tf, length(ro)), b = ro, weight = rep(NA_real_, length(ro)), kind = rep("regulon only", length(ro)))
    # grey edges first so the TF's edges are drawn on top
    e <- bind_rows(co, reg_e) |> distinct(a, b, .keep_all = TRUE) |>
        arrange(factor(kind, c("coexpression", "regulon only", "TF coexpression", "TF coexpression + regulon")))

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
                edge.size = ifelse(e$kind == "regulon only", 0.5, 0.3 + 2.5 * e$weight / wmax),
                edge.color = unname(edge_cols[e$kind]),
                edge.lty = ifelse(e$kind == "regulon only", "dashed", "solid"))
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
                                       "co-expression: %s, decay %d; edge width = mutual-rank weight"),
                                mt$overlap, mt$module_size, mt$regulon_size, mt$p, mt$fdr,
                                if (tf %in% genes) paste(tf, "is in the module") else paste(tf, "itself is not in the module"),
                                c1$Quality, c1$`P-value`, opt$center, opt$decay)) +
        labs(caption = sprintf(paste0("Edges: grey = co-expression between module genes; green = %s co-expressed (not a consensus target);\n",
                                      "purple = %s co-expressed and consensus target (%d); dashed red = consensus target, no co-expression edge (%d)"),
                               tf, tf, sum(e$kind == "TF coexpression + regulon"), sum(e$kind == "regulon only"))) +
        guides(size = "none", colour = guide_legend(override.aes = list(size = 4))) +
        theme(legend.position = "bottom", legend.title = element_blank(),
              plot.caption = element_text(size = 8, hjust = 0))
}

for (cond in opt$conditions) {
    cxc <- cx[[cond]]
    if (cxc != cond) message(sprintf("%s regulons matched against the %s co-expression run", cond, cxc))
    stem <- file.path(wdir, opt$`coexpr-dir`, run, sprintf("%s_%s_d%03d", cxc, run, opt$decay))
    if (!file.exists(paste0(stem, ".abc"))) stop("no such file: ", paste0(stem, ".abc"), call. = FALSE)
    edges <- read_tsv(paste0(stem, ".abc"), col_names = c("a", "b", "weight"), show_col_types = FALSE)
    c1 <- read_csv(paste0(stem, ".modules.csv"), show_col_types = FALSE) |>
        filter(Size >= opt$`min-size`) |>
        mutate(module = sprintf("%s_N%03dM%05d", toupper(substr(cxc, 1, 1)), as.integer(opt$decay), Cluster))
    modules <- setNames(strsplit(c1$Members, " "), c1$module)
    universe <- union(edges$a, edges$b)

    reg <- read_tsv(file.path(wdir, opt$rundir, "recurrence", paste0(cond, "_consensus_regulons_long.tsv")),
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
