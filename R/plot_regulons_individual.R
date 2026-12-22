# One network plot per regulon: the TF in the centre, its targets on a circle around it,
# every target labelled. Targets that are transcription factors are coloured differently.
# A target that is a TF with its own regulon in the same network is drawn as a satellite
# just outside the circle, with its own targets around it (one level deep): purple edges
# go to its new targets, dashed purple edges to genes already in the plot (shared targets,
# or the centre TF itself when the two regulate each other).
#
# Usage (ggnet env):
#   Rscript plot_regulons_individual.R --wdir /path/to/data            # top 40 targets
#   Rscript plot_regulons_individual.R --wdir DIR --top 60             # top 60 targets per regulon
#   Rscript plot_regulons_individual.R --wdir DIR --top 0 --tfs STAT1 CREB3L1   # all targets, these TFs
#   Rscript plot_regulons_individual.R --wdir DIR --consensus          # consensus regulons
#   Rscript plot_regulons_individual.R --wdir DIR --consensus --rundir bcc_ganier --conditions healthy bcc
# The old positional form (`plot_regulons_individual.R 60 STAT1`) still works.
# Output: <cond>_regulons_individual.pdf in --outdir (default: the working directory).

suppressMessages({
    library(GGally); library(network); library(sna)
    library(ggplot2); library(dplyr); library(readr)
})
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(), value = TRUE)[1]))), "common_args.R"))

usage <- "Usage: Rscript plot_regulons_individual.R [options] [top] [TF ...]
  --wdir DIR         data directory [default /w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas]
  --conditions A B   networks to plot [default healthy disease]
  --consensus        use consensus regulons from <rundir>/recurrence/ instead of the single run
  --rundir DIR       with --consensus: run folder under --wdir [default multi_seed]
  --top N            targets per regulon, by weight; 0 = all [default 40]
  --sub-top N        targets shown per satellite regulon; 0 = all [default 25]
  --tfs TF ...       only these regulons [default all]
  --tf-list FILE     TF list used to colour targets [default ../resources/allTFs_hg38.txt]
  --outdir DIR       where to write the PDFs [default .]"

opt <- parse_opts(list(
    wdir = "/w5home/bmoore/sequencing/MSpurgeon/skin_disease_atlas",
    conditions = c("healthy", "disease"), rundir = "multi_seed",
    top = 40, `sub-top` = 25, tfs = character(0),
    `tf-list` = file.path(script_dir(), "..", "resources", "allTFs_hg38.txt"),
    outdir = "."
), flags = "consensus", usage = usage)

# backwards compatibility: `... 60 STAT1 CREB3L1` = --top 60 --tfs STAT1 CREB3L1
if (length(opt$positional)) {
    opt$top <- as.numeric(opt$positional[1])
    if (length(opt$positional) > 1) opt$tfs <- opt$positional[-1]
}

wdir      <- opt$wdir
tf_file   <- opt$`tf-list`
consensus <- opt$consensus
top_n     <- opt$top
only_tf   <- if (length(opt$tfs)) opt$tfs else NULL
top_sub   <- opt$`sub-top`
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

all_tfs <- readLines(tf_file)
cols <- c("regulon TF"            = "tomato",
          "target"                = "grey55",
          "target: TF"            = "royalblue",
          "target: TF w/ regulon" = "darkorchid")
edge_cols <- c(regulon = "grey70", satellite = "plum", shared = "darkorchid")

top_targets <- function(e, n) if (n > 0) slice_max(e, weight, n = n, with_ties = FALSE) else e

# positions on an arc around (cx, cy): m points spanning `span` radians centred on angle `mid`
arc <- function(m, cx, cy, r, mid, span) {
    a <- if (span >= 2 * pi) mid - 2 * pi * (seq_len(m) - 1) / m
         else if (m == 1) mid
         else mid + span / 2 - span * (seq_len(m) - 1) / (m - 1)
    data.frame(x = cx + r * cos(a), y = cy + r * sin(a), ang = a)
}

plot_regulon <- function(e, net_edges, reg_tfs) {
    hub <- e$TF[1]
    e <- arrange(e, desc(weight))
    n <- nrow(e)
    subs <- e$target[e$target %in% setdiff(reg_tfs, hub)]  # TFs to expand, in weight order
    k <- length(subs)

    # main circle (radius 1). Satellite TFs get evenly spaced slots; others fill the rest in
    # weight order, clockwise from 12 o'clock.
    sub_slot <- if (k) unique(floor((seq_len(k) - 0.5) * n / k) + 1) else integer(0)
    slot_tf  <- character(n)
    slot_tf[sub_slot] <- subs
    slot_tf[!seq_len(n) %in% sub_slot] <- setdiff(e$target, subs)
    main <- arc(n, 0, 0, 1, pi / 2, 2 * pi)
    nodes <- rbind(data.frame(name = hub, x = 0, y = 0, ang = NA, cx = 0, cy = 0, label = FALSE),
                   data.frame(name = slot_tf, main, cx = 0, cy = 0, label = !slot_tf %in% subs))
    edges <- data.frame(from = hub, to = e$target, weight = e$weight, kind = "regulon")

    # satellites: move the TF outward along its slot angle; its new targets go on an
    # outward-facing arc around it, its links to genes already drawn become "shared" edges
    for (s in subs) {
        se <- top_targets(filter(net_edges, TF == s), top_sub) |> arrange(desc(weight))
        new <- se$target[!se$target %in% nodes$name]
        r_loc <- max(0.35, length(new) * 0.14 / (4 * pi / 3))
        i <- match(s, nodes$name)
        a <- nodes$ang[i]
        R <- 1.55 + r_loc / 2
        nodes[i, c("x", "y")] <- c(R * cos(a), R * sin(a))
        if (length(new)) {
            pos <- arc(length(new), R * cos(a), R * sin(a), r_loc, a, 4 * pi / 3)
            nodes <- rbind(nodes, data.frame(name = new, pos, cx = R * cos(a), cy = R * sin(a),
                                             label = TRUE))
        }
        edges <- rbind(edges, data.frame(from = s, to = se$target, weight = se$weight,
                                         kind = ifelse(se$target %in% new, "satellite", "shared")))
    }

    recip <- edges$from[edges$to == hub]  # satellite TFs that also target the centre TF

    # build the network with explicit vertex and edge order
    net <- network.initialize(nrow(nodes), directed = TRUE)
    network.vertex.names(net) <- nodes$name
    shared <- edges[edges$kind == "shared", ]   # drawn as curves below, not by ggnet2
    wmax <- max(edges$weight)
    edges <- edges[edges$kind != "shared", ]
    add.edges(net, tail = match(edges$from, nodes$name), head = match(edges$to, nodes$name))
    type <- ifelse(nodes$name == hub, "regulon TF",
            ifelse(nodes$name %in% reg_tfs, "target: TF w/ regulon",
            ifelse(nodes$name %in% all_tfs, "target: TF", "target")))
    net %v% "type" <- type

    # ggnet2 rescales x and y to [0, 1] separately; coord_fixed() below undoes the stretch
    rx <- diff(range(nodes$x)); ry <- diff(range(nodes$y))
    sx <- function(x) (x - min(nodes$x)) / rx
    sy <- function(y) (y - min(nodes$y)) / ry

    big <- nodes$name == hub | nodes$name %in% subs
    p <- ggnet2(net, mode = as.matrix(nodes[, c("x", "y")]),
                color = "type", palette = cols,
                size = ifelse(nodes$name == hub, 20, ifelse(big, 15, 1.5)), max_size = 20, size.legend = FALSE,
                edge.size = 0.2 + 2.3 * edges$weight / wmax,
                edge.color = unname(edge_cols[edges$kind]),
                arrow.size = 4, arrow.gap = 0.012)

    # shared edges as curves bowing away from the centre, so they never pass through the hub
    # (a quadratic Bezier, end pulled back slightly so the arrowhead stays visible)
    curves <- do.call(rbind, lapply(seq_len(nrow(shared)), function(i) {
        p0 <- unlist(nodes[match(shared$from[i], nodes$name), c("x", "y")])
        p2 <- unlist(nodes[match(shared$to[i], nodes$name), c("x", "y")])
        d <- p2 - p0; len <- sqrt(sum(d^2))
        p2 <- p2 - d / len * 0.06
        perp <- c(-d[2], d[1]) / len
        mid <- (p0 + p2) / 2
        if (sum(mid * perp) < 0) perp <- -perp
        p1 <- mid + perp * 0.35 * len
        t <- seq(0, 1, length.out = 40)
        data.frame(id = i, w = shared$weight[i],
                   x = sx((1 - t)^2 * p0[1] + 2 * (1 - t) * t * p1[1] + t^2 * p2[1]),
                   y = sy((1 - t)^2 * p0[2] + 2 * (1 - t) * t * p1[2] + t^2 * p2[2]))
    }))
    if (!is.null(curves))
        p <- p + geom_path(data = curves, aes(x, y, group = id, linewidth = 0.2 + 2.3 * w / wmax),
                           colour = edge_cols[["shared"]], linetype = "dashed",
                           arrow = arrow(length = unit(2.5, "mm"), type = "closed"),
                           inherit.aes = FALSE, show.legend = FALSE) +
            scale_linewidth_identity()

    # labels outside each node, reading outward from the centre of its own circle
    lb <- nodes[nodes$label, ]
    a  <- atan2(lb$y - lb$cy, lb$x - lb$cx)
    left <- cos(a) < 0
    lab <- data.frame(x = sx(lb$x + 0.04 * cos(a)), y = sy(lb$y + 0.04 * sin(a)),
                      label = lb$name, type = type[match(lb$name, nodes$name)],
                      angle = ifelse(left, a * 180 / pi + 180, a * 180 / pi),
                      hjust = ifelse(left, 1, 0))
    inner <- nodes[big, ]
    fs <- if (nrow(nodes) > 80) 2.2 else 2.8

    p + geom_text(data = lab, aes(x, y, label = label, colour = type, angle = angle, hjust = hjust),
                  size = fs, show.legend = FALSE,
                  fontface = ifelse(lab$label %in% all_tfs, "bold", "plain")) +
        annotate("text", x = sx(inner$x), y = sy(inner$y), label = inner$name,
                 colour = "white", fontface = "bold", size = ifelse(inner$name == hub, 3.2, 2.6) * pmin(1, 6 / nchar(inner$name))) +
        coord_fixed(ratio = ry / rx, clip = "off") +
        scale_x_continuous(expand = expansion(mult = 0.12)) +
        scale_y_continuous(expand = expansion(mult = 0.12)) +
        labs(title = e$regulon[1],
             subtitle = paste0(
                 sprintf("%d targets%s", n, if (top_n > 0) sprintf(" (top %d by weight)", top_n) else ""),
                 if (k) sprintf("; satellite regulon%s %s (top %d targets each)",
                                if (k > 1) "s" else "", paste(subs, collapse = ", "), top_sub) else "",
                 if (length(recip)) sprintf("; reciprocal: %s also target%s %s",
                                paste(recip, collapse = ", "), if (length(recip) > 1) "" else "s", hub) else "",
                 if (consensus) "\nconsensus regulon (targets in >= 5 of 6 runs); edge width = mean GRNBoost2 importance; " else "\nedge width = GRNBoost2 importance; ", "dashed curve = satellite TF -> gene already shown")) +
        guides(size = "none", colour = guide_legend(override.aes = list(size = 4))) +
        theme(legend.position = "bottom", legend.title = element_blank(),
              axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
}

for (name in opt$conditions) {
    infile <- if (consensus) file.path(wdir, opt$rundir, "recurrence", paste0(name, "_consensus_regulons_long.tsv"))
              else file.path(wdir, paste0(name, "_regulons_long.tsv"))
    if (!file.exists(infile)) stop("no such file: ", infile, call. = FALSE)
    net_edges <- read_tsv(infile, show_col_types = FALSE) |>
        filter(TF != target)                    # drop the TF -> itself entry
    reg_tfs <- unique(net_edges$TF)             # TFs with their own regulon in this network
    edges <- if (is.null(only_tf)) net_edges else filter(net_edges, TF %in% only_tf)
    edges <- edges |> group_by(regulon) |> top_targets(top_n) |> ungroup()

    out <- file.path(opt$outdir, paste0(name, if (consensus) "_consensus" else "", "_regulons_individual.pdf"))
    pdf(out, width = 12, height = 12)
    for (r in sort(unique(edges$regulon)))
        suppressMessages(print(plot_regulon(filter(edges, regulon == r), net_edges, reg_tfs)))
    dev.off()
    message(sprintf("%s: %d regulons -> %s", name, length(unique(edges$regulon)), out))
}
