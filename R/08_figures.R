# All figures of the real-data application (STRING figures: R/07_string_hubs.R)
#
#  1. results/networks/jaccard_heatmap_panel.{png,pdf}    edge Jaccard, single + joint, 300/500/700
#  2. results/networks/ari_heatmap_panel.{png,pdf}        community ARI, single + joint, 300/500/700
#  3. results/networks/joint_networks_panel_3x3.{png,pdf} joint networks x gene-set size, communities
#  4. results/networks/hub_venn_cutoffs.{png,pdf}         consensus hubs across gene-set sizes

source("R/00_config.R")
suppressPackageStartupMessages({
  library(ggplot2); library(ggraph); library(patchwork); library(ggrepel)
  library(ggVennDiagram)
})

save_fig <- function(p, file, w, h, pdf = TRUE) {
  ggsave(paste0(file, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
  if (pdf) ggsave(paste0(file, ".pdf"), p, width = w, height = h, bg = "white", device = cairo_pdf)
}

# --- 1-2. Jaccard / ARI heatmap panels ----------------------------------------------------
heat_panel <- function(M, n, limits, fill_name, white_above, show_y = TRUE) {
  ids <- rownames(M)
  lab <- ifelse(grepl("^joint", ids), ids, short(ids))
  grp <- factor(ifelse(grepl("^joint", ids), "Joint", "Single patient"), c("Single patient", "Joint"))
  d <- expand.grid(i = seq_along(ids), j = seq_along(ids))
  d$x <- factor(lab[d$j], lab); d$y <- factor(lab[d$i], rev(lab))
  d$gx <- grp[d$j]; d$gy <- grp[d$i]
  d$val <- M[cbind(d$i, d$j)]; d$val[d$i == d$j] <- NA
  d$member <- mapply(function(a, b) (grepl("^joint", a) && b %in% members[[a]]) ||
                                    (grepl("^joint", b) && a %in% members[[b]]), ids[d$i], ids[d$j])
  ggplot(d, aes(x, y)) +
    geom_tile(aes(fill = val), colour = "white", linewidth = 0.6) +
    geom_tile(data = d[d$member, ], fill = NA, colour = "black", linewidth = 0.7, width = 0.94, height = 0.94) +
    geom_text(aes(label = ifelse(is.na(val), "", sprintf("%.2f", val)), colour = !is.na(val) & val > white_above), size = 2.9) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
    scale_fill_gradient(low = col_heat[["low"]], high = col_heat[["high"]], limits = limits,
                        oob = scales::squish, na.value = "grey92", name = fill_name) +
    facet_grid(gy ~ gx, scales = "free", space = "free", switch = "y") +
    labs(title = sprintf("Top %d genes", n), x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(), panel.spacing = unit(7, "pt"),
          strip.text = element_text(face = "bold", size = 9, colour = "grey25"),
          strip.text.y.left = element_text(angle = 90), strip.placement = "outside",
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5),
          axis.text.y = if (show_y) element_text(size = 8.5) else element_blank(),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 11))
}
heat_figure <- function(prefix, limits, fill_name, white_above) {
  ps <- lapply(seq_along(cutoffs), function(k) {
    n <- cutoffs[k]
    heat_panel(readRDS(sprintf("results/%s_matrix_top%d.rds", prefix, n)), n, limits, fill_name, white_above, show_y = k == 1)
  })
  wrap_plots(ps, nrow = 1) + plot_layout(guides = "collect") &
    theme(legend.position = "right", plot.background = element_rect(fill = "white", colour = NA))
}
save_fig(heat_figure("jaccard", c(0.25, 0.70), "Edge Jaccard", 0.5), "results/networks/jaccard_heatmap_panel", 16, 5.6)
save_fig(heat_figure("ari", c(0, 0.75), "Community ARI", 0.45), "results/networks/ari_heatmap_panel", 16, 5.6)

# --- 3. Joint networks, 3 x 3 panel ---------------------------------------------------------
memb700  <- lapply(joint_ids, function(j) { d <- read.csv(sprintf("results/communities_%s_top700.csv", j)); setNames(d$community, d$gene) })
core_mac <- Reduce(intersect, lapply(memb700, function(m) names(m)[m == 2]))
core_trl <- Reduce(intersect, lapply(memb700, function(m) names(m)[m == 1]))
col_main <- c(Translation = col_modules[["Translation/OXPHOS"]], Macrophage = col_modules[["Macrophage identity"]])

hub_tab   <- read.csv("results/string_hubs.csv")
hub_genes <- hub_tab$gene[hub_tab$discussed]
hub_show  <- hub_genes

net_panel <- function(jid, n) {
  g <- as_graph(read_adj(jid, n))
  set.seed(SEED); V(g)$comm <- as.integer(membership(cluster_louvain(g)))
  V(g)$degree <- degree(g)
  n_isolated <- sum(V(g)$degree == 0)
  g <- induced_subgraph(g, which(V(g)$degree > 0))

  comms <- sort(unique(V(g)$comm)); sizes <- sapply(comms, function(c) sum(V(g)$comm == c))
  ov_mac <- sapply(comms, function(c) jaccard(V(g)$name[V(g)$comm == c], core_mac))
  ov_trl <- sapply(comms, function(c) jaccard(V(g)$name[V(g)$comm == c], core_trl))
  lab <- setNames(rep(NA_character_, length(comms)), comms)
  lab[as.character(comms[which.max(ov_mac)])] <- "Macrophage"
  rest <- comms[is.na(lab)]
  if (length(rest)) lab[as.character(rest[which.max(ov_trl[match(rest, comms)])])] <- "Translation"
  others <- comms[is.na(lab)]; others <- others[order(-sizes[match(others, comms)])]
  other_names <- if (length(others)) paste0("Other ", seq_along(others)) else character(0)
  lab[as.character(others)] <- other_names
  V(g)$group <- unname(lab[as.character(V(g)$comm)])
  pal <- c(col_main, setNames(rep("grey60", length(others)), other_names))   # all other communities in one grey

  el <- as_edgelist(g, names = FALSE)
  same <- V(g)$comm[el[, 1]] == V(g)$comm[el[, 2]]
  E(g)$within <- same; E(g)$group <- ifelse(same, V(g)$group[el[, 1]], "between")
  set.seed(SEED); xy <- layout_with_fr(g, weights = ifelse(same, 1, 0.05), niter = 2000)
  V(g)$hub   <- V(g)$name %in% hub_genes
  V(g)$label <- ifelse(V(g)$name %in% hub_show, V(g)$name, NA_character_)
  ne <- ecount(g); a_in <- min(0.35, 60 / ne * 4); a_bt <- a_in / 4
  mem <- members[[jid]]
  size_txt <- paste(sort(sizes[sizes > 1], decreasing = TRUE), collapse = " / ")

  ggraph(g, layout = "manual", x = xy[, 1], y = xy[, 2]) +
    geom_edge_link(aes(filter = !within), colour = "grey55", alpha = a_bt, width = 0.15) +
    geom_edge_link(aes(filter = within, colour = group), alpha = a_in, width = 0.2, show.legend = FALSE) +
    geom_node_point(aes(fill = group, size = degree), shape = 21, colour = "white", stroke = 0.25) +
    geom_node_point(aes(filter = hub, size = degree), shape = 21, fill = NA, colour = "#c0392b", stroke = 1.3) +
    geom_node_text(aes(label = label), colour = "#c0392b", size = 3.6, fontface = "bold.italic",
                   repel = TRUE, bg.colour = "white", bg.r = 0.15, min.segment.length = 0,
                   segment.colour = "grey40", segment.size = 0.25, max.overlaps = Inf) +
    scale_fill_manual(values = pal, breaks = names(pal), name = NULL) +
    scale_edge_colour_manual(values = pal, guide = "none") +
    scale_size_continuous(range = c(0.6, 5), guide = "none") +
    coord_equal(clip = "off") +
    labs(title = sprintf("%s  ·  top %d genes", jid, n),
         subtitle = sprintf("%s\n%s edges%s\ncommunities: %s",
                            paste(sub("SCPCS000", "", mem), collapse = " + "), format(ne, big.mark = ","),
                            ifelse(n_isolated > 0, sprintf(" · %d unconnected genes", n_isolated), ""), size_txt)) +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
          plot.subtitle = element_text(size = 11, colour = "grey35", hjust = 0.5, lineheight = 1.1),
          legend.position = "none", plot.margin = margin(6, 6, 6, 6))
}
plots <- list(); for (jid in joint_ids) for (n in cutoffs) plots[[paste(jid, n)]] <- net_panel(jid, n)

legend_plot <- ggplot(data.frame(x = 1:3, y = 1, group = c("Translation", "Macrophage", "Other")), aes(x, y, fill = group)) +
  geom_point(shape = 21, size = 4, colour = "white") +
  scale_fill_manual(values = c(col_main, Other = "grey60"), breaks = c("Translation", "Macrophage", "Other"),
                    labels = c("Community 1", "Community 2", "Other communities"), name = NULL) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 5))) +
  theme_void() +
  theme(legend.position = "bottom", legend.text = element_text(size = 13, margin = margin(r = 28)),
        legend.key.spacing.x = unit(4, "pt"))
lg <- ggplotGrob(legend_plot)
shared_legend <- wrap_elements(full = lg$grobs[[grep("guide-box", sapply(lg$grobs, function(x) x$name))[1]]])
p4 <- wrap_plots(plots, ncol = 3) / shared_legend + plot_layout(heights = c(1, 0.03)) +
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", colour = NA)))
ggsave("results/networks/joint_networks_panel_3x3.png", p4, width = 15, height = 16, dpi = 300, bg = "white")
ggsave("results/networks/joint_networks_panel_3x3.pdf", p4, width = 15, height = 16, bg = "white")

# --- 4. Hub Venn diagram ----------------------------------------------------------------------
hub_sets <- readRDS("results/hub_sets.rds")
p5 <- ggVennDiagram(setNames(hub_sets, paste(cutoffs, "genes")), label = "count", set_size = 5, label_size = 5) +
  scale_fill_gradient(low = "#eaf4fd", high = "#1a5276") +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  theme(legend.position = "none")
save_fig(p5, "results/networks/hub_venn_cutoffs", 7, 6)
