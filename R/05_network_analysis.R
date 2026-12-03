# Network comparison and summary statistics (single-patient + joint networks).

source("R/00_config.R")
suppressPackageStartupMessages(library(RobustRankAggreg))

adj  <- list()   # adj[[paste(id, n)]]
memb <- list()   # Louvain membership, same keys
for (n in cutoffs) for (id in all_ids) {
  k <- paste(id, n); adj[[k]] <- read_adj(id, n); memb[[k]] <- louvain(adj[[k]])
}

# --- 1. Edge Jaccard -------------------------------------------------------------------
for (n in cutoffs) {
  J <- outer(all_ids, all_ids, Vectorize(function(i, j) edge_jaccard(adj[[paste(i, n)]], adj[[paste(j, n)]])))
  dimnames(J) <- list(all_ids, all_ids)
  saveRDS(J, sprintf("results/jaccard_matrix_top%d.rds", n))
}

# --- 2. Communities --------------------------------------------------------------------
for (j in joint_ids) {
  m <- memb[[paste(j, 700)]]; d <- degree_of(adj[[paste(j, 700)]])
  tab <- data.frame(gene = names(m), community = as.integer(m), degree = as.integer(d[names(m)]))
  tab <- tab[order(tab$community, -tab$degree), ]
  write.csv(tab, sprintf("results/communities_%s_top700.csv", j), row.names = FALSE)
}
core_mac <- Reduce(intersect, lapply(joint_ids, function(j) { m <- memb[[paste(j, 700)]]; names(m)[m == 2] }))
core_trl <- Reduce(intersect, lapply(joint_ids, function(j) { m <- memb[[paste(j, 700)]]; names(m)[m == 1] }))

comm_all <- do.call(rbind, lapply(cutoffs, function(n) do.call(rbind, lapply(joint_ids, function(j) {
  m <- memb[[paste(j, n)]]; d <- degree_of(adj[[paste(j, n)]])
  data.frame(joint = j, genes_in_network = n, gene = names(m), community = as.integer(m),
             module = label_modules(m, core_mac, core_trl), degree = as.integer(d[names(m)]))
}))))
write.csv(comm_all, "results/communities_joint_networks_all_sizes.csv", row.names = FALSE)
print(table(comm_all$genes_in_network, comm_all$module))

# --- 3. Community stability (ARI) ---------------------------------------------------------
ari <- function(a, b) compare(a, b, method = "adjusted.rand")
for (n in cutoffs) {
  m <- lapply(all_ids, function(id) memb[[paste(id, n)]]); names(m) <- all_ids
  g <- names(m[[1]]); m <- lapply(m, function(x) x[g])
  A <- outer(all_ids, all_ids, Vectorize(function(i, j) ari(m[[i]], m[[j]]))); dimnames(A) <- list(all_ids, all_ids)
  saveRDS(A, sprintf("results/ari_matrix_top%d.rds", n))
  ss <- A[sample_ids, sample_ids][upper.tri(A[sample_ids, sample_ids])]
  jj <- A[joint_ids, joint_ids][upper.tri(A[joint_ids, joint_ids])]
  cat(sprintf("ARI %d genes: joint %.2f-%.2f, single-patient mean %.2f\n", n, min(jj), max(jj), mean(ss)))
}

# --- 4. Consensus hubs (RRA) -----------------------------------------------------------------
deg_joint <- lapply(cutoffs, function(n) lapply(setNames(joint_ids, joint_ids), function(j) degree_of(adj[[paste(j, n)]])))
names(deg_joint) <- cutoffs
hub_sets <- lapply(cutoffs, function(n) {
  lists <- lapply(deg_joint[[as.character(n)]], function(d) names(sort(d, decreasing = TRUE)))
  agg <- aggregateRanks(glist = lists, N = n, method = "RRA")
  head(agg$Name[order(agg$Score)], N_HUBS)
}); names(hub_sets) <- paste0("top", cutoffs)
saveRDS(hub_sets, "results/hub_sets.rds")

hub_union <- Reduce(union, hub_sets)
hub_tab <- data.frame(gene = hub_union)
for (n in cutoffs) {
  hub_tab[[paste0("mean_degree_top", n)]] <- sapply(hub_union, function(gn) {
    mean(sapply(deg_joint[[as.character(n)]], function(d) if (gn %in% names(d)) d[[gn]] else NA_real_), na.rm = TRUE) })
  hub_tab[[paste0("is_hub_top", n)]] <- hub_union %in% hub_sets[[paste0("top", n)]]
}
hub_tab <- hub_tab[order(-hub_tab$mean_degree_top700), ]
write.csv(hub_tab, "results/hub_degree_by_cutoff.csv", row.names = FALSE)
cat(sprintf("Hubs: %d distinct genes, %d hubs at all sizes\n", nrow(hub_tab),
            sum(hub_tab$is_hub_top300 & hub_tab$is_hub_top500 & hub_tab$is_hub_top700)))

