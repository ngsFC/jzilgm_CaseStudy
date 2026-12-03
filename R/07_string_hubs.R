# STRING support of the consensus hubs

source("R/00_config.R")
suppressPackageStartupMessages({ library(ggplot2); library(ggraph) })

STRING_SCORE <- 700
N_SHOW       <- 3
HOUSEKEEPING <- c("ACTB", "B2M", "EEF1A1", "TPT1", "TMSB10", "FTH1", "VIM", "LGALS1")
str_dir <- "data/string"; dir.create(str_dir, showWarnings = FALSE)

genes <- colnames(readRDS("data/macrophage_raw_top700_list_dense_6pts.rds")[[1]])
hubs  <- Reduce(intersect, readRDS("results/hub_sets.rds"))

# --- 1. STRING (cached) ------------------------------------------------------------------------------
string_api <- function(method, file, extra) {
  if (!file.exists(file)) {
    suppressPackageStartupMessages(library(httr))
    r <- POST(paste0("https://string-db.org/api/tsv/", method),
              body = c(list(identifiers = paste(genes, collapse = "\r"), species = "9606",
                            caller_identity = "jzilgm_case_study"), extra), encode = "form", timeout(300))
    stop_for_status(r)
    write.table(read.delim(text = content(r, "text", encoding = "UTF-8")), file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  read.delim(file)
}
map <- string_api("get_string_ids", file.path(str_dir, "string_id_mapping.tsv"), list(limit = "1", echo_query = "1"))
map <- map[!duplicated(map$queryItem), ]
se  <- string_api("network", file.path(str_dir, sprintf("string_edges_score%d.tsv", STRING_SCORE)),
                  list(required_score = as.character(STRING_SCORE)))
p2s <- setNames(map$queryItem, map$preferredName)
se$gene_A <- p2s[se$preferredName_A]; se$gene_B <- p2s[se$preferredName_B]
se <- se[se$gene_A %in% genes & se$gene_B %in% genes & se$gene_A != se$gene_B, ]

S <- matrix(FALSE, length(genes), length(genes), dimnames = list(genes, genes))
S[cbind(se$gene_A, se$gene_B)] <- TRUE; S <- S | t(S)

# --- 2. consensus network ----------------------------------------------------------------------------
adj_j <- lapply(setNames(joint_ids, joint_ids), function(j) {
  a <- as.matrix(read_adj(j, 700)) > 0; diag(a) <- FALSE; a[genes, genes] })
cons <- Reduce(`&`, adj_j)

mapped <- genes[genes %in% map$queryItem]; m <- length(mapped)
cm <- cons[mapped, mapped]; Sm <- S[mapped, mapped]

# --- 3. test per hub ---------------------------------------------------------------------------------
h <- intersect(hubs, mapped)
tab <- data.frame(gene = h, consensus_degree = rowSums(cm)[h], string_degree = rowSums(Sm)[h],
                  observed = rowSums(cm & Sm)[h])
tab$expected  <- round(tab$consensus_degree * tab$string_degree / (m - 1), 2)
tab$fold      <- round(tab$observed / tab$expected, 2)
tab$p_value   <- phyper(tab$observed - 1, tab$string_degree, m - 1 - tab$string_degree,
                        tab$consensus_degree, lower.tail = FALSE)
tab$fdr       <- p.adjust(tab$p_value, "BH")
tab$supported <- tab$fdr < PADJ_CUTOFF
tab$housekeeping <- tab$gene %in% HOUSEKEEPING
tab <- tab[order(tab$fdr, -tab$observed), ]
tab$discussed <- FALSE
tab$discussed[head(which(tab$supported & !tab$housekeeping), N_SHOW)] <- TRUE
tab$p_value <- signif(tab$p_value, 3); tab$fdr <- signif(tab$fdr, 3)
unm <- setdiff(hubs, mapped)
if (length(unm)) tab <- rbind(tab, data.frame(gene = unm, consensus_degree = NA, string_degree = NA, observed = NA,
                                              expected = NA, fold = NA, p_value = NA, fdr = NA, supported = NA,
                                              housekeeping = unm %in% HOUSEKEEPING, discussed = FALSE))
write.csv(tab, "results/string_hubs.csv", row.names = FALSE)
cat(sprintf("Consensus hubs: %d (%d mapped to STRING, m = %d genes); supported (FDR < %g): %d\n",
            length(hubs), length(h), m, PADJ_CUTOFF, sum(tab$supported, na.rm = TRUE)))
cat("Discussed:", paste(tab$gene[tab$discussed], collapse = ", "), "\n")

# --- 4. STRING interactions ----------------------------------
show <- tab$gene[tab$discussed]
si <- se[se$gene_A %in% show | se$gene_B %in% show, ]
si <- si[!duplicated(t(apply(si[, c("gene_A", "gene_B")], 1, sort))), ]
si$hub     <- ifelse(si$gene_A %in% show, si$gene_A, si$gene_B)
si$partner <- ifelse(si$gene_A %in% show, si$gene_B, si$gene_A)
for (j in joint_ids) si[[paste0("edge_", j)]] <- adj_j[[j]][cbind(si$gene_A, si$gene_B)]
si$jzilgm_consensus_edge <- cons[cbind(si$gene_A, si$gene_B)]
inter <- data.frame(hub = si$hub, partner = si$partner, string_combined_score = si$score,
                    experiments = si$escore, databases = si$dscore, textmining = si$tscore,
                    coexpression = si$ascore, neighborhood = si$nscore, fusion = si$fscore, cooccurrence = si$pscore,
                    si[, paste0("edge_", joint_ids)], jzilgm_consensus_edge = si$jzilgm_consensus_edge)
inter <- inter[order(match(inter$hub, show), -inter$jzilgm_consensus_edge, -inter$string_combined_score), ]
write.csv(inter, "results/string_hub_interactions.csv", row.names = FALSE)
cat(sprintf("STRING interactions of the discussed hubs: %d, %d also consensus edges\n",
            nrow(inter), sum(inter$jzilgm_consensus_edge)))

g <- graph_from_data_frame(data.frame(from = inter$hub, to = inter$partner, score = inter$string_combined_score,
                                      consensus = inter$jzilgm_consensus_edge), directed = FALSE)
V(g)$type <- ifelse(V(g)$name %in% show, "hub",
                    ifelse(V(g)$name %in% inter$partner[inter$jzilgm_consensus_edge], "cons", "string"))
ek <- c("STRING interaction and consensus JZILGM edge", "STRING interaction only")
E(g)$kind <- factor(ifelse(E(g)$consensus, ek[1], ek[2]), ek)
set.seed(3)
lay <- create_layout(g, layout = "fr", niter = 3000)
pN <- ggraph(lay) +
  geom_edge_link(aes(colour = kind, linetype = kind, width = score), alpha = 0.8) +
  geom_node_point(aes(fill = type), size = c(hub = 9, cons = 3.6, string = 2.6)[lay$type], shape = 21,
                  colour = "white", stroke = 0.4) +
  geom_node_text(aes(label = name), fontface = ifelse(lay$type == "hub", "bold.italic", "italic"),
                 size = ifelse(lay$type == "hub", 4.6, 3), repel = TRUE, bg.colour = "white", bg.r = 0.15,
                 min.segment.length = 0.3, segment.size = 0.2, max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  scale_edge_colour_manual(values = c("grey25", "grey70"), name = NULL) +
  scale_edge_linetype_manual(values = c("solid", "22"), name = NULL) +
  scale_edge_width(range = c(0.3, 1.2), name = "STRING combined score") +
  scale_fill_manual(values = c(hub = "#c0392b", cons = "grey35", string = "grey85"), breaks = c("hub", "cons", "string"),
                    labels = c("Hub discussed in the text", "Partner linked to a hub by a consensus JZILGM edge",
                               "Partner linked to a hub in STRING only"), name = NULL) +
  guides(fill = guide_legend(override.aes = list(size = 4), order = 1), edge_colour = guide_legend(order = 2),
         edge_linetype = guide_legend(order = 2)) +
  theme_void(base_size = 11) + theme(legend.position = "bottom", legend.box = "vertical")
ggsave("results/networks/string_hub_network.png", pN, width = 10, height = 10, dpi = 300, bg = "white")
ggsave("results/networks/string_hub_network.pdf", pN, width = 10, height = 10, bg = "white", device = cairo_pdf)
