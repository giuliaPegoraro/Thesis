# Library 
library(igraph)
library(scales)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)

# Inputs 
# universe_genes: character vector of genes used in mRNA WGCNA and expressed
# targets_T: character vector of filtered target genes for the miRNA module
# modules_df: character vector of filtered target genes for the mRNA module

gene_expr_resp_inf<- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\RNA_sequencing\\input\\data\\Expression_data\\gene_expr_resp_inf_no_out.csv") 
yellow_mRNA_module <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\sncEnrichment\\input\\data\\yellow_module.csv")
tan_mRNA_module <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\sncEnrichment\\input\\data\\tan_module.csv")
red_mRNA_module <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\sncEnrichment\\input\\data\\red_module.csv")

module_genes <- removeVersion(yellow_mRNA_module$x)
universe_genes <- removeVersion(gene_expr_resp_inf$X)
targets_T <- unique(res_pink_module$target_ensembl)

# Sanity checks
if (length(universe_genes) == 0) stop("universe_genes is empty. Check 'gene_expr_resp_inf$X'.")
if (length(module_genes)   == 0) stop("module_genes is empty. Check 'yellow_mRNA_module$x'.")
if (length(targets_T)      == 0) stop("targets_T is empty. Check 'res_pink_module$target_ensembl' and ID types.")

# Restrict to universe
module_genes <- intersect(module_genes, universe_genes)
targets_T    <- intersect(targets_T, universe_genes)

if (length(module_genes) == 0) stop("After intersecting with universe, module_genes is empty.")
if (length(targets_T)    == 0) stop("After intersecting with universe, targets_T is empty.")

# Overlap + Fisher enrichment
N <- length(universe_genes)                        # universe size
K <- length(targets_T)                             # number of miRNA targets
n <- length(module_genes)                          # module size
x <- length(intersect(targets_T, module_genes))    # overlap

contingency <- matrix(
  c(x, K - x, n - x, N - n - (K - x)),
  nrow = 2,
  dimnames = list(c("in_module", "not_in_module"),
                  c("miR_target", "not_miR_target"))
)

ft <- fisher.test(contingency, alternative = "greater")
odds_ratio <- unname(ft$estimate)
jaccard    <- ifelse(K + n - x > 0, x / (K + n - x), 0)

cat(sprintf("\n--- Enrichment for mRNA module = yellow ---\n"))
cat(sprintf("Universe N=%d | Targets K=%d | Module n=%d | Overlap x=%d\n", N, K, n, x))
cat(sprintf("Fisher p(one-sided)=%.3e | OR=%.2f | Jaccard=%.3f\n\n",
            ft$p.value, odds_ratio, jaccard))

# Leading-edge genes (overlap)
leading_edge_genes <- sort(intersect(unlist(targets_T), unlist(module_genes)))

# Build a compact network (collapsed miRNA-module → genes → yellow-module)
miR_module_node <- "miRNA_module:WGCNA_miR_module"
mrna_module_node <- "mRNA_module:yellow"

edges <- rbind(
  data.frame(from = miR_module_node, to = leading_edge_genes,
             weight = 1, type = "miRmodule_to_gene", stringsAsFactors = FALSE),
  data.frame(from = leading_edge_genes, to = mrna_module_node,
             weight = 1, type = "gene_to_module", stringsAsFactors = FALSE)
)

nodes <- data.frame(
  name = unique(c(edges$from, edges$to)),
  kind = "gene",
  stringsAsFactors = FALSE
)
nodes$kind[nodes$name == miR_module_node]  <- "miRNA_module"
nodes$kind[nodes$name == mrna_module_node] <- "mRNA_module"

g <- graph_from_data_frame(edges, directed = TRUE, vertices = nodes)

# Visualization 
set.seed(1)
V(g)$color <- ifelse(V(g)$kind == "miRNA_module", "lightblue",
                     ifelse(V(g)$kind == "mRNA_module", "tomato", "grey80"))
V(g)$size  <- ifelse(V(g)$kind == "gene", 4, 12)
E(g)$width <- rescale(E(g)$weight, to = c(1, 3))

plot(g,
     layout = layout_with_fr(g),
     vertex.label = ifelse(V(g)$kind == "gene", NA, V(g)$name),
     vertex.label.cex = 0.9,
     edge.arrow.size = 0.3,
     main = "miRNA module → leading-edge genes → yellow mRNA module")

# Save outputs
enrichment_summary <- data.frame(
  module = "yellow",
  universe_N = N, targets_K = K, module_n = n, overlap_x = x,
  fisher_p = ft$p.value, odds_ratio = odds_ratio, jaccard = jaccard
)



