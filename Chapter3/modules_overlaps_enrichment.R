##########################################################
###################### LIBRARY ###########################
##########################################################

# GO BP enrichment on overlap genes (miRNA targets ∩ mRNA modules)
# Plot ONLY significant terms (adj. p < 0.05); show TOP 10 in coloured barplots
# 

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
})

##########################################################
###################### FUNCTION ##########################
##########################################################
`%||%` <- function(a, b) if (!is.null(a)) a else b
removeVersion <- function(x) sub("\\.\\d+$", "", x %||% character(0))

# Files upload
gene_expr_resp_inf <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\RNA_sequencing\\input\\data\\Expression_data\\gene_expr_resp_inf_no_out.csv")
yellow_mRNA_module <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\sncEnrichment\\input\\data\\yellow_module.csv")
tan_mRNA_module    <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\sncEnrichment\\input\\data\\tan_module.csv")
red_mRNA_module    <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\sncEnrichment\\input\\data\\red_module.csv")

# Inputs 
# universe_genes: character vector of genes used in WGCNA and expressed
# targets_T     : character vector of filtered target genes for the miRNA BLUE module
universe_genes <- removeVersion(gene_expr_resp_inf$X)
targets_T <- unique(res_pink_module$target_ensembl)
targets_T <- unique(removeVersion(targets_T))

stopifnot(length(universe_genes) > 0, length(targets_T) > 0)

# Restrict to expressed universe
targets_T <- intersect(targets_T, universe_genes)
if (length(targets_T) == 0) stop("After intersecting with universe, targets_T is empty.")

# Gather module gene vectors (column 'x' in your CSVs)
module_list <- list(
  yellow = removeVersion(yellow_mRNA_module$x),
  tan    = removeVersion(tan_mRNA_module$x),
  red    = removeVersion(red_mRNA_module$x)
)
module_list <- lapply(module_list, function(v) intersect(v, universe_genes))

# ID mapping (Ensembl → Entrez)
map_to_entrez <- function(ensembl_vec) {
  ensembl_vec <- unique(ensembl_vec)
  if (length(ensembl_vec) == 0) return(tibble(ENSEMBL = character(), ENTREZID = character()))
  suppressMessages(
    bitr(ensembl_vec, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  ) %>% distinct()
}

universe_entrez <- map_to_entrez(universe_genes)
targets_entrez  <- map_to_entrez(targets_T)
if (nrow(universe_entrez) == 0) stop("Universe could not be mapped to Entrez. Check species/ID type.")
if (nrow(targets_entrez)  == 0) stop("targets_T could not be mapped to Entrez. Check ID type.")

#  Enrichment (GO:BP only) 
run_go_bp <- function(entrez_ids, background_ids, p_cut = 1, q_cut = 0.05) {
  if (length(entrez_ids) < 3) return(NULL)
  enrichGO(
    gene          = entrez_ids,
    universe      = background_ids,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cut,
    qvalueCutoff  = q_cut,
    readable      = TRUE
  )
}

# Plotting helper (only significant, colour by -log10(adj p), TOP 10)
save_bp_barplot <- function(ego, title, outfile, topn = 10, sig_cut = 0.05) {
  if (is.null(ego)) {
    message(sprintf("No enrichment object for %s; skipping.", title))
    return(invisible(NULL))
  }
  df_full <- as.data.frame(ego)
  if (nrow(df_full) == 0) {
    message(sprintf("No rows for %s; skipping.", title)); return(invisible(NULL))
  }
  
  # keep only significant (by adjusted p-value), then cap to top N
  df_sig <- df_full %>%
    filter(p.adjust < sig_cut) %>%
    arrange(p.adjust) %>%
    slice_head(n = min(topn, nrow(.)))
  
  if (nrow(df_sig) == 0) {
    message(sprintf("No significant GO:BP terms for %s at adj. p < %.3f; skipping plot.", title, sig_cut))
    return(invisible(NULL))
  }
  
  # Rebuild an enrichResult limited to the selected rows so barplot shows exactly TOP N
  ego_top <- ego
  ego_top@result <- df_sig
  
  # Use qvalue coloring if present; otherwise fall back to p.adjust
  use_color <- if ("qvalue" %in% colnames(df_sig) && any(!is.na(df_sig$qvalue))) "qvalue" else "p.adjust"
  
  p <- barplot(
    ego_top,
    showCategory = nrow(df_sig),
    title = title,
    color = use_color
  ) +
    theme(
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16),
      axis.title  = element_text(size = 24)
    )
  
  ggsave(outfile, plot = p, width = 10, height = 8, dpi = 300)
  invisible(df_sig)
}
# Output dir
outdir <- "enrichment_outputs"
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

summary_rows <- list()
sig_cutoff <- 0.05

# Main loop per module
for (mod_name in names(module_list)) {
  mod_genes <- module_list[[mod_name]]
  if (length(mod_genes) == 0) {
    message(sprintf("[%s] Module empty after intersecting with universe; skipping.", mod_name))
    next
  }
  
  overlap_ensembl <- intersect(mod_genes, targets_T)
  overlap_entrez  <- map_to_entrez(overlap_ensembl)
  
  N <- length(unique(universe_genes))
  K <- length(unique(targets_T))
  n <- length(unique(mod_genes))
  x <- length(unique(overlap_ensembl))
  
  message(sprintf("\n--- %s ---", mod_name))
  message(sprintf("Universe N=%d | Targets K=%d | Module n=%d | Overlap x=%d", N, K, n, x))
  
  if (x < 3) {
    message("Too few overlap genes for stable enrichment; saving counts only.")
  }
  
  genes_vec    <- overlap_entrez$ENTREZID
  universe_vec <- unique(universe_entrez$ENTREZID)
  
  ego_bp <- run_go_bp(genes_vec, universe_vec, p_cut = sig_cutoff)
  
  # Save overlap list
  write_csv(tibble(ENSEMBL = overlap_ensembl),
            file.path(outdir, sprintf("%s_overlap_ensembl.csv", mod_name)))
  
  # Save only significant GO:BP rows (useful for tables)
  if (!is.null(ego_bp)) {
    df_bp <- as.data.frame(ego_bp)
    df_bp_sig <- df_bp %>% filter(p.adjust < sig_cutoff) %>%
      arrange(p.adjust) %>%
      slice_head(n = min(10, nrow(.)))             # also save TOP 10 significant in CSV
    write_csv(df_bp_sig, file.path(outdir, sprintf("%s_GO_BP_sig_top10.csv", mod_name)))
  }
  
  # Save barplot (TOP 10 significant)
  save_bp_barplot(
    ego_bp,
    sprintf("GO:BP — miRNA pink × mRNA %s overlap (x=%d)", mod_name, x),
    file.path(outdir, sprintf("%s_GO_BP_barplot.png", mod_name)),
    topn = 10,
    sig_cut = sig_cutoff
  )
  
  # Collect summary row
  summary_rows[[mod_name]] <- tibble(
    module     = mod_name,
    universe_N = N,
    targets_K  = K,
    module_n   = n,
    overlap_x  = x
  )
}

# Save a summary
bind_rows(summary_rows) %>%
  arrange(desc(overlap_x)) %>%
  write_csv(file.path(outdir, "enrichment_overlap_summary.csv"))

message("\nDone. TOP 10 significant GO:BP terms saved to '*_GO_BP_sig_top10.csv' and plotted.")
