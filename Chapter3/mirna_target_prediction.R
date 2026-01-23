##########################################################
###################### LIBRARY ###########################
##########################################################
if (!requireNamespace("multiMiR", quietly = TRUE))
  BiocManager::install("multiMiR")
if (!requireNamespace("clusterProfiler", quietly = TRUE))
  BiocManager::install("clusterProfiler")
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
  BiocManager::install("org.Hs.eg.db")

library(multiMiR)
library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)
library(msigdbr)

##########################################################
###################### FUNCTION ##########################
##########################################################

run_mirna_enrichment <- function(mirna_targets_list, top_terms = 10, p_cutoff = 0.05, q_cutoff = 0.05) {
  
  enrichment_plots <- list()
  
  for (mirna in names(mirna_targets_list)) {
    
    gene_symbols <- unique(mirna_targets_list[[mirna]]$target_symbol)
    
    # GO enrichment analysis
    go_result <- enrichGO(
      gene          = gene_symbols,
      OrgDb         = org.Hs.eg.db,
      keyType       = "SYMBOL",
      ont           = "BP",
      pAdjustMethod = "fdr",
      pvalueCutoff  = p_cutoff,
      qvalueCutoff  = q_cutoff,
      readable      = TRUE
    )
    
    # Skip if no enriched terms
    if (is.null(go_result) || nrow(go_result) == 0) next
    
    # Create dotplot
    plot <- dotplot(go_result, showCategory = top_terms) +
      ggtitle(paste("GO BP Enrichment for", mirna)) +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
    
    enrichment_plots[[mirna]] <- plot
  }
  
  return(enrichment_plots)
}


run_mirna_msigdb_enrichment <- function(mirna_targets_list, top_terms = 10, p_cutoff = 0.05, q_cutoff = 0.05) {
  
  enrichment_plots <- list()
  
  msigdb_cp <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP")
  
  msigdb_list <- msigdb_cp %>% dplyr::select(gs_name, gene_symbol)
  
  for (mirna in names(mirna_targets_list)) {
    
    gene_symbols <- unique(mirna_targets_list[[mirna]]$target_symbol)
    
    # Enrichment analysis
    enrich_res <- tryCatch(
      enricher(
        gene = gene_symbols,
        TERM2GENE = msigdb_list,
        pvalueCutoff = p_cutoff,
        qvalueCutoff = q_cutoff
      ),
      error = function(e) return(NULL)
    )
    
    if (is.null(enrich_res) || nrow(enrich_res) == 0) next
    
    # Generate enrichment plot
    plot <- dotplot(enrich_res, showCategory = top_terms) +
      ggtitle(paste("MSigDB Canonical Pathway Enrichment for", mirna)) +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
    
    enrichment_plots[[mirna]] <- plot
  }
  
  return(enrichment_plots)
}

run_mirna_kegg_enrichment <- function(mirna_targets_list, top_terms = 10, p_cutoff = 0.05, q_cutoff = 0.2) {
  
  enrichment_plots <- list()
  
  for (mirna in names(mirna_targets_list)) {
    
    gene_symbols <- unique(mirna_targets_list[[mirna]]$target_symbol)
    
    # Convert to Entrez IDs
    entrez_ids <- tryCatch(
      bitr(gene_symbols,
           fromType = "SYMBOL",
           toType = "ENTREZID",
           OrgDb = org.Hs.eg.db),
      error = function(e) return(NULL)
    )
    
    if (is.null(entrez_ids) || nrow(entrez_ids) == 0) next
    
    # KEGG enrichment
    enrich_res <- tryCatch(
      enrichKEGG(
        gene          = entrez_ids$ENTREZID,
        organism      = 'hsa',
        pvalueCutoff  = p_cutoff,
        qvalueCutoff  = q_cutoff
      ),
      error = function(e) return(NULL)
    )
    
    if (is.null(enrich_res) || nrow(enrich_res) == 0) next
    
    # Convert Entrez IDs to readable symbols for plotting
    enrich_res <- setReadable(enrich_res, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    
    # Create dotplot
    plot <- dotplot(enrich_res, showCategory = top_terms) +
      ggtitle(paste("KEGG Pathway Enrichment for", mirna)) +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
    
    enrichment_plots[[mirna]] <- plot
  }
  
  return(enrichment_plots)
}

removeVersion <- function(genes){
  gene_list <- strsplit((genes),"\\.")
  gene_list <- lapply(1:length(gene_list), function(x){ gene_list[[x]][[1]]})
}

compare_mirna_targets_overlap <- function(mirna_targets_list, user_gene_list) {
  user_genes <- unique(user_gene_list)
  
  comparison_results <- lapply(names(mirna_targets_list), function(mirna) {
    
    df <- mirna_targets_list[[mirna]]
    
    mirna_ensembl <- unique(df$target_ensembl)
    common_ensembl <- intersect(mirna_ensembl, user_genes)
    
    # Get corresponding gene symbols
    gene_symbols <- df$target_symbol[match(common_ensembl, df$target_ensembl)]
    
    data.frame(
      miRNA = mirna,
      n_overlap = length(common_ensembl),
      overlapping_ensembl = paste(sort(common_ensembl), collapse = ", "),
      overlapping_symbols = paste(sort(gene_symbols), collapse = ", ")
    )
  })
  
  do.call(rbind, comparison_results)
}

##########################################################
###################### MAIN ##############################
##########################################################
setwd("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\miRNA_sequencing\\")
load("mature_mirna_signif.RData")
load("mature_mirna_signif_inf.RData")
signif_genes <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\RNA_sequencing\\output\\data\\results_limma.csv")

res_AD_vs_Control_no <- get_multimir(mirna = mature_mirna_signif,org = "hsa", table = "validated", legacy.out = FALSE)
targets_AD_vs_Control_no <- res_AD_vs_Control_no@data

res_AD_vs_Control_inf <- get_multimir(mirna = mature_mirna_signif_inf, org = "hsa", table = "validated", legacy.out = FALSE)
targets_AD_vs_Control_inf <- res_AD_vs_Control_inf@data

res_pink_module <- get_multimir(mirna = pink_module, org = "hsa", table = "validated", legacy.out = FALSE)
res_pink_module <- res_pink_module@data

res_blue_module <- get_multimir(mirna = blue_module, org = "hsa", table = "validated", legacy.out = FALSE)
res_blue_module <- res_blue_module@data

res_green_module <- get_multimir(mirna = green_module, org = "hsa", table = "validated", legacy.out = FALSE)
res_green_module <- res_green_module@data

write.table(res_pink_module$target_symbol, "output\\data\\pink_module_target_symbol.txt", quote = F, row.names = F)
write.table(res_blue_module$target_symbol, "output\\data\\blue_module_target_symbol.txt", quote = F, row.names = F)
write.table(res_green_module$target_symbol, "output\\data\\green_module_target_symbol.txt", quote = F, row.names = F)

# Remove rows with missing gene symbols 
targets_AD_vs_Control_no <- targets_AD_vs_Control_no[!is.na(targets_AD_vs_Control_no$target_symbol), ]
targets_AD_vs_Control_inf <- targets_AD_vs_Control_inf[!is.na(targets_AD_vs_Control_inf$target_symbol), ]

# Split by miRNA and deduplicate by gene symbol
mirna_targets_AD_vs_Control_no_list <- lapply(split(targets_AD_vs_Control_no, targets_AD_vs_Control_no$mature_mirna_id), function(df) {
  df_unique <- df[!duplicated(df$target_symbol), ]
  df_unique
})

mirna_targets_AD_vs_Control_inf_list <- lapply(split(targets_AD_vs_Control_inf, targets_AD_vs_Control_inf$mature_mirna_id), function(df) {
  df_unique <- df[!duplicated(df$target_symbol), ]
  df_unique
})

mirna_targets_pink_module <- lapply(split(res_pink_module, res_pink_module$mature_mirna_id), function(df) {
  df_unique <- df[!duplicated(df$target_symbol), ]
  df_unique
})

mirna_targets_blue_module <- lapply(split(res_blue_module, res_blue_module$mature_mirna_id), function(df) {
  df_unique <- df[!duplicated(df$target_symbol), ]
  df_unique
})

mirna_targets_green_module <- lapply(split(res_green_module, res_green_module$mature_mirna_id), function(df) {
  df_unique <- df[!duplicated(df$target_symbol), ]
  df_unique
})
# Compare results with significant genes of transcriptomic analysis

signif_genes_AD_vs_CTR_inf <- signif_genes[signif_genes$pvalue_AD_vs_Control_inf < 0.05, "ensembl_gene_id_version"]
signif_genes_AD_vs_CTR_no <- signif_genes[signif_genes$pvalue_AD_vs_Control_no < 0.05, "ensembl_gene_id_version"]

signif_genes_AD_vs_CTR_inf <- unlist(removeVersion(signif_genes_AD_vs_CTR_inf))
signif_genes_AD_vs_CTR_no <- unlist(removeVersion(signif_genes_AD_vs_CTR_no))

overlap_AD_vs_Control_inf <- compare_mirna_targets_overlap(mirna_targets_AD_vs_Control_inf_list, signif_genes_AD_vs_CTR_inf)
overlap_AD_vs_Control_no <- compare_mirna_targets_overlap(mirna_targets_AD_vs_Control_no_list, signif_genes_AD_vs_CTR_no)

# Enrichment analysis
plots_AD_vs_Control_no <- run_mirna_enrichment(mirna_targets_AD_vs_Control_no_list)
plots_AD_vs_Control_inf <- run_mirna_enrichment(mirna_targets_AD_vs_Control_inf_list)

msigdb_AD_vs_Control_no <- run_mirna_msigdb_enrichment(mirna_targets_AD_vs_Control_no_list)
msigdb_AD_vs_Control_inf <- run_mirna_msigdb_enrichment(mirna_targets_AD_vs_Control_inf_list)

plots_kegg_AD_vs_Control_no <- run_mirna_kegg_enrichment(mirna_targets_AD_vs_Control_no_list)
plots_kegg_AD_vs_Control_inf <- run_mirna_kegg_enrichment(mirna_targets_AD_vs_Control_inf_list)

plots_pink <- run_mirna_enrichment(mirna_targets_pink_module)
plots_pink_kegg <- run_mirna_kegg_enrichment(mirna_targets_pink_module)

plots_blue <- run_mirna_enrichment(mirna_targets_blue_module)
plots_blue_kegg <- run_mirna_kegg_enrichment(mirna_targets_blue_module)

plots_green <- run_mirna_enrichment(mirna_targets_green_module)
plots_green_kegg <- run_mirna_kegg_enrichment(mirna_targets_green_module)

mir_375_AD_vs_Control_inf <- overlap_AD_vs_Control_inf[overlap_AD_vs_Control_inf$miRNA == "hsa-miR-375-3p","overlapping_ensembl"]
