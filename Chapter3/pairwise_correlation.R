##########################################################
###################### LIBRARY ##########################
##########################################################
library(ppcor)       
library(dplyr)
library(ggplot2)
library(pheatmap)

# ---------------------------------------------------------
# INPUTS :
# mirna_expr: numeric vector of miRNA-X expression across samples
# mRNA_expr: data.frame or matrix (samples x genes) with the 15 target genes
# covars: optional data.frame of covariates (samples x covariates) or NULL
# ---------------------------------------------------------

# Example: compute simple correlations (Pearson). 
# For partial correlation with covariates, replace cor.test with pcor.test inside a loop.
setwd("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\miRNA_sequencing\\")
pheno_data_infection_mirna <- read.csv("input\\data\\pheno_mirna_resp_infection.csv") 
pheno_data_infection_mrna <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\RNA_sequencing\\input\\data\\Metadata\\pheno_resp_infection.csv")
gene_expr_resp_inf<- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\RNA_sequencing\\input\\data\\Expression_data\\gene_expr_resp_inf_no_out.csv") 

rownames(gene_expr_resp_inf) <- removeVersion(gene_expr_resp_inf$X)
gene_expr_resp_inf <- gene_expr_resp_inf[,-1]
mirna_expr <- log2.cpm_whitout_lib.size["hsa-miR-375-3p",]
#mir_375_AD_vs_Control_inf <- strsplit(mir_375_AD_vs_Control_inf, ", ")
mRNA_expr <- t(gene_expr_resp_inf[rownames(gene_expr_resp_inf) %in% mir_375_AD_vs_Control_inf[[1]],])
#mRNA_expr <- t(gene_expr_resp_inf[rownames(gene_expr_resp_inf) %in% mirna_targets_AD_vs_Control_inf_list$`hsa-miR-375-3p`$target_ensembl,])

mRNA_expr <- mRNA_expr[rownames(mRNA_expr)%in% names(mirna_expr),]
mirna_expr <- mirna_expr[names(mirna_expr)%in% rownames(mRNA_expr)]

AD_CTR_inf_mirna<- pheno_data_infection_mirna[pheno_data_infection_mirna$Infection == "1","BBNId"]
AD_CTR_inf_mrna<- pheno_data_infection_mrna[pheno_data_infection_mrna$Infection == "1","BBNId"]
mRNA_expr <- mRNA_expr[row.names(mRNA_expr) %in% AD_CTR_inf_mrna,]
mirna_expr <- mirna_expr[names(mirna_expr) %in% AD_CTR_inf_mirna]

rownames(pheno_data_infection_mirna) <- pheno_data_infection_mirna$BBNId
covars<-pheno_data_infection_mirna[,colnames(pheno_data_infection_mirna) %in% c("Age", 
                                  "Gender" , 
                                  "Brain.Bank_Bristol" ,
                                  "Brain.Bank_Edinburgh" ,
                                  "Brain.Bank_Manchester" ,
                                  "Brain.Bank_Queen_Square", 
                                  "Brain.Bank_Newcastle" ,
                                  "fpkm_astrocytes", 
                                  "fpkm_endothelial" ,
                                  "fpkm_microglia" ,
                                  "fpkm_neurons", 
                                  "fpkm_OPC" ,
                                  "fpkm_oligodendrocytes")]

covars <- covars[rownames(covars) %in% names(mirna_expr),]
results <- lapply(colnames(mRNA_expr), function(gene) {
  x <- as.numeric(mirna_expr)
  y <- mRNA_expr[,gene]
  # Simple Pearson correlation
  ct <- pcor.test(as.numeric(x), as.numeric(y), as.data.frame(model.matrix(~ ., data = covars)[, -1, drop = FALSE]), method = "pearson")
  
  data.frame(
    Gene = gene,
    Correlation = ct$estimate,
    Pval = ct$p.value
  )
})

results_df <- bind_rows(results) %>%
  mutate(FDR = p.adjust(Pval, method = "BH"),
         Sig = ifelse(FDR < 0.05, "*", ""))

results_df <- results_df %>%
  left_join(targets_AD_vs_Control_inf[,colnames(targets_AD_vs_Control_inf) %in% c("target_ensembl","target_symbol")], 
            by = c("Gene" = "target_ensembl"))
results_df <- results_df[!duplicated(results_df),]
# Heatmap matrix
heatmap_mat <- matrix(results_df$Correlation,
                      nrow = 1,
                      dimnames = list("hsa-miR-375-3p", results_df$target_symbol))

# Annotation for significance
ann_text <- matrix(results_df$Sig,
                   nrow = 1,
                   dimnames = list(NULL, results_df$target_symbol))

# Plot heatmap
pheatmap((heatmap_mat),
         color = colorRampPalette(c("blue", "white", "red"))(50),
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         display_numbers = ann_text,
         number_color = "black",
         main = "Correlation of hsa-miR-375-3p with target DEGs",
         fontsize=10,
         number_size = 20)

