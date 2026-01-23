# This script performs differential expression analysis on miRNA data

###########################################################
###################### LIBRARY ############################
###########################################################
library(fastDummies)
library(limma)
library(EnhancedVolcano)
library(VennDiagram)

###########################################################
###################### MAIN ###############################
##########################################################
setwd("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\miRNA_sequencing")
load("input\\pheno_data_infection.RData")
load("input\\log2.cpm_whitout_lib.size.RData")
load("input\\meta_cc_miRNA_Braak.RE_22042025.Rdata")
load("input\\UKBBN_Braak_DEmiRNA_results_limma22042025.Rdata")

pheno_data_infection <- dummy_cols(pheno_data_infection, select_columns = c("Brain.Bank", "Batch"))
colnames(pheno_data_infection)[colnames(pheno_data_infection) == "Brain.Bank_Queen Sqaure"] <- "Brain.Bank_Queen_Square"

factor_list <- c("Gender",
                 "AD",
                 "Infection",
                 "Brain.Bank_Bristol",
                 "Brain.Bank_Edinburgh",
                 "Brain.Bank_Manchester",
                 "Brain.Bank_Queen_Square",
                 "Brain.Bank_Newcastle",
                 "Batch",
                 "Batch_1",
                 "Batch_2",
                 "Batch_3",
                 "Batch_4",
                 "Batch_5",
                 "Batch_6",
                 "Batch_7",
                 "Batch_8",
                 "Batch_9",
                 "Batch_10",
                 "Batch_11",
                 "Batch_12",
                 "Batch_13",
                 "Batch_14",
                 "Batch_15",
                 "Batch_16",
                 "Batch_18",
                 "Batch_19",
                 "Batch_20",
                 "Batch_21",
                 "Batch_22",
                 "Batch_23",
                 "Batch_24")

for(i in factor_list){
  print(i)
  pheno_data_infection[,i]<-as.factor(pheno_data_infection[,i])
}

# Build design matrix 
design <- model.matrix(~ AD * Infection +
                         Age +
                         Gender + 
                         Brain.Bank_Bristol +
                         Brain.Bank_Edinburgh +
                         Brain.Bank_Manchester +
                         Brain.Bank_Queen_Square +
                         #Brain.Bank_Newcastle +
                         fpkm_astrocytes +
                         fpkm_endothelial +
                         fpkm_microglia +
                         fpkm_neurons +
                         fpkm_OPC +
                         fpkm_oligodendrocytes
                         ,
                       data = pheno_data_infection)
colnames(design) <- make.names(colnames(design))

res_model <- as.matrix(do.call(rbind, lapply(rownames(log2.cpm_whitout_lib.size), function(row) {
  # Convert the row to a numeric vector
  y <- as.numeric(unlist(log2.cpm_whitout_lib.size[row, ]))
  
  fit <- lm(y ~ Age +
              Gender + 
              Brain.Bank_Bristol +
              Brain.Bank_Edinburgh +
              Brain.Bank_Manchester +
              Brain.Bank_Queen_Square +
              #Brain.Bank_Newcastle +
              fpkm_astrocytes +
              fpkm_endothelial +
              fpkm_microglia +
              fpkm_neurons +
              fpkm_OPC +
              fpkm_oligodendrocytes,
            data = pheno_data_infection)
  return(fit$residuals)
})))
row.names(res_model) <- row.names(log2.cpm_whitout_lib.size)
colnames(res_model) <- colnames(log2.cpm_whitout_lib.size)


pca_residuals <- prcomp(t(res_model))
pca.correlation(pca_residuals$x, pheno_cor, 10, "PCA_residuals.png")

# Fit the linear model and compute empirical Bayes statistics
fit <- lmFit(log2.cpm_whitout_lib.size, design)
fit <- eBayes(fit)

# Define the contrasts for the comparisons:
# 1. AD with vs. without infection: (Infection1 + AD1.Infection1)
# 2. Controls with vs. without infection: (Infection1)
# 3. AD vs. controls without infection: (AD1)
# 4. AD vs. controls with infection: (AD1 + AD1.Infection1)

contrast.matrix <- makeContrasts(
  AD_with_vs_without_infection      = Infection1 + AD1.Infection1,
  Control_with_vs_without_infection = Infection1,
  AD_vs_Control_without_infection   = AD1,
  AD_vs_Control_with_infection      = AD1 + AD1.Infection1,
  levels = design
)

# Fit the contrasts and compute statistics
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Extract top tables for each contrast without reordering (sort.by="none")
tt_AD_with_vs_without_infection      <- topTable(fit2, coef = "AD_with_vs_without_infection", number = Inf, sort.by = "none",
                                                 adjust.method = "fdr")
tt_Control_with_vs_without_infection <- topTable(fit2, coef = "Control_with_vs_without_infection", number = Inf, sort.by = "none",
                                                 adjust.method = "fdr")
tt_AD_vs_Control_no  <- topTable(fit2, coef = "AD_vs_Control_without_infection", number = Inf, sort.by = "none",
                                 adjust.method = "fdr")
tt_AD_vs_Control_inf <- topTable(fit2, coef = "AD_vs_Control_with_infection", number = Inf, sort.by = "none",
                                 adjust.method = "fdr")

# Significant genes from the comparisons
sign_AD_with_vs_without_infection      <- rownames(tt_AD_with_vs_without_infection[tt_AD_with_vs_without_infection$adj.P.Val<0.1,])
sign_Control_with_vs_without_infection <- row.names(tt_Control_with_vs_without_infection[tt_Control_with_vs_without_infection$adj.P.Val<0.05,]) 
sign_AD_vs_Control_no  <- rownames(tt_AD_vs_Control_no[tt_AD_vs_Control_no$adj.P.Val<0.05, ]) 
sign_AD_vs_Control_inf <- rownames(tt_AD_vs_Control_inf[tt_AD_vs_Control_inf$adj.P.Val<0.05,]) 

# Combine the results into one table.
# (We assume that the rows are in the same order across all topTable outputs.)
results_combined <- data.frame(
  Gene                        = row.names(tt_AD_vs_Control_inf),
  logFC_AD_vs_Control_inf     = tt_AD_vs_Control_inf$logFC,
  pvalue_AD_vs_Control_inf    = tt_AD_vs_Control_inf$adj.P.Val,
  logFC_AD_vs_Control_no      = tt_AD_vs_Control_no$logFC,
  pvalue_AD_vs_Control_no     = tt_AD_vs_Control_no$adj.P.Val,
  logFC_AD_with_vs_without_infection         = tt_AD_with_vs_without_infection$logFC,
  pvalue_AD_with_vs_without_infection        = tt_AD_with_vs_without_infection$adj.P.Val,
  logFC_Control_with_vs_without_infection     = tt_Control_with_vs_without_infection$logFC,
  pvalue_Control_with_vs_without_infection    = tt_Control_with_vs_without_infection$adj.P.Val
  
)

results_sorted <- results_combined[order(results_combined$pvalue_AD_vs_Control_inf), ]

uKBBN_signif <- rownames(top_table_UKBBN_2[top_table_UKBBN_2$adj.P.Val<0.05,])
colnames(top_table_UKBBN_2) <- paste0("ukBBN_",colnames(top_table_UKBBN_2))
meta_signif <- rownames(meta_results_final[meta_results_final[,"p.bonf"] <0.05,])
colnames(meta_results_final) <- paste0("meta_",colnames(meta_results_final))

mature_mirna_signif <- results_sorted[order(results_sorted$pvalue_AD_vs_Control_no),]
mature_mirna_signif <- mature_mirna_signif[mature_mirna_signif$pvalue_AD_vs_Control_no<0.05,"Gene"]

mature_mirna_signif_inf <- results_sorted[results_sorted$pvalue_AD_vs_Control_inf<0.05,"Gene"]

common_ukbbn <- intersect(uKBBN_signif,mature_mirna_signif)
common_meta <- intersect(meta_signif,mature_mirna_signif)
common_ukbbn_inf <- intersect(uKBBN_signif,mature_mirna_signif_inf)
common_meta_inf <- intersect(meta_signif,mature_mirna_signif_inf)

results_sorted <- merge(results_sorted,top_table_UKBBN_2[,c(1,5)], by.x="Gene", by.y="row.names", all.x =T)
results_sorted <- merge(results_sorted,meta_results_final[,c(1,9)], by.x="Gene", by.y="row.names", all.x =T)

write.csv(results_sorted, "results_sorted.csv")
save(mature_mirna_signif, file = "mature_mirna_signif.RData")
save(mature_mirna_signif_inf, file = "mature_mirna_signif_inf.RData")

# Volcano plot

# Define custom color vector based on logFC and adj.P.Val
fc_cutoff <- log2(1)
keyvals <- ifelse(
  (tt_AD_vs_Control_inf$adj.P.Val > 0.05),
  'grey',
  ifelse(tt_AD_vs_Control_inf$logFC < -fc_cutoff, 'blue', 'red')
)

keyvals[is.na(keyvals)] <- 'grey'

# Assign legend labels for colors
names(keyvals)[keyvals == 'red'] <- 'Upregulated'
names(keyvals)[keyvals == 'blue'] <- 'Downregulated'
names(keyvals)[keyvals == 'grey'] <- 'Not Significant'

# Generate the EnhancedVolcano plot
p <- EnhancedVolcano(tt_AD_vs_Control_inf,
                     lab = row.names(tt_AD_vs_Control_inf),
                     x = 'logFC',
                     y = 'adj.P.Val',
                     pCutoff = 0.05,  # Set FDR cutoff here
                     FCcutoff = fc_cutoff,
                     colCustom = keyvals,
                     legendLabels = c('Not Significant', 'Downregulated', 'Upregulated'),
                     title = NULL,
                     subtitle = '',
                     pointSize = 4.0,
                     labSize = 10,
                     labCol = 'black',
                     labFace = 'plain',
                     drawConnectors = T, arrowheads = F,
                     widthConnectors = 1.5,
                     lengthConnectors = 5,     
                     xlim = c(-2, 2), 
                     ylim= c(0,8),
                     axisLabSize = 24,
                     legendLabSize = 22,       # <- increase label size
                     legendIconSize = 6)

# Add a dashed horizontal line at -log10(0.1)
tiff("output\\plots\\volcano_plot_ADvsCTR_infection.tiff", 
     height = 1200, width = 1200)
p + geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black")
dev.off()

keyvals1 <- ifelse(
  (tt_AD_vs_Control_no$adj.P.Val > 0.05),
  'grey',
  ifelse(tt_AD_vs_Control_no$logFC < -fc_cutoff, 'blue', 'red')
)

keyvals1[is.na(keyvals1)] <- 'grey'

# Assign legend labels for colors
names(keyvals1)[keyvals1 == 'red'] <- 'Upregulated'
names(keyvals1)[keyvals1 == 'blue'] <- 'Downregulated'
names(keyvals1)[keyvals1 == 'grey'] <- 'Not Significant'
row.names(tt_AD_vs_Control_no[tt_AD_vs_Control_no$adj.P.Val < 0.05,])
# Generate the EnhancedVolcano plot
p <- EnhancedVolcano(tt_AD_vs_Control_no,
                     lab = row.names(tt_AD_vs_Control_no),
                     selectLab = head(mature_mirna_signif,10),
                     x = 'logFC',
                     y = 'adj.P.Val',
                     pCutoff = 0.05,  # Set FDR cutoff here
                     FCcutoff = fc_cutoff,
                     colCustom = keyvals1,
                     legendLabels = c('Not Significant', 'Downregulated', 'Upregulated'),
                     title = NULL,
                     subtitle = '',
                     pointSize = 4.0,
                     labSize = 10,
                     labCol = 'black',
                     labFace = 'plain',
                     drawConnectors = T, arrowheads = F,
                     widthConnectors = 1,
                     #lengthConnectors = 5,     
                     xlim = c(-2, 2), 
                     ylim= c(0,12),
                     axisLabSize = 24,
                     legendLabSize = 22,       # <- increase label size
                     legendIconSize = 6)

# Add a dashed horizontal line at -log10(0.1)
tiff("output\\plots\\volcano_plot_ADvsCTR_no_infection.tiff", 
     height = 1200, width = 1200)
p + geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black")
dev.off()
# Venn Diagram

intersect12 <- length(intersect(mature_mirna_signif, mature_mirna_signif_inf))
intersect13 <- length(intersect(mature_mirna_signif, meta_signif))
intersect23 <- length(intersect(mature_mirna_signif_inf, meta_signif))
intersect123 <- length(Reduce(intersect, list(mature_mirna_signif, mature_mirna_signif_inf, meta_signif)))

# Draw the triple Venn diagram
venn.plot <- draw.triple.venn(
  area1 = length(mature_mirna_signif),
  area2 = length(mature_mirna_signif_inf),
  area3 = length(meta_signif),
  n12 = intersect12,
  n13 = intersect13,
  n23 = intersect23,
  n123 = intersect123,
  category = c("AD vs. CTR without infection", "AD vs. CTR with infection", "Pishva et al. Meta-analysis, in preparation"),
  fill = c("pink", "#0262B2", "darkgreen"),
  alpha = 0.5,
  cat.pos = c(-20, 20, 180),
  cat.dist = c(0.08, 0.08, 0.08),
  cat.just = list(c(0.5, 0.5), c(0.5, 0.5), c(0.5, 0.5)),
  cex = 4,
  cat.cex = 2,
  scaled = FALSE
)
# Show the diagram
grid::grid.newpage()
grid::grid.draw(venn.plot)
