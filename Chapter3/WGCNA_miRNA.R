###########################################################
###################### LIBRARY ############################
###########################################################
library(fastDummies)
library(WGCNA)
library(magrittr)
###########################################################
###################### FUNCTION ###########################
###########################################################
############
#
# Calculate pick soft threshold
# Input:
# -expr_matrix: matrix/dataFrame containing the expression data 
#
############

calculate_power <- function(expr_matrix){
  allowWGCNAThreads()          # allow multi-threading (optional)
  
  # Choose a set of soft-thresholding powers
  powers = c(c(1:10), seq(from = 12, to = 20, by = 2))
  
  # Call the network topology analysis function
  sft = pickSoftThreshold(
    t(expr_matrix), 
    powerVector = powers,
    verbose = 5
  )
  
  par(mfrow = c(1,2));
  cex1 = 1.5;
  
  plot(sft$fitIndices[, 1],
       -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
       xlab = "Soft Threshold (power)",
       ylab = "Scale Free Topology Model Fit, signed R^2",
       main = paste("Scale independence")
  )
  text(sft$fitIndices[, 1],
       -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
       labels = powers, cex = cex1, col = "red"
  )
  abline(h = 0.90, col = "red")
  plot(sft$fitIndices[, 1],
       sft$fitIndices[, 5],
       xlab = "Soft Threshold (power)",
       ylab = "Mean Connectivity",
       type = "n",
       main = paste("Mean connectivity")
  )
  text(sft$fitIndices[, 1],
       sft$fitIndices[, 5],
       labels = powers,
       cex = cex1, col = "red")
  return(sft)
}
##########
#
# Perform WGCNA:
# Input:
# - expr_matrix: matrix/dataFrame containing the expression data 
# - power: integer indicating soft pick threshold
# - max_Block_size: integer indicating the maximum block size
#
##########
perform_WCGNA <- function(expr_matrix, power, max_Block_Size){
  picked_power = power
  temp_cor <- cor       
  cor <- WGCNA::cor         # Force it to use WGCNA cor function (fix a namespace conflict issue)
  netwk <- blockwiseModules(t(expr_matrix),                # <= input here
                            
                            # == Adjacency Function ==
                            power = picked_power,                # <= power here
                            networkType = "signed",
                            
                            # == Tree and Block Options ==
                            deepSplit = 2,
                            pamRespectsDendro = F,
                            #detectCutHeight = 0.75,
                            minModuleSize = 10,
                            maxBlockSize = max_Block_Size,
                            #checkMissingData = T,
                            
                            # == Module Adjustments ==
                            reassignThreshold = 0,
                            mergeCutHeight = 0.15,
                            
                            # == TOM == Archive the run results in TOM file (saves time)
                            saveTOMs = T,
                            saveTOMFileBase = "ER",
                            
                            # == Output Options
                            numericLabels = T,
                            verbose = 3)
  cor <- temp_cor
  return(netwk)
}
##########
#
# Plots hierarchical clustering dendogram
# Input:
# - netwk: list of components resulting from the WGCNA   
# - mergedColors: dataframe containg the colours of the modules
#
##########
plot_dendogram <- function(netwk, mergedColors){
  plotDendroAndColors(
    netwk$dendrograms[[1]],
    mergedColors[netwk$blockGenes[[1]]],
    "Module colors",
    dendroLabels = FALSE,
    hang = 0.03,
    addGuide = TRUE,
    guideHang = 0.05 )
  
}
#############
#
# The function creates a heatmap containing the correlation and p-value between traits and modules  
# Input:
# -netwk: list containg the results of the WGCNA
# -pheno_data: data frame containing phenotypes data
# -residuals: list of covariates
# -trait_list: list containt the trait fro the correlation
# -path:character containing the path to save the file
# -title: character containing the file name
#
#############

heatmap.WGCNA <- function(netwk, pheno_data,residuals, trait_list, path ,title){
  ##### look at the modules
  
  # Convert labels to colors for plotting
  
  mergedColors = labels2colors(netwk$colors)
  # Plot the dendrogram and the module colors underneath
  #png(paste0(path, "dendpogram.png"), width = 3000, height = 2000, res = 300)
  plot_dendogram(netwk,mergedColors)
  #dev.off()
  ##### Create file with modules
  
  module_df <- data.frame(
    gene_id = names(netwk$colors),
    colors = labels2colors(netwk$colors)
  )
  
  # Get Module Eigengenes (representative of the gene expression profiles in a module) per cluster
  
  MEs0 <- moduleEigengenes(t(residuals), mergedColors)$eigengenes
  
  # Reorder modules so similar modules are next to each other
  
  MEs0 <- orderMEs(MEs0)
  module_order <- names(MEs0) %>% gsub("ME","", .)
  colnames(MEs0) <- module_order
  
  trait_df <- pheno_data[,trait_list]
  trait_df <- apply(trait_df,2,as.numeric)
  row.names(trait_df) <- pheno_data$BBNId
  
  
  if(!identical(rownames(trait_df),rownames(MEs0))){
    print("IDs have different order")
    trait_df <- trait_df[match(rownames(MEs0),rownames(trait_df)),]
  }
  
  ### Calculate correlation between traits and modules
  
  MEs0 <- MEs0[,-which(colnames(MEs0)=="grey")]
  moduleTraitCor = stats::cor(MEs0, trait_df, use = "p", method = "pearson");
  moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nrow(MEs0))
  
  # Create heatmap
  
  #png(paste0(path, title), width = 3000, height = 2000, res = 300)  # Increase resolution and dimensions
  textMatrix = paste(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")", sep = "")
  dim(textMatrix) = dim(moduleTraitCor)
  
  # Adjust margins and font sizes
  par(mar = c(10, 10, 5, 5), cex.main = 1.5, cex.axis = 1, cex.lab = 0.7)  # Decrease margins and adjust font sizes
  
  # Plot the heatmap
  labeledHeatmap(
    Matrix = moduleTraitCor,
    xLabels = colnames(trait_df),
    yLabels = names(MEs0),
    ySymbols = names(MEs0),
    colorLabels = FALSE,
    colors = colorRampPalette(c("blue", "white", "red"))(50),  # Change color scheme if needed
    textMatrix = textMatrix,
    setStdMargins = TRUE,
    plotLegend = TRUE,
    cex.text = 1,  # Reduce label size
    zlim = c(-1, 1),
    main = "Module-trait relationships"
  )
  
  #dev.off()
  return(list(module_df, MEs0, trait_df))
}
#############
#
# The function performs a linear regression and the function return the residuals 
# Input:
# -expr_matrix: numeric matrix containing expression data
# -pheno: data frame containing phenotypes data
# -covs: list of covariates
#
#############
calculateResiduals <- function(expr_matrix,pheno,covs){
  form_vars <- paste(covs, collapse = " + ")
  residuals <- as.matrix(do.call(rbind,(lapply(rownames(expr_matrix), function(row){
    formula_lm <- paste("expr_matrix[row,] ~ ", form_vars)
    fit <- lm(formula(formula_lm),
              data = pheno)
    
    return(fit$residuals)
  }))))
  
  return(residuals)
}
######## Module membership ###########
moduleMembership <- function(trait, network, trait_df, MEs0, residuals, path, quantile_threshold_GS=0.75, quantile_threshold_MM=0.75) {
  
  weight <- as.data.frame(trait_df[,trait])
  names(weight) <- "weight"
  
  # Names (colors) of the modules
  modNames <- names(MEs0)
  
  # Calculate gene module membership
  geneModuleMembership <- as.data.frame(cor(t(residuals), MEs0, use = "p"))
  MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), ncol(residuals)))
  
  # Calculate gene trait significance
  geneTraitSignificance <- as.data.frame(cor(t(residuals), weight, use = "p"))
  GSPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), ncol(residuals)))
  
  # Convert ENSEMBL ID to SYMBOL
  gene_list <- sapply(strsplit(row.names(GSPvalue), "\\."), `[`, 1)
  GSPvalue_id <- data.frame(gene_list, GSPvalue)
  
  mergedColors <- as.matrix(labels2colors(network$colors))
  colorlevels <- unique(mergedColors[, 1])
  
  hub_genes_list <- list()  # To store hub genes for each module
  
  for (module in colorlevels) {
    png(paste0(path, trait, "/mm_", module, ".png"))
    
    # Match module name to modNames
    column <- match(module, modNames)
    if (is.na(column)) {
      warning(paste("Skipping module:", module))
      next  # Skip this module if not found
    }
    
    moduleGenes <- mergedColors[, 1] == module
    
    x <- geneModuleMembership[moduleGenes, column]
    if (!is.numeric(x)) x <- as.numeric(as.character(x))
    
    y <- geneTraitSignificance[moduleGenes, 1]
    if (!is.numeric(y)) y <- as.numeric(as.character(y))
    
    verboseScatterplot(
      abs(x),
      abs(y),
      xlab = paste("Module Membership in", module, "module"),
      ylab = paste0("Gene significance for ", trait),
      main = paste("Module membership vs. gene significance\n"),
      cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module
    )
    
    # Calculate the third quartile cutoff for MM and GS
    mm_cutoff <- quantile(abs(x), probs = quantile_threshold_MM, na.rm = TRUE)
    print(mm_cutoff)
    gs_cutoff <- quantile(abs(y), probs = quantile_threshold_GS, na.rm = TRUE)
    print(gs_cutoff)
    # Add ablines for thresholds
    abline(h = gs_cutoff, col = "red", lty = 2)  # Horizontal line for GS
    abline(v = mm_cutoff, col = "blue", lty = 2)  # Vertical line for MM
    
    dev.off()
    
    # Select hub genes based on thresholds
    hub_genes <- rownames(geneModuleMembership)[moduleGenes][abs(x) >= mm_cutoff & abs(y) >= gs_cutoff]
    hub_genes_list[[module]] <- hub_genes
    
    # Optional: Save hub genes to a file
    write.table(
      hub_genes,
      file = paste0(path, "hub_genes_", module, ".txt"),
      quote = FALSE,
      row.names = FALSE,
      col.names = FALSE
    )
  }
  
  # Merge gene membership and significance for return
  moduleGeneSignificance <- merge(geneModuleMembership, geneTraitSignificance, by = "row.names")
  
  # Add hub genes as an attribute for easy retrieval
  attr(moduleGeneSignificance, "hub_genes") <- hub_genes_list
  
  return(moduleGeneSignificance)
}
###########################################################
######################### MAIN ############################
###########################################################

setwd("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\miRNA_sequencing")
load("input\\pheno_data_infection.RData")
load("input\\log2.cpm_whitout_lib.size.RData")

pheno_data_infection <- dummy_cols(pheno_data_infection, select_columns = c("Brain.Bank", "Batch"))
colnames(pheno_data_infection)[colnames(pheno_data_infection) == "Brain.Bank_Queen Sqaure"] <- "Brain.Bank_Queen_Square"

factor_list <- c("AD","Infection","Gender",
                 "Brain.Bank_Bristol","Brain.Bank_Edinburgh",
                 "Brain.Bank_Manchester","Brain.Bank_Queen_Square","Brain.Bank_Newcastle","Batch")
numeric_list <- c("Age","PMD","TIN.median.", "fpkm_astrocytes",
                  "fpkm_endothelial","fpkm_microglia","fpkm_neurons","fpkm_OPC",
                  "fpkm_oligodendrocytes","fpkm_fetal_quiescent","fpkm_fetal_replicating","lib.size","Seq.Plate" )

for(i in factor_list){
  print(i)
  pheno_data_infection[,i]<-as.factor(pheno_data_infection[,i])
}

for(i in numeric_list){
  print(i)
  pheno_data_infection[,i]<-as.numeric(pheno_data_infection[,i])
}

covariates <- c("Age","Gender","Brain.Bank_Bristol","Brain.Bank_Edinburgh",
                        "Brain.Bank_Manchester","Brain.Bank_Queen_Square","Brain.Bank_Newcastle",
                        "fpkm_astrocytes","fpkm_endothelial","fpkm_microglia","fpkm_neurons","fpkm_OPC",
                        "fpkm_oligodendrocytes")

residuals <- calculateResiduals(log2.cpm_whitout_lib.size,pheno_data_infection,covariates)
row.names(residuals) <- row.names(log2.cpm_whitout_lib.size)
colnames(residuals) <- colnames(log2.cpm_whitout_lib.size)

power_thr <- calculate_power(residuals)
netwk <- perform_WCGNA(residuals,5,5000)

traits <- c("AD", "Infection")
module_df <-heatmap.WGCNA(netwk, pheno_data_infection, residuals, 
                                        traits, "output\\plots\\module_trait_matrix", "mtr.png")

pink_module <- module_df[[1]][module_df[[1]]$colors == "pink","gene_id"]
blue_module <- module_df[[1]][module_df[[1]]$colors == "blue","gene_id"]
green_module <- module_df[[1]][module_df[[1]]$colors == "green","gene_id"]
turquoise_module <- module_df[[1]][module_df[[1]]$colors == "turquoise","gene_id"]

path <- "C:/Users/gp487/OneDrive - University of Exeter/AD_infection/Analyses/miRNA_sequencing/output/plots/mm/"
moduleGeneSignificanceInfection <- moduleMembership("Infection", netwk, module_df[[3]], module_df[[2]], residuals, path, 0.75, 0.75)
moduleGeneSignificanceAD <- moduleMembership("AD", netwk, module_df[[3]], module_df[[2]], residuals, path, 0.75, 0.75)

hub_genes_pink_infection <- attr(moduleGeneSignificanceInfection, "hub_genes")$pink  # Example for yellow module
hub_genes_pink_AD <- attr(moduleGeneSignificanceAD, "hub_genes")$pink  # Example for yellow module
hub_genes_pink <- intersect(hub_genes_pink_AD, hub_genes_pink_infection)

hub_genes_blue_infection <- attr(moduleGeneSignificanceInfection, "hub_genes")$blue  # Example for yellow module
hub_genes_green_AD <- attr(moduleGeneSignificanceAD, "hub_genes")$green
