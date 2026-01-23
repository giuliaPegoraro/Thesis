###########################################################
###################### LIBRARY ############################
##########################################################

cran_packages <- c("dendextend", "ggplot2", "dplyr", 
                   "tibble", "rlang", "ggfortify", "fastDummies", "corrplot")
bioc_packages <- c("DESeq2", "ggbio", "edgeR", "WGCNA", "sva")

# Install missing CRAN packages
for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

# Install missing Bioconductor packages
for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg)
  }
}


library(edgeR)
library(DESeq2)
library(WGCNA)
library(dendextend)
library(ggplot2)
library(dplyr)
library(tibble)
library(rlang)
library(ggfortify) 
library(fastDummies)
library(corrplot)
library(sva)

#####
#
# Plot first two PCs
#
#####

pca.plot <- function(pca_res, sample_info, title, variable) {
  pc_sum <- summary(pca_res)$importance
  PC1_var <- signif(as.numeric(pc_sum["Proportion of Variance", "PC1"]) * 100, 2)
  PC2_var <- signif(as.numeric(pc_sum["Proportion of Variance", "PC2"]) * 100, 2)
  
  plot_data <- pca_res$x %>% 
    as_tibble(rownames = "BBNId") %>% 
    full_join(sample_info, by = "BBNId")
  
  ggplot(plot_data, aes_string(x = "PC1", y = "PC2")) +
    geom_point(colour = variable) +  # use the constant value here
    xlab(paste0("PC1(", PC1_var, "%)")) +
    ylab(paste0("PC2(", PC2_var, "%)")) +
    labs(colour = title)
  
  ggsave(file = paste0(title, "_pca_plot", ".png"))
}

pca.correlation <- function(pca_score, pheno_df, n_PC, file_name){
  
  sub_pheno <- pheno_df
  princcomps <- as.data.frame(pca_score[,1:n_PC])
  princcomps_PCA <- merge(sub_pheno, princcomps,  by ="row.names")
  princcomps_PCA <- princcomps_PCA[,-1]
  #### create correlation matrix for p_value
  
  cor_p <- cor.mtest(princcomps_PCA, conf.level=0.95)
  p.val_df <- cor_p$p
  p.val_df <- p.val_df[1:ncol(sub_pheno),(ncol(sub_pheno)+1):ncol(p.val_df)]
  
  #### create raw correlation matrix
  
  cor_PCA <- cor(princcomps_PCA[,(ncol(sub_pheno)+1):ncol(princcomps_PCA)], 
                 princcomps_PCA[,1:ncol(sub_pheno)],
                 use = "complete.obs")
  colnames(cor_PCA) <- colnames(sub_pheno)
  
  png(file_name, width=2400, height=1500, res=300)
  FullPCA_Corr <- corrplot(cor_PCA,p.mat = t(p.val_df), addrect = 2,method = 'color',
                           insig = 'label_sig', sig.level = c(0.001, 0.01, 0.05), 
                           tl.cex = 0.6, cl.cex = 0.4, cl.offset = 0.2, cl.align.text	= "l",
                           pch.cex = 0.6, pch.col = 'grey20')
  dev.off()
}

mahalanobis.outlier <- function(Data , method = "pca", plot.title=NA , tsne.seed = NA, pca.scale=T , pca.center=T){
  
  suppressMessages(library(car))
  suppressMessages(library(dplyr))
  suppressMessages(library(ggplot2))
  
  if(!is.na(tsne.seed)){
    set.seed(seed = tsne.seed) 
  }
  method = match.arg(arg = method , choices = c("pca" , "tsne") , several.ok = F)
  
  if(method == "tsne"){
    suppressMessages(library(Rtsne))
    tsne_out <- Rtsne(t(Data),dims = 2,)
    Data.2D <- data.frame(D1 = tsne_out$Y[,1], 
                          D2 = tsne_out$Y[,2])
    rownames(Data.2D) <- colnames(Data)
  }
  if(method == "pca"){
    pc <- prcomp(t(Data),scale. = pca.scale,center = pca.center , rank. =2)
    pc.importance <- summary(pc)$importance[2,]
    Data.2D <- as.data.frame(pc$x)
  }
  
  center_ <- colMeans(Data.2D)
  cov_ <- cov(Data.2D)
  
  # Calculating the squared Mahalanobis distance
  Data.2D$mdist <- mahalanobis(
    x = Data.2D,
    center = center_,
    cov = cov_
  )
  
  cutoff <- qchisq(p = 0.995, df = 2)
  R <- sqrt(cutoff)
  
  ellipse_ <- car::ellipse(
    center = center_[1:2],
    shape = cov_[1:2,1:2],
    radius = R,
    segments = 150,
    draw = FALSE
  )
  ellipse_ <- as.data.frame(ellipse_)
  colnames(ellipse_) <- colnames(Data.2D)[1:2]
  
  Data.2D$pchisq <- pchisq(Data.2D$mdist, df = 2, lower.tail = FALSE)
  
  Data.2D <- Data.2D %>%
    mutate(Outlier = ifelse(mdist > cutoff, 'Yes', 'No'))
  if(method == "pca"){
    p1 <- ggplot(Data.2D, aes(x = PC1 , y = PC2, color = Outlier))+
      xlab(paste0("PC1 ",round(pc.importance[1],digits = 2)*100,"%"))+
      ylab(paste0("PC2 ",round(pc.importance[2],digits = 2)*100,"%"))
    plot.subtitle = "Dimentinality reduction method: PCA"
  }
  if(method == "tsne"){
    p1 <- ggplot(Data.2D, aes(x = D1 , y = D2, color = Outlier))
    plot.subtitle = "Dimentinality reduction method: tSNE"
  }
  if(is.na(plot.title)){
    plot.title = ""
  }
  p1 <- p1 +
    geom_point(size = 3) +
    geom_point(aes(center_[1], center_[2]) , size = 5 , color = 'blue') +
    geom_polygon(data = ellipse_, fill = 'white', color = 'black', alpha = 0.3) +
    scale_color_manual(values = c('gray44', 'red')) +
    labs(title =plot.title,subtitle = paste0("Outliers in 2D Plot, ",plot.subtitle)) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0))
  
  p2 <- ggplot() + geom_point(data = Data.2D , aes(x=mdist , y= pchisq , color = Outlier)) + theme_bw() +
    scale_color_manual(values = c('black', 'red'))+
    geom_vline(xintercept = cutoff , color="red")+
    ylab("Chi-Square probability")+
    xlab("Square Mahalanobis distance")+
    labs(title =plot.title,subtitle = paste0("Outliers in Chi-Square Plot, ",plot.subtitle))
  
  Data.2D$qchisq =qchisq(ppoints(length(Data.2D$mdist)), df = 2)
  p3 <- ggplot() + geom_point(data = Data.2D, aes(x=sort(qchisq), y=sort(mdist))) + theme_bw() +
    geom_abline(aes(slope = 1, intercept = 0),color="red")+
    xlab("Chi-Square quantiles")+
    ylab("Square Mahalanobis distance quantiles")+
    labs(title =plot.title,subtitle = paste0("QQ Plot, ",plot.subtitle))
  
  return(list(Data.2D = Data.2D , Plot.2D=p1 , Plot.Dist=p2 , Plot.QQ = p3))
}

categorize_feature <- function(data, num_col = "PMD", cat_col = "PMIcat") {
  # Impute missing values in the numeric column with its median
  data[is.na(data[[num_col]]), num_col] <- median(data[[num_col]], na.rm = TRUE)
  
  # Calculate summary statistics for the numeric column
  stats <- summary(data[[num_col]])
  
  # Initialize the new categorical column as NA
  data[[cat_col]] <- NA
  
  # Assign category "1" for values <= first quartile
  data[data[[num_col]] <= stats[2], cat_col] <- "1"
  
  # Assign category "2" for values > first quartile and <= median
  data[data[[num_col]] > stats[2] & data[[num_col]] <= stats[3], cat_col] <- "2"
  
  # Assign category "3" for values > median and <= third quartile
  data[data[[num_col]] > stats[3] & data[[num_col]] <= stats[5], cat_col] <- "3"
  
  # Assign category "4" for values > third quartile
  data[data[[num_col]] > stats[5], cat_col] <- "4"
  
  # Convert the categorical column to a factor
  data[[cat_col]] <- as.factor(data[[cat_col]])
  
  # Optionally, print the summary of the updated numeric column if needed
  print(summary(data[[num_col]]))
  
  return(data)
}
###########################################################
###################### MAIN ###############################
##########################################################

#########################################################
#
# 1. Import and read files
#
#########################################################
setwd("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\miRNA_sequencing")

pheno_data <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\RNA_sequencing\\input\\data\\Metadata\\pheno_with_batch_data.csv", row.names = 1)
mirna_data <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\miRNA_sequencing\\input\\data\\Expression_data\\miRNA_count.csv", row.names = 1)
pheno_infection <- read.csv("C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\miRNA_sequencing\\input\\data\\Metadata\\Pheno_Final_with_infection_type.csv")

#########################################################
#
# 2. IDs cleaning and non-respiratory infection removal
#
#########################################################
pheno_data$BBNId <- gsub("\\.", "", pheno_data$BBNId)
pheno_data$BBNId <- gsub("_", "", pheno_data$BBNId)
pheno_data$BBNId <- gsub("-", "", pheno_data$BBNId)

pheno_infection$BBNId <- gsub("\\.", "", pheno_infection$BBNId)
pheno_infection$BBNId <- gsub("_", "", pheno_infection$BBNId)
pheno_infection$BBNId <- gsub("-", "", pheno_infection$BBNId)

pheno_data_infection <- merge(pheno_data, pheno_infection[,c(3,13:23)], by.x = "BBNId", by.y = "BBNId")

pheno_data_infection <- pheno_data_infection[-which(rowSums(pheno_data_infection[, 26:35] == 1) > 0),]

mirna_data_resp_inf <- as.matrix(mirna_data[,which(colnames(mirna_data) %in% pheno_data_infection$BBNId)])

pheno_data_infection <- pheno_data_infection[which(pheno_data_infection$BBNId %in% colnames(mirna_data)),]

write.csv(pheno_data_infection, "input\\data\\pheno_mirna_resp_infection.csv")
write.csv(mirna_data_resp_inf, "input\\data\\mirna_data_resp_inf.csv")

########################################################################
#
# 3. Filtering low counts
#
########################################################################

message("Filtering low count genes...")

if(!identical(colnames(mirna_data_resp_inf), pheno_data_infection$BBNId)){
  print("Ids label not identical")
  pheno_infection <- pheno_infection[match(colnames(mirna_data_resp_inf),pheno_infection$BBNId),]
}
dge <- DGEList(mirna_data_resp_inf)
pheno_data_infection<-pheno_data_infection[-which(dge$samples[,2]<1000000),]
mirna_data_resp_inf<-mirna_data_resp_inf[,(pheno_data_infection$BBNId)]

keep <- edgeR::filterByExpr(mirna_data_resp_inf,min.count = 5, min.prop = 0.8)
message(sum(keep), " genes remained.")
mirna_filtered <- mirna_data_resp_inf[keep,]

pheno_data_infection <- pheno_data_infection[pheno_data_infection$BBNId %in% colnames(mirna_filtered),]

if(!identical(colnames(mirna_filtered), pheno_data_infection$BBNId)){
  print("Ids label not identical")
  pheno_data_infection <- pheno_data_infection[match(colnames(mirna_filtered),pheno_data_infection$BBNId),]
}

dge <- DGEList(mirna_filtered)
dge <- calcNormFactors(dge,method =c("TMM"))
log2.cpm <- cpm(dge, log = TRUE)
plot(density(log2.cpm))

v <- voom(dge)
plot(density(v$E))

########################################################################
#
# 4. Check for outliers
#
########################################################################
sampleTree = hclust(dist(t(log2.cpm)), method = "average")

sizeGrWindow(12,9)   
par(cex = 0.5);
par(mar = c(0,4,2,0))
plot(sampleTree, main = "Sample clustering", sub="", xlab="", cex.lab = 1,
     cex.axis = 1.5, cex.main = 2)
abline(h = 150, col = "red")

dend <- as.dendrogram(sampleTree)

par(cex = 0.5);
par(mar=c(15,3,1,1))
colors_AD <- ifelse(pheno_data_infection$AD==0, "white", "darkblue")
colors_Infection <- ifelse(pheno_data_infection$Infection==0, "white", "darkblue")
colors_Gender <- ifelse(pheno_data_infection$Gender=="M", "lightblue", "pink")
colors_batch <- colorspace::rainbow_hcl(length(unique(pheno_data_infection$Batch)), l = 70)
colors_group <- colorspace::heat_hcl(length(unique(pheno_data_infection$Group)))
colors_braak <- colorspace::diverge_hcl(length(unique(pheno_data_infection$Braak)))

plot(dend, main = "Sample clustering", sub="", xlab="", cex.lab = 2,
     cex.axis = 1.5, cex.main = 3)
colored_bars(cbind(colors_braak,colors_group,colors_Infection,colors_AD), dend = dend, 
             rowLabels = c("Braak","Group","Infection","AD"), text_shift = -0.3,
             cex.rowLabels = 2, y_shift = -3) #samples that seem to be outliers are all AD cases clustering together

########################################################################
#
# 5. PCA and batch effect
#
########################################################################
factor_list <- c("AD","Infection","Gender",
                 "Batch", 'Seq.Plate', "Braak")
numeric_list <- c("Age","PMD","TIN.median.", "fpkm_astrocytes",
                  "fpkm_endothelial","fpkm_microglia","fpkm_neurons",
                  "fpkm_OPC","fpkm_oligodendrocytes","fpkm_fetal_quiescent",
                  "fpkm_fetal_replicating" )

for(i in factor_list){
  print(i)
  pheno_data_infection[,i]<-as.factor(pheno_data_infection[,i])
}

for(i in numeric_list){
  print(i)
  pheno_data_infection[,i]<-as.numeric(pheno_data_infection[,i])
}

rownames(pheno_data_infection) <- pheno_data_infection$BBNId

pheno_data_infection <- categorize_feature(pheno_data_infection, "PMD", "PMIcat")
pheno_data_infection <- categorize_feature(pheno_data_infection, "lib.size", "lib.size.cat")
pheno_data_infection <- categorize_feature(pheno_data_infection, "TIN.median.", "TIN.median.cat")
pheno_data_infection <- categorize_feature(pheno_data_infection, "RIN", "RIN.cat")

outliers_results <- mahalanobis.outlier(log2.cpm)
outliers <- rownames(outliers_results$Data.2D[outliers_results$Data.2D$Outlier == "Yes", ])

pheno_data_infection <- pheno_data_infection[-(which(pheno_data_infection$BBNId %in% outliers)),]
log2.cpm <- log2.cpm[,which(colnames(log2.cpm) %in% pheno_data_infection$BBNId)]


pca_result <- prcomp(t(log2.cpm), scale. = TRUE)
p1 <- autoplot(pca_result, data = pheno_data_infection, colour = 'Infection', label = F, label.size = 3)
p2 <- autoplot(pca_result, data = pheno_data_infection, colour = 'AD', label = F, label.size = 3)
p3 <- autoplot(pca_result, data = pheno_data_infection, colour = 'Brain.Bank', label = F, label.size = 3)
p4 <- autoplot(pca_result, data = pheno_data_infection, colour = 'PMIcat', label = T, label.size = 3)
p5 <- autoplot(pca_result, data = pheno_data_infection, colour = 'lib.size.cat', label = T, label.size = 3)
p6 <- autoplot(pca_result, data = pheno_data_infection, colour = 'TIN.median.cat', label = T, label.size = 3)
p7 <- autoplot(pca_result, data = pheno_data_infection, colour = 'Batch', label = T, label.size = 3)
p8 <- autoplot(pca_result, data = pheno_data_infection, colour = 'Seq.Plate', label = T, label.size = 3)
p9 <- autoplot(pca_result, data = pheno_data_infection, colour = 'Braak', label = T, label.size = 3)
p10 <- autoplot(pca_result, data = pheno_data_infection, colour = 'RIN.cat', label = T, label.size = 3)

# assume your PCA scores are in a data.frame `pca_df` with columns PC1, PC2
pc1   <- pca_result$x[,1]
z1    <- (pc1 - mean(pc1)) / sd(pc1)

# flag anything beyond |3|
outliers_z1 <- which(abs(z1) > 3)
cat("Univariate PC1 outliers:", outliers_z1, "\n")

#### Preparing df for correlation #####
#remove unwanted columns
pheno_cor <- pheno_data_infection[, -which(colnames(pheno_data_infection) %in% c("BBNId", "Braak_Tangle",  "Group", 
                                                                                 "Cardiac_Infection", "Sepsis", "Urinary_infection", "Parotide_abscess",
                                                                                 "Bedsores", "Diverculitis", "Pyelonephritis", "Influenza", "Peritonitis",
                                                                                 "not_specified_inf"))]
#convert gender into 0,1
pheno_cor$Gender <- ifelse(pheno_cor$Gender == "M", 1,0)
#convert to dummy variables
pheno_cor <- dummy_cols(pheno_cor,select_columns=c("Brain.Bank", "Batch"))
#remove unwanted columns
pheno_cor <- pheno_cor[,-which(colnames(pheno_cor) %in% c("Brain.Bank", "Brain.Bank_Southampton", "Pos", "Batch_1") )]
#convert the data.frame into numeric
pheno_cor <- as.data.frame(apply(pheno_cor, 2, as.numeric))
#pheno_cor <- pheno_cor[,-grep("Fetal", colnames(pheno_cor), ignore.case = T)]
row.names(pheno_cor) <- pheno_data_infection$BBNId
#check labels between expression matrix and pheno data
if(!identical(colnames(log2.cpm), row.names(pheno_cor))){print("Ids label not identical")}

var_cor <- cor(pheno_cor, use = "complete.obs")
pheno_p <- cor.mtest(pheno_cor, conf.level=0.95)
png("output//Pheno_correlation_matrix.png", height = 2000, width = 2000)
corrplot(var_cor, p.mat = t(pheno_p$p), type = "upper",  method = "color",
         insig = 'label_sig', sig.level = c(0.001, 0.01, 0.05),
         pch.cex = 2.0,tl.cex = 2.0 )
dev.off()

pca.correlation(pca_result$x, pheno_cor, 10, "PCA_correlations.png")


log2.cpm_whitout_rin <- ComBat(dat = log2.cpm, batch = as.factor(pheno_cor$RIN.cat))
if(!identical(colnames(log2.cpm_whitout_rin), row.names(pheno_cor))){print("Ids label not identical")}

pca_without_rin <- prcomp(t(log2.cpm_whitout_rin))
pca.correlation(pca_without_rin$x, pheno_cor, 10, "PCA_correlations_no_rin.png")

log2.cpm_whitout_lib.size <- ComBat(dat = log2.cpm_whitout_rin, batch = as.factor(pheno_cor$lib.size.cat))
if(!identical(colnames(log2.cpm_whitout_lib.size), row.names(pheno_cor))){print("Ids label not identical")}

pca_without_lib.size <- prcomp(t(log2.cpm_whitout_lib.size))
pca.correlation(pca_without_lib.size$x, pheno_cor, 10, "PCA_correlations_no_lib.size.png")

save(log2.cpm_whitout_lib.size, file = "input\\log2.cpm_whitout_lib.size.RData")
save(pheno_data_infection, file = "input\\pheno_data_infection.RData")

