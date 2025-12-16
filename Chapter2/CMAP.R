########################################################################
#
# CMAP / LINCS connectivity mapping for AD vs Control (infection subset)
#
# - Takes differential expression results (Ensembl IDs + logFC)
# - Converts Ensembl IDs to Entrez IDs
# - Builds up/down gene signatures
# - Runs connectivity search against LINCS or CMAP using signatureSearch
# - Extracts top inverse (negative) connectivity drugs
# - Retrieves drug–target information
# - Performs target set enrichment analysis (TSEA/DSEA) for GO and KEGG
#
# Required packages (load before running):
#   signatureSearch, stringr, biomaRt, org.Hs.eg.db, ExperimentHub
#   (optionally ChemmineR if you need compound structure handling)
#
########################################################################

library(signatureSearch)
library(stringr)
# library(ChemmineR)  # optional, not used below but kept for reference

# --- helpers to make q-values safe for log10 (not used below but kept generic) ---
make_q_safe <- function(x) {
  # Ensure no negative q-values sneak in (would indicate upstream bug)
  if (any(x < 0, na.rm = TRUE)) stop("Negative q-values found; fix upstream.")
  # Preserve NAs, but replace exact zeros with smallest positive double
  x <- ifelse(is.na(x), NA_real_, x)
  x[x == 0] <- .Machine$double.xmin
  x
}

# Try to automatically detect a q-value column in a result data.frame
# (Common naming conventions in signatureSearch outputs)
find_qcol <- function(df) {
  cand <- grep("^qvalue$|^q\\.value$|^q_value$|^qval$|qvalue",
               names(df),
               ignore.case = TRUE,
               value = TRUE)
  if (length(cand) == 0) {
    return(NA_character_)
  } else {
    return(cand[1])
  }
}

options(stringsAsFactors = FALSE)

# Central hub for accessing reference datasets like LINCS and CMAP
eh <- ExperimentHub::ExperimentHub()

########################################################################
#
#          Setting input parameters
#
########################################################################

# Differential expression results for AD vs Control (infection subset)
# Must contain: ensembl_gene_id_version, logFC
InputData.file <- "input/AD_vs_Control_inf_sign_results.csv"

# Type of gene IDs used for the signature (after preprocessing below)
GeneType <- "entrez"   # one of: "ensembl", "symbol", "entrez"

# Which connectivity database / method to use ("lincs" or "cmap")
Method <- "lincs"

# FDR threshold for selecting LINCS hits with negative connectivity
FDR  <- 0.05           # only used when Method == "lincs"

# Percentage of top ranked drugs to carry forward into TSEA/DSEA
top.rank <- 5          # e.g. 5% of most negative scores

# Prefix for all output files
OutPrefix <- "CMAP.S2"

########################################################################
#
#          Reading input data
#
########################################################################

# Read DE results (expects Ensembl IDs with version and logFC)
InputData_raw <- read.csv(file = InputData.file)

#---------------------------
# Map Ensembl IDs to Entrez
#---------------------------

# Connect to Ensembl BioMart (version pinned for reproducibility)
ensembl <- useEnsembl(biomart = "ensembl",
                      dataset = "hsapiens_gene_ensembl",
                      version = 104)

# Retrieve Entrez IDs for the Ensembl gene IDs with version
targetList <- getBM(
  attributes = c("ensembl_gene_id_version", "entrezgene_id"),
  filters    = "ensembl_gene_id_version",
  values     = InputData_raw$ensembl_gene_id_version,
  mart       = ensembl
)

# Merge DE results with Entrez mapping
InputData_raw <- merge(InputData_raw, targetList, by = "ensembl_gene_id_version")

# Construct minimal input: Entrez ID + corresponding logFC
InputData <- data.frame(
  Entrez = as.character(InputData_raw$entrezgene_id),
  logFC  = InputData_raw$logFC
)

# Drop genes without Entrez mapping
InputData <- na.omit(InputData)

# Normalise user-provided GeneType/Method inputs to supported values
GeneType <- match.arg(
  arg     = tolower(trimws(GeneType)),
  choices = c("ensembl", "symbol", "entrez"),
  several.ok = FALSE
)

Method <- match.arg(
  arg     = tolower(trimws(Method)),
  choices = c("lincs", "cmap"),
  several.ok = FALSE
)

########################################################################
#
#          Converting gene IDs (if needed) and building signatures
#
########################################################################

# The connectivity search expects up- and down-regulated gene sets
# in Entrez ID space. The blocks below handle different starting ID types.

if (GeneType == "ensembl") {
  # Strip version suffix from Ensembl IDs (e.g. ENSG...1.2 -> ENSG...1)
  InputData[, 1] <- str_split(InputData[, 1], pattern = "[.]", simplify = TRUE)[, 1]
  
  # Map Ensembl IDs to Entrez IDs
  InputData$Entrez <- mapIds(
    org.Hs.eg.db,
    keys   = InputData[, 1],
    column = "ENTREZID",
    keytype = "ENSEMBL"
  )
  
  # Warn about unmapped genes and drop them
  if (any(is.na(InputData$Entrez))) {
    warning(
      sum(is.na(InputData$Entrez)), " input genes were not mapped to Entrez IDs: ",
      paste(InputData[is.na(InputData$Entrez), 1], collapse = ";")
    )
  }
  InputData <- InputData[!is.na(InputData$Entrez), ]
  
  # Up- and down-regulated gene sets (Entrez IDs)
  InputData.up   <- InputData$Entrez[(InputData[, 2] > 0)]
  InputData.down <- InputData$Entrez[(InputData[, 2] < 0)]
}

if (GeneType == "symbol") {
  # Map gene symbols to Entrez IDs
  InputData$Entrez <- mapIds(
    org.Hs.eg.db,
    keys   = InputData[, 1],
    column = "ENTREZID",
    keytype = "SYMBOL"
  )
  
  # Warn about unmapped genes and drop them
  if (any(is.na(InputData$Entrez))) {
    warning(
      sum(is.na(InputData$Entrez)), " input genes were not mapped to Entrez IDs: ",
      paste(InputData[is.na(InputData$Entrez), 1], collapse = ";")
    )
  }
  InputData <- InputData[!is.na(InputData$Entrez), ]
  
  # Up- and down-regulated gene sets (Entrez IDs)
  InputData.up   <- InputData$Entrez[(InputData[, 2] > 0)]
  InputData.down <- InputData$Entrez[(InputData[, 2] < 0)]
}

if (GeneType == "entrez") {
  # IDs are already Entrez; simply split into up/down sets by logFC
  InputData.up   <- InputData$Entrez[(InputData[, 2] > 0)]
  InputData.down <- InputData$Entrez[(InputData[, 2] < 0)]
}

########################################################################
#
#          Running connectivity search (LINCS or CMAP)
#
########################################################################

if (Method == "lincs") {
  
  # Cache results: if file exists, reuse; otherwise run the query
  if (!file.exists(paste0(OutPrefix, ".GESS.LINCS.csv"))) {
    message("Searching the LINCS database via signatureSearch...")
    
    # Retrieve LINCS reference database from ExperimentHub
    lincs_path <- eh[["EH3226"]]
    
    # Build query signature: list of up/down Entrez IDs
    SS.qSig <- qSig(
      query       = list(upset = InputData.up, downset = InputData.down),
      gess_method = "LINCS",
      refdb       = lincs_path
    )
    
    # Run LINCS-GESS (tau = TRUE returns connectivity scores analogous to tau)
    SS.results <- gess_lincs(
      SS.qSig,
      tau        = TRUE,
      chunk_size = 5000,
      workers    = 1
    )
    
    SS.results <- as.data.frame(SS.results@result)
    
    # Save raw connectivity results
    write.csv(
      SS.results,
      file      = paste0(OutPrefix, ".GESS.LINCS.csv"),
      row.names = FALSE
    )
    
  } else {
    message("Opening existing LINCS GESS results...")
    
    SS.results <- read.csv(file = paste0(OutPrefix, ".GESS.LINCS.csv"))
  }
  
  # Keep only drugs with negative connectivity (WTCS < 0) and significant FDR
  SS.results <- SS.results[(SS.results$WTCS < 0) & (SS.results$WTCS_FDR < FDR), ]
  
  # Order by p-value (ascending; most significant first)
  SS.results <- SS.results[order(SS.results$WTCS_Pval, decreasing = FALSE), ]
}

if (Method == "cmap") {
  
  # Cache results: if file exists, reuse; otherwise run the query
  if (!file.exists(paste0(OutPrefix, ".GESS.CMAP.csv"))) {
    message("Searching the CMAP database via signatureSearch...")
    
    # Retrieve CMAP reference database from ExperimentHub
    cmap_path <- eh[["EH3223"]]
    
    # Build query signature: list of up/down Entrez IDs
    SS.qSig <- qSig(
      query       = list(upset = InputData.up, downset = InputData.down),
      gess_method = "CMAP",
      refdb       = cmap_path
    )
    
    # Run CMAP-GESS
    SS.results <- gess_cmap(
      SS.qSig,
      chunk_size = 5000,
      workers    = 1
    )
    
    SS.results <- as.data.frame(SS.results@result)
    
    # Save raw connectivity results
    write.csv(
      SS.results,
      file      = paste0(OutPrefix, ".GESS.CMAP.csv"),
      row.names = FALSE
    )
    
  } else {
    message("Opening existing CMAP GESS results...")
    
    SS.results <- read.csv(file = paste0(OutPrefix, ".GESS.CMAP.csv"))
  }
  
  # Keep only drugs with negative connectivity (scaled_score < 0)
  SS.results <- SS.results[(SS.results$scaled_score < 0), ]
  
  # Order by score (ascending; more negative first)
  SS.results <- SS.results[order(SS.results$scaled_score, decreasing = FALSE), ]
}

#------------------------------------------------------------
# Select top anti-correlated drugs based on user-defined %
#------------------------------------------------------------

# Number of top-ranked drugs to keep (percentage of all hits)
n_top   <- round((nrow(SS.results) * top.rank) / 100, digits = 0)
Drugs   <- unique(SS.results$pert[1:n_top])

########################################################################
#
#          Drug–target data
#
########################################################################

# Retrieve drug–target information for the selected compounds
Drug_Target <- get_targets(
  drugs   = Drugs,
  database = "all",   # search across all supported target databases
  output  = "df"      # return as data.frame
)

# Save drug–target mapping
write.csv(
  Drug_Target,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".DrugTarget.csv"),
  row.names = FALSE
)

########################################################################
#
#          Target gene set enrichment analysis (TSEA/DSEA)
#
########################################################################

# TSEA: enrichment of drug targets in functional categories
# DSEA: enrichment of drugs given functional categories

#--------------------------#
# GO: Molecular Function   #
#--------------------------#
tsea_mf <- tsea_dup_hyperG(
  drugs          = Drugs,
  universe       = "Default",
  type           = "GO",
  ont            = "MF",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "bonferroni",
  qvalueCutoff   = 0.2,
  minGSSize      = 10,
  maxGSSize      = 500,
  readable       = TRUE,
  dt_anno        = "all"
)

dsea_mf <- dsea_hyperG(
  drugs          = Drugs,
  type           = "GO",
  ont            = "MF",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "bonferroni",
  qvalueCutoff   = 0.2,
  minGSSize      = 10,
  maxGSSize      = 500
)

#--------------------------#
# GO: Biological Process   #
#--------------------------#
tsea_bp <- tsea_dup_hyperG(
  drugs          = Drugs,
  universe       = "Default",
  type           = "GO",
  ont            = "BP",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "bonferroni",
  qvalueCutoff   = 0.2,
  minGSSize      = 10,
  maxGSSize      = 500,
  readable       = TRUE,
  dt_anno        = "all"
)

dsea_bp <- dsea_hyperG(
  drugs          = Drugs,
  type           = "GO",
  ont            = "BP",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "bonferroni",
  qvalueCutoff   = 0.2,
  minGSSize      = 10,
  maxGSSize      = 500
)

#--------------------------#
# GO: Cellular Component   #
#--------------------------#
tsea_cc <- tsea_dup_hyperG(
  drugs          = Drugs,
  universe       = "Default",
  type           = "GO",
  ont            = "CC",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "bonferroni",
  qvalueCutoff   = 0.2,
  minGSSize      = 10,
  maxGSSize      = 500,
  readable       = TRUE,
  dt_anno        = "all"
)

dsea_cc <- dsea_hyperG(
  drugs          = Drugs,
  type           = "GO",
  ont            = "CC",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "bonferroni",
  qvalueCutoff   = 0.2,
  minGSSize      = 10,
  maxGSSize      = 500
)

#--------------------------#
# KEGG pathways            #
#--------------------------#
tsea_kegg <- tsea_dup_hyperG(
  drugs          = Drugs,
  universe       = "Default",
  type           = "KEGG",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "bonferroni",
  qvalueCutoff   = 0.2,
  minGSSize      = 10,
  maxGSSize      = 500,
  readable       = TRUE,
  dt_anno        = "all"
)

dsea_kegg <- dsea_hyperG(
  drugs          = Drugs,
  type           = "KEGG",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "bonferroni",
  qvalueCutoff   = 0.2,
  minGSSize      = 10,
  maxGSSize      = 500
)

# Convert enrichment result objects to plain data.frames for export
tsea_mf   <- as.data.frame(tsea_mf@result)
tsea_bp   <- as.data.frame(tsea_bp@result)
tsea_cc   <- as.data.frame(tsea_cc@result)
tsea_kegg <- as.data.frame(tsea_kegg@result)

dsea_mf   <- as.data.frame(dsea_mf@result)
dsea_bp   <- as.data.frame(dsea_bp@result)
dsea_cc   <- as.data.frame(dsea_cc@result)
dsea_kegg <- as.data.frame(dsea_kegg@result)

#--------------------------
# Write TSEA results
#--------------------------
write.csv(
  tsea_mf,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".TSEA.MF.csv"),
  row.names = FALSE
)

write.csv(
  tsea_bp,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".TSEA.BP.csv"),
  row.names = FALSE
)

write.csv(
  tsea_cc,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".TSEA.CC.csv"),
  row.names = FALSE
)

write.csv(
  tsea_kegg,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".TSEA.KEGG.csv"),
  row.names = FALSE
)

#--------------------------
# Write DSEA results
#--------------------------
write.csv(
  dsea_mf,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".DSEA.MF.csv"),
  row.names = FALSE
)

write.csv(
  dsea_bp,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".DSEA.BP.csv"),
  row.names = FALSE
)

write.csv(
  dsea_cc,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".DSEA.CC.csv"),
  row.names = FALSE
)

write.csv(
  dsea_kegg,
  file      = paste0(OutPrefix, ifelse(Method == "lincs", ".LINCS", ".CMAP"), ".DSEA.KEGG.csv"),
  row.names = FALSE
)

