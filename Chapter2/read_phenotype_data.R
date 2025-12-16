########################################################################
#
#  Prepare phenotype metadata for RNA-seq (non-immunised samples only)
#
#  - Reads the final phenotype table
#  - Restricts to non-immunised cases
#  - Cleans / normalises BBNId (removes ".", "_" and "-")
#  - Excludes specific samples (concomitant neurodegeneration, failed QC,
#    and specific brain bank)
#  - Creates a combined 'Group' variable: paste0(AD, Infection)
#  - Writes the cleaned metadata to a CSV for downstream analyses
#
#  NOTE:
#   - Paths are hard-coded and Windows-specific; adjust before sharing / HPC.
#   - Sample exclusions are encoded explicitly in 'to_remove' and subsequent
#     lines – document in methods what each category represents.
#
########################################################################

################################################
#################### LIBRARY ###################
################################################

# Ensure 'readxl' is installed (even though this script only uses read.csv)
# Kept here in case you later extend the script to read Excel files.
if (!requireNamespace("readxl", quietly = TRUE)) {
  install.packages("readxl")
}
library(readxl)

################################################
#################### MAIN ######################
################################################

# Read in the final phenotype data (already corrected upstream)
final_phenotype_data <- read.csv("Pheno_Final_corrected.csv")

# Keep only non-immunised samples
not_immun_final_phenotype_data <- final_phenotype_data[
  -which(final_phenotype_data$Immunised == 1),
]

# List of BBN IDs to remove due to concomitant neurodegeneration
# (You may want to keep a separate metadata file documenting why each ID is removed.)
to_remove <- c(
  "BBN4219",
  "BBN9125",
  "BBN9405",
  "BBN00630850",
  "BBN7419",
  "BBN00530104",
  "BBN12527",
  "BBN00635906",
  "BBN00129522",
  "BBN13401",
  "BBN11560",
  "BBN00629470",
  "BBN4229"
)

#### Edit ID
# Clean BBNId to remove punctuation/formatting artifacts so IDs match across datasets.
not_immun_final_phenotype_data$BBNId <- gsub(
  "\\.", "", not_immun_final_phenotype_data$BBNId
)
not_immun_final_phenotype_data$BBNId <- gsub(
  "_", "", not_immun_final_phenotype_data$BBNId
)
not_immun_final_phenotype_data$BBNId <- gsub(
  "-", "", not_immun_final_phenotype_data$BBNId
)

##### Remove samples

# Remove samples with concomitant neurodegeneration based on 'to_remove'
not_immun_final_phenotype_data <- not_immun_final_phenotype_data[
  -which(not_immun_final_phenotype_data$BBNId %in% to_remove),
]

# Remove samples that failed QC (explicit ID list)
not_immun_final_phenotype_data <- not_immun_final_phenotype_data[
  -which(not_immun_final_phenotype_data$BBNId %in% c("BBN9111", "BBN9295")),
]

# Remove samples from a specific brain bank (Southampton)
not_immun_final_phenotype_data <- not_immun_final_phenotype_data[
  -which(not_immun_final_phenotype_data$Brain.Bank == "Southampton"),
]

### Create group column

# Group encodes AD status and infection status as a single factor-like string.
# e.g. AD=1, Infection=0 -> "10"; AD=0, Infection=1 -> "01".
# Downstream scripts should be explicit about what each combination means.
not_immun_final_phenotype_data$Group <- paste0(
  not_immun_final_phenotype_data$AD,
  not_immun_final_phenotype_data$Infection
)

### Write phenotype file with modifications

# Export the cleaned, filtered phenotype table for downstream RNA-seq analysis.
# Again, note the hard-coded path; adjust for other environments.
write.csv(
  not_immun_final_phenotype_data,
  "C:\\Users\\gp487\\OneDrive - University of Exeter\\AD_infection\\Analyses\\RNA_sequencing\\input\\data\\Metadata\\pheno_data_complete.csv",
  row.names = FALSE
)