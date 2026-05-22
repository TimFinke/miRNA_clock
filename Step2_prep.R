# ==================================================================================================
# Dependencies & Functions
# ==================================================================================================
# Packages
source("./Functions.R")

# ==================================================================================================
# Load data
# ==================================================================================================
# copy from data QC Project
#system("cp ~/GenR-miRNA-QC/data/data_clean/GenB/miRNA_GenR_counts_TMM_logCPM.xlsx ./data/miRNA_GenR_counts_TMM_logCPM.xlsx")
# read in data
load("./data/data_pre_imputation_23_11_25.Rdata")
load("./data/parallel_imputed_data_23_11_25_RF.Rdata")

# ==================================================================================================
# Analyses
# ==================================================================================================
# Regress covariates on miRNA, residuals used for clock
miRNAs_logCPM_res_CC <- get_res(miRNAs_logCPM[missing_cell_types, ], miRNAs_covariates[missing_cell_types, ], variables,
                              imputed_data = FALSE)

miRNAs_logCPM_res_pooled <- get_res(miRNAs_logCPM, miRNAs_covariates, variables,
                                    imputed_data = TRUE, data_imputed_par)

# ==================================================================================================
# Analyses
# ==================================================================================================
save(miRNAs_logCPM_res_CC,
     miRNAs_logCPM_res_pooled, 
     file = paste0("./results/step2/miRNAs_logCPM_pooled_residuals_", date, ".Rdata"))
