# ==================================================================================================
# Dependencies & Functions
# ==================================================================================================
source("./Functions.R")

# ==================================================================================================
# Load data
# ==================================================================================================
# copy from data QC Project
#system("cp ~/GenR-miRNA-QC/data/data_clean/Midas/miRNA_GenR_counts_TMM_WIN_logCPM_17_07_2025.xlsx ./data/miRNA_GenR_counts_TMM_WIN_logCPM.xlsx")
# Data complete cases
load("./data/data_pre_imputation_23_11_25.Rdata")

# Data imputed
load("./data/parallel_imputed_data_23_11_25_RF.Rdata")
# ==================================================================================================
# Data QC
# ==================================================================================================
plot(data_imputed_par)
# Reconstruct miRNAs_covariates for dataset correcting for all covariates due to missing cell types
missing_cell_types <- as.logical(!is.na(miRNAs_covariates$Bcell))
miRNAs_covariates_NAcells <- miRNAs_covariates[missing_cell_types, ]

# Save data post-QC
save(miRNAs_logCPM,
     miRNAs_covariates,
     variables,
     outcome,
     outcome_impdata,
     missing_cell_types,
     miRNAs_covariates_NAcells,
     file = paste0("./data/data_step1_post_QC_", date, ".Rdata"))
# ==================================================================================================
# Analyses
# ==================================================================================================
### GLM
## Run GLM main effect model on complete cases
# glm original data
glm <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables)
glm_miRNAs <- glm %>% 
  filter(., Variable == "miRNA")
glm_miRNAs$FDR <- p.adjust(glm_miRNAs$P_values, method = "fdr")
glm_miRNAs_FDRsig <- glm_miRNAs %>% filter(., FDR <= .05)

# glm original data with interaction
glm_int <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables,
               interaction_term = TRUE)
# Main effect miRNA - GESTBIR
glm_int_miRNAs <- glm_int %>% 
  filter(., Variable == "miRNA")
glm_int_miRNAs$FDR <- p.adjust(glm_int_miRNAs$P_values, method = "fdr")
glm_int_miRNAs_FDRsig <- glm_int_miRNAs %>% filter(., FDR <= .05)
# Interaction effect miRNA:GENDER
glm_int_term_miRNAs <- glm_int %>% 
  filter(., grepl(":GENDER1", Variable))
glm_int_term_miRNAs$FDR <- p.adjust(glm_int_term_miRNAs$P_values, method = "fdr")
glm_int_term_miRNAs_FDRsig <- glm_int_term_miRNAs %>% filter(., FDR <= .05)

# Sanity check, running alt model with miRNA expression as outcome rather than GA
### GLM  alternative model with miRNA as outcome, should have same miRNAs as significant
glm_alt <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables, alt_formula = TRUE)
glm_alt_miRNAs <- glm_alt %>% 
  filter(., Variable == "GESTBIR")
glm_alt_miRNAs$FDR <- p.adjust(glm_alt_miRNAs$P_values, method = "fdr")
glm_alt_miRNAs_FDRsig <- glm_alt_miRNAs %>% filter(., FDR <= .05)
# glm alternative model with interaction
glm_alt_int <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables, 
                   alt_formula = TRUE, interaction_term = TRUE)
# main effect miRNA - GESTBIR
glm_alt_int_miRNAs <- glm_alt_int %>% 
  filter(., Variable == "GESTBIR")
glm_alt_int_miRNAs$FDR <- p.adjust(glm_alt_int_miRNAs$P_values, method = "fdr")
glm_alt_int_miRNAs_FDRsig <- glm_alt_int_miRNAs %>% filter(., FDR <= .05)
# Interaction effect GESTBIR:GENDER
glm_alt_int_term_miRNAs <- glm_alt_int %>% 
  filter(., grepl(":GENDER1", Variable))
glm_alt_int_term_miRNAs$FDR <- p.adjust(glm_alt_int_term_miRNAs$P_values, method = "fdr")
glm_alt_int_term_miRNAs_FDRsig <- glm_alt_int_term_miRNAs %>% filter(., FDR <= .05)

cat(paste0("\n Number of miRNAs in the regular model after FDR: ", glm_miRNAs_FDRsig$miRNA %>% length(.), " \n"))
cat(paste0("\n Number of miRNAs in the alternative model after FDR: ", glm_alt_miRNAs_FDRsig$miRNA %>% length(.), " \n"))
cat("\n Check on similarities in significant miRNAs between alternative and regular regression models \n")
glm_alt_miRNAs_FDRsig$miRNA == glm_miRNAs_FDRsig$miRNA # all the same miRNAs
cat(paste0("\n Number of miRNAs in the alternative model after FDR that are also in the regular model after FDR: ", intersect(glm_alt_miRNAs_FDRsig$miRNA, glm_miRNAs_FDRsig$miRNA) %>% length(.), " \n"))

cat("\n Running GLM on imputed datasets \n")
# GLM for imputed data
glm_imp <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables, 
                    imputed_data = TRUE, imputed_dataset = data_imputed_par)
glm_imp_miRNAs <- glm_imp %>% 
  filter(., Variable == "miRNA")
glm_imp_miRNAs$FDR <- p.adjust(glm_imp_miRNAs$P_values, method = "fdr")
glm_imp_miRNAs_FDRsig <- glm_imp_miRNAs %>% filter(., FDR <= .05)
# GLM alternative model for imputed data
glm_imp_alt <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables, 
                   imputed_data = TRUE, alt_formula = TRUE,
                   imputed_dataset = data_imputed_par)
glm_imp_alt_miRNAs <- glm_imp_alt %>% 
  filter(., Variable == "GESTBIR")
glm_imp_alt_miRNAs$FDR <- p.adjust(glm_imp_alt_miRNAs$P_values, method = "fdr")
glm_imp_alt_miRNAs_FDRsig <- glm_imp_alt_miRNAs %>% filter(., FDR <= .05)

# GLM with interaction for imputed data
glm_imp_int <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables, 
                   imputed_data = TRUE, interaction_term = TRUE,
                   imputed_dataset = data_imputed_par)
# Main effect miRNA - GESTBIR
glm_imp_int_miRNAs <- glm_imp_int %>% 
  filter(., Variable == "miRNA") 
glm_imp_int_miRNAs$FDR <- p.adjust(glm_imp_int_miRNAs$P_values, method = "fdr")
glm_imp_int_miRNAs_FDRsig <- glm_imp_int_miRNAs %>% filter(., FDR <= .05)
# Interaction effect miRNA:GENDER
glm_imp_int_term_miRNAs <- glm_imp_int %>% 
  filter(., grepl(":GENDER1", Variable))
glm_imp_int_term_miRNAs$FDR <- p.adjust(glm_imp_int_term_miRNAs$P_values, method = "fdr")
glm_imp_int_term_miRNAs_FDRsig <- glm_imp_int_term_miRNAs %>% filter(., FDR <= .05)

cat(paste0("\n Number of miRNAs in the regular model after FDR: ", glm_imp_miRNAs_FDRsig$miRNA %>% length(.), " \n"))
cat(paste0("\n Number of miRNAs in the alternative model after FDR: ", glm_imp_alt_miRNAs_FDRsig$miRNA %>% length(.), " \n"))
cat("\n Check on similarities in significant miRNAs between alternative and regular regression models \n")
glm_imp_alt_miRNAs_FDRsig$miRNA == glm_imp_miRNAs_FDRsig$miRNA # all the same miRNAs?
cat(paste0("\n Number of miRNAs in the alternative model after FDR that are also in the regular model after FDR: ", intersect(glm_imp_alt_miRNAs_FDRsig$miRNA, glm_imp_miRNAs_FDRsig$miRNA) %>% length(.), " \n"))

## Saving data
save(glm,
     glm_miRNAs,
     glm_miRNAs_FDRsig,
     glm_int,
     glm_int_miRNAs,
     glm_int_miRNAs_FDRsig,
     glm_int_term_miRNAs,
     glm_int_term_miRNAs_FDRsig,
     file =  paste0("./results/step1/step1_results_CC_", date,".Rdata"))
save(glm_imp,
     glm_imp_miRNAs,
     glm_imp_miRNAs_FDRsig,
     glm_imp_alt,
     glm_imp_alt_miRNAs,
     glm_imp_alt_miRNAs_FDRsig,
     glm_imp_int,
     glm_imp_int_miRNAs,
     glm_imp_int_miRNAs_FDRsig,
     glm_imp_int_term_miRNAs,
     glm_imp_int_term_miRNAs_FDRsig,
     file =  paste0("./results/step1/step1_results_imp_", date,".Rdata"))

cat("\n Saved datasets \n")