# ==================================================================================================
# Dependencies & Functions
# ==================================================================================================
source("./Functions.R")

# ==================================================================================================
# Load data Frederique
# ==================================================================================================
# miRNAs of interest
miRNAs_haemolysis <- c("miR.451a", "miR.342.5p", "miR.425.5p", "miR.191.5p", "miR.150.5p", "miR.29a.3p", "miR.486.5p")
# read in data
results_step1_and_2 <- read.xlsx("./data/output_Gen3G_03_12_25.xlsx")
load("./results/Gen3G/Frederique/13_2/step1_filtered50/step1/step1_results_Gen3G_10_02_26.Rdata")
# different haemolysis variables
load("./results/Gen3G/Frederique/13_2/step1_filtered50/step1/step1_results_Gen3G_add_haemo_10_02_26.Rdata")
# results GenR
load("./results/step1/step1_results_imp_24_11_25.Rdata")
# Descriptives Gen3G
#desc_Gen3G <- read.csv("./results/Gen3G/describe_output.csv")
load("./results/Gen3G/Frederique/13_2/step1_filtered50/step1/descriptives_Gen3G_10_02_26.Rdata")
# Filter Gen3G
keep_5_50_Gen3G <- cbind.data.frame(rownames(as.data.frame(readRDS("./results/Gen3G/Frederique/13_2/keep_vector.rds"))),
                                    as.data.frame(readRDS("./results/Gen3G/Frederique/13_2/keep_vector.rds")))
colnames(keep_5_50_Gen3G) <- c("miRNA", "keep_5_in_50")
table(keep_5_50_Gen3G$keep_5_in_50) # 680 of 2110
# Fix miRNA names
glm_miRNAs$miRNA <- gsub("hsa.", "", glm_miRNAs$miRNA)

keep_5_50_Gen3G$miRNA <- gsub("hsa.", "", keep_5_50_Gen3G$miRNA)
keep_5_50_Gen3G$miRNA <- gsub("-", ".", keep_5_50_Gen3G$miRNA)

# Merging datasets
nrow(glm_miRNAs[glm_miRNAs$miRNA %in% results_step1_and_2$miRNA, ])
results_merged <- full_join(results_step1_and_2, glm_miRNAs, by = "miRNA", suffix = c(".GenR", ".Gen3G")) %>% 
  left_join(., keep_5_50_Gen3G, by = "miRNA")

results_only_in_GenR <- left_join(results_step1_and_2, glm_miRNAs, by = "miRNA", suffix = c(".GenR", ".Gen3G")) %>% 
  left_join(., keep_5_50_Gen3G, by = "miRNA")
results_in_both <- results_only_in_GenR %>% filter(., !is.na(Variable))
save(results_in_both, keep_5_50_Gen3G, file = "./results/supplements/Gen3G_for_supps_19_05_26.Rdata")
### Quick check
results_in_both %>% filter(., FDR.GenR < .05) %>% nrow(.) # 78 FDRsig GenR miRNAs are present in Gen3G

results_in_both %>% filter(., FDR.GenR < .05 & FDR.Gen3G < .05) %>% nrow(.) # 1 FDRsig in Gen3G of 123 FDRsig GenR miRNAs
results_merged %>% filter(., FDR.Gen3G < .05) %>% nrow(.) # 2 FDR in Gen3G, regardless of GenR

results_in_both %>% filter(., FDR.GenR < .05 & P_values.Gen3G < .05) %>% nrow(.) # 13
results_in_both %>% filter(., P_values.GenR < .05 & P_values.Gen3G < .05) %>% nrow(.) # 26
# Gen3G only in common miRNAs
results_in_both %>% filter(., P_values.Gen3G < .05) %>% nrow(.) # 77 nominal in Gen3G of common miRNAs
# Gen3G only in Gen3G miRNAs
results_merged %>% filter(., P_values.Gen3G < .05) %>% nrow(.) # 82 nominal in Gen3G miRNAs
# GenR only in GenR miRNAs
results_merged %>% filter(., FDR.GenR < .05) %>% nrow(.) # 123 FDR in GenR miRNAs
results_merged %>% filter(., P_values.GenR < .05) %>% nrow(.) # 407 nominal in GenR

### miRNAs FDRsig in GenR
GenR_FDRsig <- results_merged %>% filter(., FDR.GenR < .05)
# Recalculating FDR-corrected P-values for Gen3G on 113 FDR-sig miRNAs in GenR
GenR_FDRsig_in_Gen3G <- GenR_FDRsig %>% filter(., !is.na(P_values.Gen3G))
GenR_FDRsig_in_Gen3G$FDR.Gen3G_on_78 <- p.adjust(GenR_FDRsig_in_Gen3G$P_values.Gen3G, method = "fdr")
GenR_FDRsig_in_Gen3G_on_78_FDRsig <- GenR_FDRsig_in_Gen3G %>% filter(., FDR.Gen3G_on_78 < .05)
# directions of effect consistency
GenR_FDRsig_in_Gen3G %>% nrow(.)
GenR_FDRsig_in_Gen3G %>% filter(., (Coefficients.GenR > 0 & Coefficients.Gen3G > 0) | (Coefficients.GenR < 0 & Coefficients.Gen3G < 0) ) %>% nrow(.)
62 / 78 * 100
GenR_FDRsig_in_Gen3G %>% filter(., (Coefficients.GenR > 0 & Coefficients.Gen3G > 0) | (Coefficients.GenR < 0 & Coefficients.Gen3G < 0)) %>% nrow(.)

GenR_FDRsig_in_Gen3G %>% filter(., (P_values.Gen3G < .05) & ((Coefficients.GenR > 0 & Coefficients.Gen3G > 0) | (Coefficients.GenR < 0 & Coefficients.Gen3G < 0)) ) %>% nrow(.)
13 / 78 * 100

cor.test(GenR_FDRsig_in_Gen3G$Coefficients.GenR, GenR_FDRsig_in_Gen3G$Coefficients.Gen3G, method = "pearson", use = "complete.obs")
cor.test(GenR_FDRsig_in_Gen3G$Coefficients.GenR, GenR_FDRsig_in_Gen3G$Coefficients.Gen3G, method = "spearman", use = "complete.obs")

# ==================================================================================================
# Validated miRNAs in miRClock-GA 
# ==================================================================================================
miRClock_lambda.min <- results_merged %>% filter(., Weights_lambda.min != 0)
miRClock_lambda.1se <- results_merged %>% filter(., Weights_lambda.1se != 0)
# in our full results
miRClock_lambda.min[miRClock_lambda.min$miRNA %in% GenR_FDRsig$miRNA,] %>% nrow() # 21 of 53 miRNAs in model were validated
miRClock_lambda.1se[miRClock_lambda.1se$miRNA %in% GenR_FDRsig$miRNA,] %>% nrow() # 16 of 26 miRNAs in model were validated

# miRNAs in clocks, but in Gen3G?
miRClock_lambda.min[miRClock_lambda.min$miRNA %in% results_in_both$miRNA,] %>% nrow() # 26 of 53 miRNAs in 
miRClock_lambda.1se[miRClock_lambda.1se$miRNA %in% results_in_both$miRNA,] %>% nrow() # 15 of 26 miRNAs in