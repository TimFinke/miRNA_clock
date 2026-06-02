# ==================================================================================================
# Dependencies & Functions
# ==================================================================================================
source("./Functions.R")
# ==================================================================================================
# Load data
# ==================================================================================================
# copy from data QC Project
#system("cp ~/GenR-miRNA-QC/data/data_clean/GenB/miRNA_GenR_counts_TMM_logCPM.xlsx ./data/miRNA_GenR_counts_TMM_logCPM.xlsx")
# read in data
#miRNAs_covariates <- read.xlsx("./data/miRNA_GenR.xlsx", 10,
#                               colNames = TRUE, rowNames = TRUE)

#load("./results/step2/miRNAs_logCPM_pooled_residuals.Rdata")
#load("./data/parallel_imputed_data_07_08_25_RF.Rdata") # RF 100 imputations 60 iterations
load("./data/data_pre_imputation_23_11_25.Rdata")
load("./data/parallel_imputed_data_23_11_25_RF.Rdata") # RF 100 imputations 60 iterations

#load("./results/step2/data_step3_13_08_25.Rdata") # data_step3.Rdata
#load("./results/step2/data_step3_imp&CC_13_08_25.Rdata")
load("./results/step2/data_step3_imp_05_12_25.Rdata")

#load("./data/train_test_splits_imp&CC.Rdata")
#load("./data/df_for_tim_2025-07-15.RData") # new data Isabel
#load("./results/step2/output_complete_cases.Rdata")
# ==================================================================================================
# Data QC
# ==================================================================================================
### Construct array_plate variable for correction DNAmClock-GA in imputed data
long_data <- complete(data_imputed_par, action = "long", include = TRUE)
long_data <- long_data %>% 
  mutate(
    array_plate = paste0(long_data$array, "_", ifelse(!is.na(long_data$array),
                                                      ifelse(long_data$array == "450k",
                                                             long_data$Sample_Plate_450k,
                                                             ifelse(long_data$array == "epic",
                                                                    long_data$Sample_Plate_epic, # epic level order is 1, 10, 11, 12, 2, 3 etc till 9. Causes numbering to be different but still consistent
                                                                    NA)
                                                      ),
                                                      NA)
    )
  ) %>%
  as.data.frame()
long_data$array_plate <- ifelse(long_data$array_plate == "NA_NA",
                                NA,
                                long_data$array_plate) %>% 
  factor()

### DNAmClock-GA array/plate correction
for (i in unique(long_data$.imp)) {
  long_data <- long_data %>%
    group_by(.imp) %>%
    mutate(
      Bohlin.raw = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Bohlin_complete), 
                          glm("Bohlin_complete ~ array_plate",
                              data = long_data %>% 
                                group_by(.imp) %>% 
                                filter(., .imp == i), 
                              family = gaussian(), 
                              na.action = na.exclude)$residuals,
                          NA),
      Knight.raw = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Knight_complete), 
                          glm("Knight_complete ~ array_plate",
                              data = long_data %>% 
                                group_by(.imp) %>% 
                                filter(., .imp == i), 
                              family = gaussian(), 
                              na.action = na.exclude)$residuals,
                          NA),
      Haftorn.raw = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Haftorn_complete), 
                           glm("(Haftorn_complete / 7) ~ array_plate",
                               data = long_data %>% 
                                 group_by(.imp) %>% 
                                 filter(., .imp == i), 
                               family = gaussian(), 
                               na.action = na.exclude)$residuals,
                           NA),
      Bohlin.diff = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Bohlin_complete), 
                           glm("(Bohlin_complete - GESTBIR) ~ array_plate",
                               data = long_data %>% 
                                 group_by(.imp) %>% 
                                 filter(., .imp == i), 
                               family = gaussian(), 
                               na.action = na.exclude)$residuals,
                           NA),
      Knight.diff = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Knight_complete), 
                           glm("(Knight_complete - GESTBIR) ~ array_plate",
                               data = long_data %>% 
                                 group_by(.imp) %>% 
                                 filter(., .imp == i), 
                               family = gaussian(), 
                               na.action = na.exclude)$residuals,
                           NA),
      Haftorn.diff = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Haftorn_complete), 
                            glm("((Haftorn_complete / 7) - GESTBIR) ~ array_plate",
                                data = long_data %>% 
                                  group_by(.imp) %>% 
                                  filter(., .imp == i), 
                                family = gaussian(), 
                                na.action = na.exclude)$residuals,
                            NA),
      Bohlin.res = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Bohlin_complete), 
                          glm("Bohlin_complete ~ GESTBIR + array_plate",
                              data = long_data %>% 
                                group_by(.imp) %>% 
                                filter(., .imp == i), 
                              family = gaussian(), 
                              na.action = na.exclude)$residuals,
                          NA),
      Knight.res = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Knight_complete), 
                          glm("Knight_complete ~ GESTBIR + array_plate",
                              data = long_data %>% 
                                group_by(.imp) %>% 
                                filter(., .imp == i), 
                              family = gaussian(), 
                              na.action = na.exclude)$residuals,
                          NA),
      Haftorn.res = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Haftorn_complete), 
                           glm("(Haftorn_complete / 7) ~ GESTBIR + array_plate", 
                               data = long_data %>% 
                                 group_by(.imp) %>% 
                                 filter(., .imp == i), 
                               family = gaussian(), 
                               na.action = na.exclude)$residuals,
                           NA),
      Bohlin_diff = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Bohlin_complete),
                           Bohlin_complete - GESTBIR, 
                           NA),
      Knight_diff = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Knight_complete),
                           Knight_complete - GESTBIR, 
                           NA),
      Haftorn_diff = ifelse(!is.na(filter(group_by(long_data, .imp), .imp == i)$Haftorn_complete),
                            (Haftorn_complete / 7) - GESTBIR, 
                            NA)
    )
}

long_data <- long_data %>%
  ungroup() %>%
  as.data.frame()

imputed_data_DNAm_fixed <- as.mids(long_data)
save(imputed_data_DNAm_fixed,
     file = paste0("./data/step3.imputed_data_DNAm_fixed_", date, ".Rdata"))
load(paste0("./data/step3.imputed_data_DNAm_fixed_05_12_25.Rdata")) # step3.imputed_data_DNAm_fixed.Rdata; 14_08_25
# ==================================================================================================
# Order miRClockGA to imputed data
# ==================================================================================================
miRClockGA.train <- full_join(IDCs$train_123, IDCs$train_132,
                              by = c("IDC", "GESTBIR"), suffix = c("_123", "_132")) %>%
  full_join(., IDCs$train_213, 
            by = c("IDC", "GESTBIR")) %>%
  full_join(., IDCs$train_231, 
            by = c("IDC", "GESTBIR"), suffix = c("_213", "_231")) %>%
  full_join(., IDCs$train_321, 
            by = c("IDC", "GESTBIR")) %>%
  full_join(., IDCs$train_101, 
            by = c("IDC", "GESTBIR"), suffix = c("_321", "_101")) %>%
  full_join(., IDCs$train_111, 
            by = c("IDC", "GESTBIR")) %>%
  full_join(., IDCs$train_222, 
            by = c("IDC", "GESTBIR"), suffix = c("_111", "_222")) %>%
  full_join(., IDCs$train_333, 
            by = c("IDC", "GESTBIR")) %>%
  full_join(., IDCs$train_1234, 
            by = c("IDC", "GESTBIR"), suffix = c("_333", "_1234"))

miRClockGA.test <- full_join(IDCs$test_123, IDCs$test_132,
                             by = c("IDC", "GESTBIR"), suffix = c("_123", "_132")) %>%
  full_join(., IDCs$test_213, 
            by = c("IDC", "GESTBIR")) %>%
  full_join(., IDCs$test_231, 
            by = c("IDC", "GESTBIR"), suffix = c("_213", "_231")) %>%
  full_join(., IDCs$test_321, 
            by = c("IDC", "GESTBIR")) %>%
  full_join(., IDCs$test_101, 
            by = c("IDC", "GESTBIR"), suffix = c("_321", "_101")) %>%
  full_join(., IDCs$test_111, 
            by = c("IDC", "GESTBIR")) %>%
  full_join(., IDCs$test_222, 
            by = c("IDC", "GESTBIR"), suffix = c("_111", "_222")) %>%
  full_join(., IDCs$test_333, 
            by = c("IDC", "GESTBIR")) %>%
  full_join(., IDCs$test_1234, 
            by = c("IDC", "GESTBIR"), suffix = c("_333", "_1234"))

# Order data and join with test and train datasets
order_impdata <- as.data.frame(imputed_data_DNAm_fixed$data$IDC)
colnames(order_impdata) <- "IDC"

miRClockGA.test_ordered <- left_join(order_impdata, miRClockGA.test, by = "IDC") # order on IDC in imputed dataset
miRClockGA.test_ordered$IDC <- NULL # drop IDC variable prior to merging
imputed_data_miRClockGA.test <- mice:::cbind.mids(imputed_data_DNAm_fixed, miRClockGA.test_ordered) # merging

miRClockGA.train_ordered <- left_join(order_impdata, miRClockGA.train, by = "IDC") # order on IDC in imputed dataset
miRClockGA.train_ordered$IDC <- NULL # drop IDC variable prior to merging
imputed_data_miRClockGA.train <- mice:::cbind.mids(imputed_data_miRClockGA.test, miRClockGA.train_ordered) # merging

# Make set with data for test set A only
imputed_data_miRClockGA.test_123 <- complete(imputed_data_miRClockGA.test, action = "long", include = TRUE) %>% 
  drop_na(., miRClockGA.lambda.min_123) %>%
  as.mids(.)

# ==================================================================================================
# Correlations Clocks
# ==================================================================================================
# Correlation clocks imputed data
cor_clocks <- miceadds::micombine.cor(imputed_data_miRClockGA.test_123, variables = c(outcome,
                                                                                  "miRClockGA.lambda.min_123",  
                                                                                  "Bohlin.raw", "Knight.raw", "Haftorn.raw",
                                                                                  "miRClockGA.lambda.min.res_123", 
                                                                                  "Bohlin.res", "Knight.res", "Haftorn.res"), 
                                      conf.level = 0.95,
                                      method = "pearson", nested = FALSE, 
                                      partial = NULL)
# Fix variable names
cor_clocks$variable1 %>% unique()
orig_name <- cor_clocks$variable1 %>% unique() %>% c()
replacement_name <- c("Gestational age", 
                      "DNAmClock-GA Bohlin", "DNAmClock-GA Knight", "DNAmClock-GA Haftorn",
                      "DNAmClock-AA Bohlin", "DNAmClock-AA Knight", "DNAmClock-AA Haftorn",
                      "miRClock-GA", 
                      "miRClock-AA ")
for (i in 1:length(orig_name)) {
  cor_clocks$variable1 <- gsub(orig_name[i], replacement_name[i], cor_clocks$variable1, fixed = TRUE)
  cor_clocks$variable2 <- gsub(orig_name[i], replacement_name[i], cor_clocks$variable2, fixed = TRUE)
}

# correlation matrix
cor_mat <- cor_clocks[, c(1:3)] %>% 
  pivot_wider(., 
              names_from = "variable1", 
              values_from = "r")
cor_mat <- cor_mat[c(nrow(cor_mat), 1:(nrow(cor_mat) - 1)), ] %>%
  as.data.frame(.)
rownames(cor_mat) <- cor_mat[, "variable2"]
cor_mat <- cor_mat[, -1]
cor_mat[is.na(cor_mat)] <- 1

# P matrix
p_mat <- cor_clocks[, c(1, 2, 9)] %>% 
  pivot_wider(., 
              names_from = "variable1", 
              values_from = "p")
p_mat <- p_mat[c(nrow(p_mat), 1:(nrow(p_mat) - 1)), ] %>% 
  as.data.frame()
rownames(p_mat) <- p_mat[, "variable2"]
p_mat <- p_mat[, -1]
p_mat[is.na(p_mat)] <- 0

# plot
cor_matrix <- ggcorrplot::ggcorrplot(cor_mat,
                                     p.mat = p_mat,
                                     insig = "blank",
                                     sig.level = .05,
                                     outline.col = "white",
                                     ggtheme = ggplot2::theme_gray,
                                     #hc.order = TRUE,
                                     title = "Correlation Epigenetic Clocks of Gestational Age",
                                     legend.title = "Correlation",
                                     #tl.cex = 2,
                                     colors = c("blue", "white", "red"),
                                     method = "square", # "circle"
                                     lab = TRUE,
                                     lab_size = 3
) +
  scale_y_discrete(limits = rev(rownames(cor_mat))) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5,
                              size = 15),
    axis.title.x = element_blank(), 
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 10,
                               angle = 35, 
                               vjust = 1,
                               hjust = 1),
    axis.text.y = element_text(size = 10),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 10),
    text = element_text(family = "Times New Roman")
  ) 

png(paste0("./results/step3/plots/correlation_matrix_clocks_", date, ".png"), width = 10, height = 7, units = "in", res = 800)
cor_matrix
dev.off()

# ==================================================================================================
# PREDICTORS
# ==================================================================================================
outcomes <- c(
  "WEIGHT",
  # Growth: BMI SDs
  "BMI_18_months",
  "BMI_3_years",
  "BMI_6_years",
  "BMI_10_years",
  "BMI_14_years",
  "BMI_17_years",
  # Motor
  "Touwen_3_months_motor_total", "Touwen_3_months_tone_total", "Touwen_3_months_tone_hypotone", "Touwen_3_months_tone_hypertone",
  "CDI_finemotor_6_months", "CDI_grossmotor_6_months", 
  "CDI_finemotor_12_months", "CDI_grossmotor_12_months", 
  "CDI_finemotor_18_months", "CDI_grossmotor_18_months", 
  "CDI_finemotor_24_months", "CDI_grossmotor_24_months", 
  # Adaptive: MCDI, LDS
  "MCDI_expressive_24_months", "MCDI_comprehensive_24_months", 
  "LDS_phrasedevelopment_30_months", "LDS_vocabularydevelopment_30_months", 
  "MCDI_expressive_36_months", "MCDI_comprehensive_36_months", 
  # Behavioural: CBCL
  "CBCL_attention_18_months", "CBCL_internalizing_problems_18_months", "CBCL_externalizing_problems_18_months", "CBCL_total_problems_18_months",
  "CBCL_attention_3_years", "CBCL_internalizing_problems_3_years", "CBCL_externalizing_problems_3_years", "CBCL_total_problems_3_years", 
  "CBCL_attention_6_years", "CBCL_internalizing_problems_6_years", "CBCL_externalizing_problems_6_years", "CBCL_total_problems_6_years", 
  "CBCL_attention_10_years", "CBCL_internalizing_problems_10_years", "CBCL_externalizing_problems_10_years", "CBCL_total_problems_10_years",
  "CBCL_attention_14_years", "CBCL_internalizing_problems_14_years", "CBCL_externalizing_problems_14_years", "CBCL_total_problems_14_years", 
  # Cognitive: Parca, BRIEF executive total, SON, CITO, WISC
  "PARCA_nonverbal_cognition_30_months",
  "BRIEF_executive_function_4_years",  
  "son_IQ_6_years", 
  "academic_achievement_12", 
  "wisc_IQ_14_years", 
  "BRIEF_executive_functioning_total_14_years"
  )

outcomes_names_fixed <- c(
  "Birthweight",
  # Growth: BMI SDs
  "BMI 18 months",
  "BMI 3 years",
  "BMI 6 years",
  "BMI 10 years",
  "BMI 14 years",
  "BMI 17 years",
  # Motor
  "Touwen motor total 3 months", "Touwen tone total 3 months", "Touwen tone hypotone 3 months", "Touwen tone hypertone 3 months",
  "CDI finemotor 6 months", "CDI grossmotor 6 months", 
  "CDI finemotor 12 months", "CDI grossmotor 12 months", 
  "CDI finemotor 18 months", "CDI grossmotor 18 months", 
  "CDI finemotor 24 months", "CDI grossmotor 24 months", 
  # Adaptive: MCDI, LDS
  "MCDI expressive 24 months", "MCDI comprehensive 24 months", 
  "LDS phrasedevelopment 30 months", "LDS vocabularydevelopment 30 months", 
  "MCDI expressive 36 months", "MCDI comprehensive 36 months", 
  # Behavioural: CBCL
  "CBCL attention 18 months", "CBCL internalizing problems 18 months", "CBCL externalizing problems 18 months", "CBCL total problems 18 months",
  "CBCL attention 3 years", "CBCL internalizing problems 3 years", "CBCL externalizing problems 3 years", "CBCL total problems 3 years", 
  "CBCL attention 6 years", "CBCL internalizing problems 6 years", "CBCL externalizing problems 6 years", "CBCL total problems 6 years", 
  "CBCL attention 10 years", "CBCL internalizing problems 10 years", "CBCL externalizing problems 10 years", "CBCL total problems 10 years",
  "CBCL attention 14 years", "CBCL internalizing problems 14 years", "CBCL externalizing problems 14 years", "CBCL total problems 14 years", 
  # Cognitive: Parca, BRIEF executive total, SON, CITO, WISC
  "PARCA nonverbal cognition 30 months",
  "BRIEF executive function 4 years",  
  "son IQ 6 years", 
  "academic achievement 12 years", 
  "WISC IQ 14 years", 
  "BRIEF executive functioning total 14 years"
  )

age_var <- c(
  NA,
  # Growth: BMI SDs
  "age_BMI_18_months",
  "age_BMI_3_years",
  "age_BMI_6_years",
  "age_BMI_10_years",
  "age_BMI_13_years", # typo, is at 14 years old
  "age_BMI_17_years",
  # Motor
  "age_touwen_3_months", "age_touwen_3_months", "age_touwen_3_months", "age_touwen_3_months",
  "age_CDI_6_months", "age_CDI_6_months",
  "age_CDI_12_months", "age_CDI_12_months",
  "age_CDI_18_months", "age_CDI_18_months",
  "age_CDI_24_months", "age_CDI_24_months",
  # Adaptive: MCDI, LDS
  "age_MCDI_24_months", "age_MCDI_24_months",
  "age_LDS_PARCA_30_months", "age_LDS_PARCA_30_months",
  "age_MCDI_36_months", "age_MCDI_36_months",
  # Behavioural: CBCL
  "age_BMI_18_months", "age_BMI_18_months", "age_BMI_18_months", "age_BMI_18_months", # age BMI is same as CBCL
  "age_CBCL_3_years", "age_CBCL_3_years", "age_CBCL_3_years", "age_CBCL_3_years",
  "age_CBCL_6_years", "age_CBCL_6_years", "age_CBCL_6_years", "age_CBCL_6_years",
  "age_CBCL_10_years", "age_CBCL_10_years", "age_CBCL_10_years", "age_CBCL_10_years",
  "age_CBCL_14_years", "age_CBCL_14_years", "age_CBCL_14_years", "age_CBCL_14_years", 
  # Cognitive: Parca, BRIEF executive total, SON, CITO, WISC
  "age_LDS_PARCA_30_months",
  "age_BRIEF_4_years",
  "age_son_6_years",
  "age_academic_achievement_12", 
  "wisc_age_14_years",
  "BRIEF_executive_functioning_age_14_years"
  )

developmental_domain <- c(
  " ", #"Birthweight",
  # Growth: BMI SDs
  "Growth",
  "Growth",
  "Growth",
  "Growth",
  "Growth",
  "Growth",
  # Motor
  "Motor", "Motor", "Motor", "Motor",
  "Motor", "Motor", 
  "Motor", "Motor", 
  "Motor", "Motor", 
  "Motor", "Motor", 
  # Adaptive: MCDI, LDS
  "Adaptive", "Adaptive", 
  "Adaptive", "Adaptive", 
  "Adaptive", "Adaptive", 
  # Behavioural: CBCL
  "Behavioural", "Behavioural", "Behavioural", "Behavioural",
  "Behavioural", "Behavioural", "Behavioural", "Behavioural", 
  "Behavioural", "Behavioural", "Behavioural", "Behavioural", 
  "Behavioural", "Behavioural", "Behavioural", "Behavioural",
  "Behavioural", "Behavioural", "Behavioural", "Behavioural", 
  # Cognitive: Parca, BRIEF executive total, SON, CITO, WISC
  "Cognitive",
  "Cognitive",  
  "Cognitive", 
  "Cognitive", 
  "Cognitive", 
  "Cognitive"
  )

covariates_sensitivity <- c(
  "covariate_education",
  "covariate_country_of_origin", "covariate_maternal_bmi",
  "covariate_birthweigth", "covariate_gestationalage",
  "covariate_smoking",
  "GENDER",
  "Concentration",
  "Haemolysis",
  "Bcell", "CD4T", "CD8T", 
  "Gran", "Mono", 
  "NK", "nRBC")

# ==================================================================================================
# Sensitivity analysis: GA estimation methods
# ==================================================================================================
### Check on LMP vs ultrasound
GA_est_meth <- read_sav("./data/FETALGROWTHLMP_13062019.sav") %>% 
  select(., c("idc", "gestagebirth_lmp"))
GA_est_meth$IDC <- GA_est_meth$idc %>% as.character()
GA_est_meth$idc <- NULL
# Full sample
check_full <- left_join(imputed_data_DNAm_fixed$data, GA_est_meth,
                   by = c("IDC"))
table(!is.na(check_full$gestagebirth_lmp), !is.na(check_full$GESTBIR)) # 437 with LMP GA estimation 
check_full$LMP_present <- !is.na(check_full$gestagebirth_lmp)
check_full$GA_mix <- ifelse(!is.na(check_full$gestagebirth_lmp),
                            check_full$gestagebirth_lmp,
                            check_full$GESTBIR)
# Comparing groups
cond_mean_GAmix_LMPvsUS_full <- with(check_full, tapply(GA_mix, LMP_present, mean))
reg_GAmix_LMPvsUS_meth_full <- glm(as.formula(paste("GA_mix ~ LMP_present")), data = check_full, family = gaussian(), na.action = na.omit) %>% summary()
cond_mean_GESTBIR_LMPvsUS_full <- with(check_full, tapply(GESTBIR, LMP_present, mean))
reg_GESTBIR_LMPvsUS_meth_full <- glm(as.formula(paste("GESTBIR ~ LMP_present")), data = check_full, family = gaussian(), na.action = na.omit) %>% summary()
# Comparing mean full group to mean LMP-present group
comp_mean_GESTBIR_LMPvsALL_full <- c(mean(check_full$GESTBIR), mean(check_full[check_full$LMP_present == TRUE, "GESTBIR"]))
ttest_GESTBIR_LMPvsALL_full <- t.test(check_full$GESTBIR, check_full[check_full$LMP_present == TRUE, "GESTBIR"])

# Check GA method for all splits
GA_meth_check_all_splits <- list()

for (seed in seeds) {
  ### Train split Model
  GA_meth_check_all_splits[[paste0("check_", seed, "_train")]] <- left_join(imputed_data_miRClockGA.train$data, GA_est_meth,
                                                                            by = c("IDC")) %>% filter(., !is.na(imputed_data_miRClockGA.train$data[[paste0("miRClockGA.lambda.min_", seed)]]))
  GA_meth_check_all_splits[[paste0("check_", seed, "_test")]] <- left_join(imputed_data_miRClockGA.test$data, GA_est_meth,
                                                                            by = c("IDC")) %>% filter(., !is.na(imputed_data_miRClockGA.test$data[[paste0("miRClockGA.lambda.min_", seed)]]))
  
  cat(paste0("\n For the training data of seed ", seed, " the division of people with LMP data (TRUE) vs those that don't (FALSE) is: \n"))
  print(
    table(!is.na(GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][["gestagebirth_lmp"]]), !is.na(GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][[paste0("miRClockGA.lambda.min_", seed)]]))
  )
  cat(paste0("\n For the test data of seed ", seed, " the division of people with LMP data (TRUE) vs those that don't (FALSE) is: \n"))
  print(
    table(!is.na(GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][["gestagebirth_lmp"]]), !is.na(GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][[paste0("miRClockGA.lambda.min_", seed)]]))
  )
  
  GA_meth_check_all_splits[[paste0("check_", seed, "_train_results")]][["cor_GESTBIR.US_miRClockGA.min"]] <- cor.test(GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][["GESTBIR"]], GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][[paste0("miRClockGA.lambda.min_", seed)]], method = "pearson", use = "complete.obs")
  GA_meth_check_all_splits[[paste0("check_", seed, "_train_results")]][["cor_GESTBIR.LMP_miRClockGA.min"]] <- cor.test(GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][["gestagebirth_lmp"]], GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][[paste0("miRClockGA.lambda.min_", seed)]], method = "pearson", use = "complete.obs")
  GA_meth_check_all_splits[[paste0("check_", seed, "_test_results")]][["cor_GESTBIR.US_miRClockGA.min"]] <- cor.test(GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][["GESTBIR"]], GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][[paste0("miRClockGA.lambda.min_", seed)]], method = "pearson", use = "complete.obs")
  GA_meth_check_all_splits[[paste0("check_", seed, "_test_results")]][["cor_GESTBIR.LMP_miRClockGA.min"]] <- cor.test(GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][["gestagebirth_lmp"]], GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][[paste0("miRClockGA.lambda.min_", seed)]], method = "pearson", use = "complete.obs")
  
  GA_meth_check_all_splits[[paste0("check_", seed, "_train_results")]][["cor_GESTBIR.US_miRClockGA.1se"]] <- cor.test(GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][["GESTBIR"]], GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][[paste0("miRClockGA.lambda.1se_", seed)]], method = "pearson", use = "complete.obs")
  GA_meth_check_all_splits[[paste0("check_", seed, "_train_results")]][["cor_GESTBIR.LMP_miRClockGA.1se"]] <- cor.test(GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][["gestagebirth_lmp"]], GA_meth_check_all_splits[[paste0("check_", seed, "_train")]][[paste0("miRClockGA.lambda.1se_", seed)]], method = "pearson", use = "complete.obs")
  GA_meth_check_all_splits[[paste0("check_", seed, "_test_results")]][["cor_GESTBIR.US_miRClockGA.1se"]] <- cor.test(GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][["GESTBIR"]], GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][[paste0("miRClockGA.lambda.1se_", seed)]], method = "pearson", use = "complete.obs")
  GA_meth_check_all_splits[[paste0("check_", seed, "_test_results")]][["cor_GESTBIR.LMP_miRClockGA.1se"]] <- cor.test(GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][["gestagebirth_lmp"]], GA_meth_check_all_splits[[paste0("check_", seed, "_test")]][[paste0("miRClockGA.lambda.1se_", seed)]], method = "pearson", use = "complete.obs")
  
  }
# GA measures
cor.test(GA_meth_check_all_splits$check_123_test$GESTBIR, GA_meth_check_all_splits$check_123_test$gestagebirth_lmp, use = "complete.obs")
# lambda min
GA_meth_check_all_splits$check_123_train_results$cor_GESTBIR.US_miRClockGA.min
GA_meth_check_all_splits$check_123_train_results$cor_GESTBIR.LMP_miRClockGA.min
GA_meth_check_all_splits$check_123_test_results$cor_GESTBIR.US_miRClockGA.min
GA_meth_check_all_splits$check_123_test_results$cor_GESTBIR.LMP_miRClockGA.min
# lambda 1se
GA_meth_check_all_splits$check_123_train_results$cor_GESTBIR.US_miRClockGA.1se
GA_meth_check_all_splits$check_123_train_results$cor_GESTBIR.LMP_miRClockGA.1se
GA_meth_check_all_splits$check_123_test_results$cor_GESTBIR.US_miRClockGA.1se
GA_meth_check_all_splits$check_123_test_results$cor_GESTBIR.LMP_miRClockGA.1se

## Check quality of models imputed data
GA_meth_check <- data.frame()

for (seed in c(1:length(seeds))) {
  cat(paste0(seeds[seed], "\n"))
  add_to_GA_meth_check <- data.frame(
    Seed = rep(seeds[seed], 8),
    Model = rep(LETTERS[seed], 8),
    Set = rep(c(rep("Train", 2), rep("Test", 2)), 2),
    Lambda.type = c(rep("Minimal", 4), rep("1 SE", 4)),
    GA.est.method = rep(c("Ultrasound", "Last Menstrual Period"), 4),
    Correlation = c(GA_meth_check_all_splits[[paste0("check_", seeds[seed], "_train_results")]][["cor_GESTBIR.US_miRClockGA.min"]][["estimate"]][[1]] %>% round(., 3),
                    GA_meth_check_all_splits[[paste0("check_", seeds[seed], "_train_results")]][["cor_GESTBIR.LMP_miRClockGA.min"]][["estimate"]][[1]] %>% round(., 3),
                    GA_meth_check_all_splits[[paste0("check_", seeds[seed], "_test_results")]][["cor_GESTBIR.US_miRClockGA.min"]][["estimate"]][[1]] %>% round(., 3),
                    GA_meth_check_all_splits[[paste0("check_", seeds[seed], "_test_results")]][["cor_GESTBIR.LMP_miRClockGA.min"]][["estimate"]][[1]] %>% round(., 3),
                    GA_meth_check_all_splits[[paste0("check_", seeds[seed], "_train_results")]][["cor_GESTBIR.US_miRClockGA.1se"]][["estimate"]][[1]] %>% round(., 3),
                    GA_meth_check_all_splits[[paste0("check_", seeds[seed], "_train_results")]][["cor_GESTBIR.LMP_miRClockGA.1se"]][["estimate"]][[1]] %>% round(., 3),
                    GA_meth_check_all_splits[[paste0("check_", seeds[seed], "_test_results")]][["cor_GESTBIR.US_miRClockGA.1se"]][["estimate"]][[1]] %>% round(., 3),
                    GA_meth_check_all_splits[[paste0("check_", seeds[seed], "_test_results")]][["cor_GESTBIR.LMP_miRClockGA.1se"]][["estimate"]][[1]] %>% round(., 3)
                    )
  )
  
  GA_meth_check <-  rbind(GA_meth_check, add_to_GA_meth_check)
}
GA_meth_check
### save results sensitivity analyses
write.xlsx(GA_meth_check, 
           file = paste0("./results/step3/GA_meth_check_", date, ".xlsx"),
           overwrite = FALSE)

# ==================================================================================================
# Descriptives complete dataset for supplement
# ==================================================================================================
descriptives_basic <- c(outcome, "WEIGHT",
                        "maternal_age", "covariate_maternal_bmi", 
                        "Haemolysis", "Concentration",
                        "Bcell", "CD4T", "CD8T", "Gran", "Mono", "NK", "nRBC")

descriptives <- describe(imputed_data_DNAm_fixed$data)[descriptives_basic, c(2, 3, 5, 4, 8, 9)]
descriptives <- descriptives %>% round(., 3)
descriptives[c(1), c(2, 3)] <- descriptives[c(1), c(2, 3)] %>% round(., 1)
descriptives[c(2, 6), ] <- descriptives[c(2, 6), ] %>% round(., 0)
descriptives[c(3, 4), c(2:6)] <- descriptives[c(3, 4), c(2:6)] %>% round(., 1)

descriptives <- rbind(
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., GENDER == 1) %>% nrow(.), " (", round(imputed_data_DNAm_fixed$data %>% filter(., GENDER == 1) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  #c(paste0(imputed_data_DNAm_fixed$data %>% filter(., GENDER == 0) %>% nrow(.), " (", round(imputed_data_DNAm_fixed$data %>% filter(., GENDER == 0) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100), "%)"),
  #  rep("", 8)),
  descriptives[c(1:4), ],
  c(rep("", 9)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., covariate_education == 3) %>% nrow(.), 
           " (", 
           round(imputed_data_DNAm_fixed$data %>% filter(., covariate_education == 3) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., covariate_education == 2) %>% nrow(.), 
           " (", 
           round(imputed_data_DNAm_fixed$data %>% filter(., covariate_education == 2) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., covariate_education == 1) %>% nrow(.), 
           " (", 
           round(imputed_data_DNAm_fixed$data %>% filter(., covariate_education == 1) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(rep("", 9)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., covariate_smoking == 1) %>% nrow(.), 
           " (", 
           round(imputed_data_DNAm_fixed$data %>% filter(., covariate_smoking == 1) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., covariate_smoking == 2) %>% nrow(.), 
           " (", 
           round(imputed_data_DNAm_fixed$data %>% filter(., covariate_smoking == 2) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., covariate_smoking == 3) %>% nrow(.), 
           " (", 
           round(imputed_data_DNAm_fixed$data %>% filter(., covariate_smoking == 3) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(rep("", 9)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., Haemolysis == 0) %>% nrow(.), " (", round(imputed_data_DNAm_fixed$data %>% filter(., Haemolysis == 0) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., Haemolysis == 1) %>% nrow(.), " (", round(imputed_data_DNAm_fixed$data %>% filter(., Haemolysis == 1) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., Haemolysis == 2) %>% nrow(.), " (", round(imputed_data_DNAm_fixed$data %>% filter(., Haemolysis == 2) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  c(paste0(imputed_data_DNAm_fixed$data %>% filter(., Haemolysis == 3) %>% nrow(.), " (", round(imputed_data_DNAm_fixed$data %>% filter(., Haemolysis == 3) %>% nrow(.) / imputed_data_DNAm_fixed$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  descriptives[c(6), ], 
  c(rep("", 9)),
  descriptives[c(7:13), ]
  
) %>% as.data.frame()
rownames(descriptives) <- c("N females",# "N males", 
                            "Gestational age (weeks)", "Birth weight (g)",
                            "Maternal age", "Maternal BMI",
                            "Maternal education level", "High", "Middle", "Low",
                            "Maternal smoking", "No", "Yes, until pregnancy was known", "Yes, continued during pregnancy",
                            "Haemolysis", "None", "A little", "Some", "Most",
                            "MiRNA concentration prior to dilution (pM)",
                            "Cell type proportions", 
                            "Bcell", "CD4T", "CD8T", "Granulocytes", "Monocytes", "NK", "nRBC")
colnames(descriptives) <- c("N", "Mean", "Median", "SD", "Min", "Max")
descriptives[5, 2] <- "24.0" # round to 24 while rest 1 decimal
descriptives[24, 6] <- "0.820" # rounds to .82 while rest 3 decimals
descriptives[27, 4] <- "0.080" # rounds to .08 while rest 3 decimals
descriptives <- cbind(rownames(descriptives),
                      descriptives)
colnames(descriptives)[1] <- "Variable"

## rest of descriptives added for supplement
descriptives_supp <- outcomes[-1]
descriptives_supplement <- describe(imputed_data_DNAm_fixed$data)[descriptives_supp, c(2, 3, 5, 4, 8, 9)]
rownames(descriptives_supplement) <- c(gsub("_", " ", rownames(descriptives_supplement), fixed = TRUE))
descriptives_supplement <- descriptives_supplement %>% round(., 3)
colnames(descriptives_supplement) <- c("N", "Mean", "Median", "SD", "Min", "Max")

descriptives_supplement <- cbind(rownames(descriptives_supplement),
                                 descriptives_supplement)
colnames(descriptives_supplement)[1] <- "Variable"

desc_total <- rbind(descriptives, descriptives_supplement)

## adding GA based on LMP to descriptives
descriptives_GALMP <- describe(check_full$gestagebirth_lmp)[, c(2, 3, 5, 4, 8, 9)]
rownames(descriptives_GALMP) <- "Gestational age - LMP based (weeks)"
descriptives_GALMP <- cbind(rownames(descriptives_GALMP), 
                            descriptives_GALMP)
colnames(descriptives_GALMP) <- c("Variable", "N", "Mean", "Median", "SD", "Min", "Max")
descriptives_GALMP[, c(3, 4)] <- descriptives_GALMP[, c(3, 4)] %>% round(., 1)
descriptives_GALMP[, c(5:7)] <- descriptives_GALMP[, c(5:7)] %>% round(., 3)
desc_total <- rbind(desc_total[c(1:2),],
                    descriptives_GALMP,
                    desc_total[c(3:nrow(desc_total)),])
# Fix name WISC in capital letters
desc_total[77, 1] <-  "WISC IQ 14 years"
## Saving descriptives
save(desc_total,
     file =  paste0("./results/step3/descriptives_supp_", date, ".Rdata"))

# ==================================================================================================
# Regressions for seed 123
# ==================================================================================================
phewas.lambda.min <- get_coefs_full(phen = outcomes, 
                                    imputed_data = imputed_data_miRClockGA.test,
                                    IDC_data = IDCs,
                                    test_or_train = "test",
                                    age_var = age_var,
                                    base_var = outcome,
                                    miR_var = "miRClockGA.lambda.min",
                                    seed = "123")
phewas.lambda.1se <- get_coefs_full(phen = outcomes, 
                                    imputed_data = imputed_data_miRClockGA.test,
                                    IDC_data = IDCs,
                                    test_or_train = "test",
                                    age_var = age_var,
                                    base_var = outcome,
                                    miR_var = "miRClockGA.lambda.1se", 
                                    seed = "123")


View(phewas.lambda.min$output)
View(phewas.lambda.min$output_ext)
View(phewas.lambda.1se$output)
View(phewas.lambda.1se$output_ext)

save(phewas.lambda.min,
     phewas.lambda.1se,
     file = paste0("./results/step3/Phewas_", date, ".Rdata"))
load("./results/step3/Phewas_05_12_25.Rdata")
# ==================================================================================================
# Prepping input data to run PheWas on all seeds through Step3.SLURM.R
# ==================================================================================================
save(imputed_data_miRClockGA.train, imputed_data_miRClockGA.test,
     IDCs,
     outcomes, age_var, outcome,
     file = paste0("./results/Input_PheWas_", date, ".Rdata"))
load("./results/step3/Phewas_SLURM_all_seeds_11_12_25.Rdata")

# ==================================================================================================
# Multiple testing correction - Galwey correction
# ==================================================================================================
### Calculate number of effective tests
cor_Galwey <- miceadds::micombine.cor(imputed_data_miRClockGA.test, 
                                      variables = outcomes, 
                                      conf.level = 0.95,
                                      method = "pearson")
cor_Galwey <- cor_Galwey[, c(1:3)] %>% 
  pivot_wider(., 
              names_from = "variable1", 
              values_from = "r")
cor_Galwey <- cor_Galwey[c(51, 1:50), ] %>% 
  as.data.frame()
rownames(cor_Galwey) <- cor_Galwey[, "variable2"]
cor_Galwey <- cor_Galwey[, -1]

cor_Galwey[is.na(cor_Galwey)] <- 1
N_eff_tests <- meff(cor_Galwey, method = "galwey")

.05 / N_eff_tests
P_columns <- colnames(phewas.allseeds$phewas.test_lambda.min_seed.123$output)[c(4, 7, 10, 13, 16, 19, 22, 25, 28, 31)]

### Applying Galwey correction
for (seed in seeds) {
  phewas.allseeds[[paste0("phewas.train_lambda.min_seed.", seed)]][["output"]] <- add_Galwey(phewas.allseeds[[paste0("phewas.train_lambda.min_seed.", seed)]][["output"]],
                                                                                             N_eff_tests,
                                                                                            P_columns)
  phewas.allseeds[[paste0("phewas.train_lambda.min_seed.", seed)]][["output_ext"]] <- add_Galwey(phewas.allseeds[[paste0("phewas.train_lambda.min_seed.", seed)]][["output_ext"]],
                                                                                                N_eff_tests,
                                                                                                P_columns)
  phewas.allseeds[[paste0("phewas.train_lambda.1se_seed.", seed)]][["output"]] <- add_Galwey(phewas.allseeds[[paste0("phewas.train_lambda.1se_seed.", seed)]][["output"]],
                                                                                            N_eff_tests,
                                                                                            P_columns)
  phewas.allseeds[[paste0("phewas.train_lambda.1se_seed.", seed)]][["output_ext"]] <- add_Galwey(phewas.allseeds[[paste0("phewas.train_lambda.1se_seed.", seed)]][["output_ext"]],
                                                                                                N_eff_tests,
                                                                                                P_columns)
  
  phewas.allseeds[[paste0("phewas.test_lambda.min_seed.", seed)]][["output"]] <- add_Galwey(phewas.allseeds[[paste0("phewas.test_lambda.min_seed.", seed)]][["output"]],
                                                                                       N_eff_tests,
                                                                                       P_columns)
  phewas.allseeds[[paste0("phewas.test_lambda.min_seed.", seed)]][["output_ext"]] <- add_Galwey(phewas.allseeds[[paste0("phewas.test_lambda.min_seed.", seed)]][["output_ext"]],
                                                                                           N_eff_tests,
                                                                                           P_columns)
  phewas.allseeds[[paste0("phewas.test_lambda.1se_seed.", seed)]][["output"]] <- add_Galwey(phewas.allseeds[[paste0("phewas.test_lambda.1se_seed.", seed)]][["output"]],
                                                                                       N_eff_tests,
                                                                                       P_columns)
  phewas.allseeds[[paste0("phewas.test_lambda.1se_seed.", seed)]][["output_ext"]] <- add_Galwey(phewas.allseeds[[paste0("phewas.test_lambda.1se_seed.", seed)]][["output_ext"]],
                                                                                           N_eff_tests,
                                                                                           P_columns)
}


View(phewas.allseeds$phewas.test_lambda.min_seed.123$output)
View(cbind.data.frame(phewas.allseeds$phewas.test_lambda.min_seed.123$output[, 1], 
                      round(phewas.allseeds$phewas.test_lambda.min_seed.123$output[, c(2:31)], 3), 
                      phewas.allseeds$phewas.test_lambda.min_seed.123$output[, 42]))

phewas.allseeds$phewas.test_lambda.min_seed.123$output %>%
  mutate(across(where(is.numeric), ~ round(.x, digits = 2))) %>%
  View(.)
phewas.allseeds$phewas.test_lambda.min_seed.123$output_ext %>%
  mutate(across(where(is.numeric), ~ round(.x, digits = 2))) %>%
  View(.)

View(phewas.allseeds$phewas.test_lambda.min_seed.123$output_ext)
# saving for supplementary results
save(phewas.allseeds, 
     file = paste0("./results/step3/phewas.allseeds_", date, ".Rdata"))

### Check on sig
phewas.allseeds$phewas.test_lambda.min_seed.123$output[1, c("P_miR.res", "Galwey_miR.res")] # nominal
phewas.allseeds$phewas.test_lambda.min_seed.123$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # Galwey

phewas.allseeds$phewas.test_lambda.min_seed.132$output[1, c("P_miR.res", "Galwey_miR.res")] # nominal
phewas.allseeds$phewas.test_lambda.min_seed.132$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # nominal

phewas.allseeds$phewas.test_lambda.min_seed.213$output[1, c("P_miR.res", "Galwey_miR.res")] # nominal
phewas.allseeds$phewas.test_lambda.min_seed.213$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # nominal

phewas.allseeds$phewas.test_lambda.min_seed.231$output[1, c("P_miR.res", "Galwey_miR.res")] # nominal
phewas.allseeds$phewas.test_lambda.min_seed.231$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # Galwey

phewas.allseeds$phewas.test_lambda.min_seed.321$output[1, c("P_miR.res", "Galwey_miR.res")] # Galwey
phewas.allseeds$phewas.test_lambda.min_seed.321$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # Galwey

phewas.allseeds$phewas.test_lambda.min_seed.101$output[1, c("P_miR.res", "Galwey_miR.res")] # Galwey
phewas.allseeds$phewas.test_lambda.min_seed.101$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # Galwey

phewas.allseeds$phewas.test_lambda.min_seed.111$output[1, c("P_miR.res", "Galwey_miR.res")] # Galwey
phewas.allseeds$phewas.test_lambda.min_seed.111$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # Galwey

phewas.allseeds$phewas.test_lambda.min_seed.222$output[1, c("P_miR.res", "Galwey_miR.res")] # nominal
phewas.allseeds$phewas.test_lambda.min_seed.222$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # nominal

phewas.allseeds$phewas.test_lambda.min_seed.333$output[1, c("P_miR.res", "Galwey_miR.res")] # nominal
phewas.allseeds$phewas.test_lambda.min_seed.333$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # nominal

phewas.allseeds$phewas.test_lambda.min_seed.1234$output[1, c("P_miR.res", "Galwey_miR.res")] # Galwey
phewas.allseeds$phewas.test_lambda.min_seed.1234$output_ext[1, c("P_miR.res", "Galwey_miR.res")] # nominal

### Check on effect sizes between base and extended models
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod0
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod0_ext
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod1_GA[c(1, 2, 28),]
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod1_ext_GA[c(1, 2, 28:33, 34),]
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod1_miR.raw[c(1, 2, 28), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod1_ext_miR.raw[c(1, 2, 28:33, 34), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod2_miR.res[c(1, 2, 28, 29), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod2_ext_miR.res[c(1, 2, 28:33, 34, 35), ]

# R^2
phewas.allseeds$phewas.test_lambda.min_seed.123$output[c(1:7), c("outcome", "R2_GA", "P_GA", "R2_miR.res", "P_miR.res")] # miRClock-AA nominal sig
phewas.allseeds$phewas.test_lambda.min_seed.123$output_ext[c(1:7), c("outcome", "R2_GA", "P_GA", "R2_miR.res", "P_miR.res")] # miRClock-AA Galwey sig

### Check on effect sizes birthweight & childhood BMI
# birthweigth
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod2_miR.res[c(1, 28, 29, 2), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$WEIGHT_mod2_ext_miR.res[c(1, 34, 35, 2, 28:33), ]
# BMI 18 months
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_18_months_mod2_miR.res[c(1, 29, 30, 2), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_18_months_mod2_ext_miR.res[c(1, 35, 36, 2, 28:33), ]
# BMI 3 years
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_3_years_mod2_miR.res[c(1, 29, 30, 2), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_3_years_mod2_ext_miR.res[c(1, 35, 36, 2, 28:33), ]
# BMI 6 years
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_6_years_mod2_miR.res[c(1, 29, 30, 2), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_6_years_mod2_ext_miR.res[c(1, 35, 36, 2, 28:33), ]
# BMI 10 years
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_10_years_mod2_miR.res[c(1, 29, 30, 2), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_10_years_mod2_ext_miR.res[c(1, 35, 36, 2, 28:33), ]
# BMI 14 years
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_14_years_mod2_miR.res[c(1, 29, 30, 2), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_14_years_mod2_ext_miR.res[c(1, 35, 36, 2, 28:33), ]
# BMI 17 years
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_17_years_mod2_miR.res[c(1, 29, 30, 2), ]
phewas.allseeds$phewas.test_lambda.min_seed.123$BMI_17_years_mod2_ext_miR.res[c(1, 35, 36, 2, 28:33), ]

# ==================================================================================================
# PheWAS plots
# ==================================================================================================
### Plots all 10 PheWASes
plot_phewas.train_lambda.min <- plot_phewas(phewas.allseeds, train_or_test = "train", lambda = "lambda.min", 
                                           phen = outcomes, phen_cleaned = outcomes_names_fixed, category = developmental_domain)
plot_phewas.test_lambda.min <- plot_phewas(phewas.allseeds, train_or_test = "test", lambda = "lambda.min", 
                                           phen = outcomes, phen_cleaned = outcomes_names_fixed, category = developmental_domain)
plot_phewas.train_lambda.1se <- plot_phewas(phewas.allseeds, train_or_test = "train", lambda = "lambda.1se", 
                                           phen = outcomes, phen_cleaned = outcomes_names_fixed, category = developmental_domain)
plot_phewas.test_lambda.1se <- plot_phewas(phewas.allseeds, train_or_test = "test", lambda = "lambda.1se", 
                                           phen = outcomes, phen_cleaned = outcomes_names_fixed, category = developmental_domain)
## lambda.min
# train data
plot_phewas.train_lambda.min$combined_base
plot_phewas.train_lambda.min$combined_ext
# test data
plot_phewas.test_lambda.min$combined_base
plot_phewas.test_lambda.min$combined_ext
## lambda.1se
# train data
plot_phewas.train_lambda.1se$combined_base
plot_phewas.train_lambda.1se$combined_ext
# test data
plot_phewas.test_lambda.1se$combined_base
plot_phewas.test_lambda.1se$combined_ext

## Saving figures
# lambda.min
png(paste0("./results/step3/plots/phewas.train.combo_lambda.min_main_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.train_lambda.min$combined_base
dev.off()
png(paste0("./results/step3/plots/phewas.train.combo_lambda.min_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.train_lambda.min$combined_ext
dev.off()
png(paste0("./results/step3/plots/phewas.test.combo_lambda.min_main_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.test_lambda.min$combined_base
dev.off()
png(paste0("./results/step3/plots/phewas.test.combo_lambda.min_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.test_lambda.min$combined_ext
dev.off()
# lambda.1se
png(paste0("./results/step3/plots/phewas.train.combo_lambda.1se_main_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.train_lambda.1se$combined_base
dev.off()
png(paste0("./results/step3/plots/phewas.train.combo_lambda.1se_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.train_lambda.1se$combined_ext
dev.off()
png(paste0("./results/step3/plots/phewas.test.combo_lambda.1se_main_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.test_lambda.1se$combined_base
dev.off()
png(paste0("./results/step3/plots/phewas.test.combo_lambda.1se_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.test_lambda.1se$combined_ext
dev.off()

### Plots individual model (seed 123)
plot_phewas.123.train.lambda.min <- plot_phewas.ind_seed(phewas.allseeds, 
                                                   train_or_test = "train",
                                                   seed = "123", 
                                                   phen = outcomes,
                                                   phen_cleaned = outcomes_names_fixed,
                                                   category = developmental_domain,
                                                   lambda = "lambda.min",
                                                   show_legend = TRUE,
                                                   panel_titles = c("miRClock-AA", 
                                                                    "Bohlin", 
                                                                    "Knight", 
                                                                    "Haftorn"))
plot_phewas.123.test.lambda.min <- plot_phewas.ind_seed(phewas.allseeds, 
                                                        train_or_test = "test",
                                                        seed = "123", 
                                                        phen = outcomes,
                                                        phen_cleaned = outcomes_names_fixed,
                                                        category = developmental_domain,
                                                        lambda = "lambda.min",
                                                        show_legend = TRUE,
                                                        panel_titles = c("miRClock-AA", 
                                                                         "Bohlin", 
                                                                         "Knight", 
                                                                         "Haftorn"))
plot_phewas.123.train.lambda.1se <- plot_phewas.ind_seed(phewas.allseeds, 
                                                   train_or_test = "train",
                                                   seed = "123", 
                                                   phen = outcomes,
                                                   phen_cleaned = outcomes_names_fixed,
                                                   category = developmental_domain,
                                                   lambda = "lambda.1se",
                                                   show_legend = TRUE,
                                                   panel_titles = c("miRClock-AA", 
                                                                    "Bohlin", 
                                                                    "Knight", 
                                                                    "Haftorn"))
plot_phewas.123.test.lambda.1se <- plot_phewas.ind_seed(phewas.allseeds, 
                                                        train_or_test = "test",
                                                        seed = "123", 
                                                        phen = outcomes,
                                                        phen_cleaned = outcomes_names_fixed,
                                                        category = developmental_domain,
                                                        lambda = "lambda.1se",
                                                        show_legend = TRUE,
                                                        panel_titles = c("miRClock-AA", 
                                                                         "Bohlin", 
                                                                         "Knight", 
                                                                         "Haftorn"))

## lambda.min
# train data
plot_phewas.123.train.lambda.min$main
plot_phewas.123.train.lambda.min$extended
plot_phewas.123.train.lambda.min$base_vs_ext
# test data
plot_phewas.123.test.lambda.min$main
plot_phewas.123.test.lambda.min$extended
plot_phewas.123.test.lambda.min$base_vs_ext
## lambda.1se
# train data
plot_phewas.123.train.lambda.1se$main
plot_phewas.123.train.lambda.1se$extended
plot_phewas.123.train.lambda.1se$base_vs_ext
# test data
plot_phewas.123.test.lambda.1se$main
plot_phewas.123.test.lambda.1se$extended
plot_phewas.123.test.lambda.1se$base_vs_ext

## Saving figures
# lambda.min
png(paste0("./results/step3/plots/phewas.train.123_lambda.min_main_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.train.lambda.min$main
dev.off()
png(paste0("./results/step3/plots/phewas.train.123_lambda.min_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.train.lambda.min$extended
dev.off()
png(paste0("./results/step3/plots/phewas.train.123_lambda.min_base_vs_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.train.lambda.min$base_vs_ext
dev.off()
png(paste0("./results/step3/plots/phewas.test.123_lambda.min_main_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.test.lambda.min$main
dev.off()
png(paste0("./results/step3/plots/phewas.test.123_lambda.min_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.test.lambda.min$extended
dev.off()
png(paste0("./results/step3/plots/phewas.test.123_lambda.min_base_vs_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.test.lambda.min$base_vs_ext
dev.off()
# lambda.1se
png(paste0("./results/step3/plots/phewas.train.123_lambda.1se_main_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.train.lambda.1se$main
dev.off()
png(paste0("./results/step3/plots/phewas.train.123_lambda.1se_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.train.lambda.1se$extended
dev.off()
png(paste0("./results/step3/plots/phewas.train.123_lambda.1se_base_vs_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.train.lambda.1se$base_vs_ext
dev.off()
png(paste0("./results/step3/plots/phewas.test.123_lambda.1se_main_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.test.lambda.1se$main
dev.off()
png(paste0("./results/step3/plots/phewas.test.123_lambda.1se_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.test.lambda.1se$extended
dev.off()
png(paste0("./results/step3/plots/phewas.test.123_lambda.1se_base_vs_ext_", date, ".png"), width = width, height = height, units = "in", res = res)
plot_phewas.123.test.lambda.1se$base_vs_ext
dev.off()

### Plots CLEPIC
plot_phewas.CLEPIC <- plot_phewas.ind_seed(phewas.allseeds, 
                                         train_or_test = "test",
                                         seed = "123", 
                                         phen = outcomes[1:7],
                                         phen_cleaned = outcomes_names_fixed[1:7],
                                         category = developmental_domain[1:7],
                                         lambda = "lambda.min",
                                         show_legend = TRUE,
                                         panel_titles = c("miRClock-AA", 
                                                          "Bohlin", 
                                                          "Knight", 
                                                          "Haftorn"))
## saving figures
png(paste0("./results/step3/plots/phewas.CLEPIC_main_", date, ".png"), width = width, height = 5, units = "in", res = res)
plot_phewas.CLEPIC$main
dev.off()
png(paste0("./results/step3/plots/phewas.CLEPIC_extended_", date, ".png"), width = width, height = 5, units = "in", res = res)
plot_phewas.CLEPIC$extended
dev.off()
png(paste0("./results/step3/plots/phewas.CLEPIC_base_vs_ext_", date, ".png"), width = width, height = 5, units = "in", res = res)
plot_phewas.CLEPIC$base_vs_ext
dev.off()
# Append Gen3G plots
system(paste0("convert -append ./results/step3/plots/phewas.CLEPIC_main_02_06_26.png ./results/step3/plots/phewas.CLEPIC_extended_02_06_26.png ./results/step3/plots/phewas.CLEPIC_", date, ".png"))

# ==================================================================================================
# Results over all 10 repeated CV models
# ==================================================================================================
testdata_output_counts_lambda.min <- aggregate_galwey_counts(phewas.allseeds, train_or_test = "test", lambda = "lambda.min", seeds = seeds, type = "output")
testdata_output_ext_counts_lambda.min <- aggregate_galwey_counts(phewas.allseeds, train_or_test = "test", lambda = "lambda.min", seeds = seeds, type = "output_ext")

testdata_output_counts_lambda.1se <- aggregate_galwey_counts(phewas.allseeds, train_or_test = "test", lambda = "lambda.1se", seeds = seeds, type = "output")
testdata_output_ext_counts_lambda.1se <- aggregate_galwey_counts(phewas.allseeds, train_or_test = "test", lambda = "lambda.1se", seeds = seeds, type = "output_ext")

View(testdata_output_counts_lambda.min)
View(testdata_output_ext_counts_lambda.min)
View(testdata_output_counts_lambda.1se)
View(testdata_output_ext_counts_lambda.1se)

write.xlsx(list(testdata_output_counts_lambda.min,
                testdata_output_ext_counts_lambda.min,
                testdata_output_counts_lambda.1se,
                testdata_output_ext_counts_lambda.1se),
           file = paste0("./results/step3/testdata_output_counts_", date, ".xlsx"),
           sheetName = c("lambda.min_main",
                         "lambda.min_ext",
                         "lambda.1se_main",
                         "lambda.1se_ext"))

# ==================================================================================================
# Sanity check: Correlation miRClock-GA with extended covariates
# ==================================================================================================
imputed_data_miRClockGA.test_123_conv <- imputed_data_miRClockGA.test_123 %>%
  complete(., action = "long", include = TRUE) %>%
  mutate(
    covariate_education = as.numeric(covariate_education),
    covariate_smoking = as.numeric(covariate_smoking)
  ) %>% 
  as.mids(.)

# Correlations in imputed data
cor_extcovs <- miceadds::micombine.cor(imputed_data_miRClockGA.test_123_conv, variables = c(outcome, "WEIGHT",
                                                                                      "miRClockGA.lambda.min_123", 
                                                                                      "covariate_education", 
                                                                                      "covariate_maternal_bmi", 
                                                                                      "covariate_smoking",
                                                                                      "maternal_age"), 
                                      conf.level = 0.95,
                                      method = "pearson", nested = FALSE, 
                                      partial = NULL)
# Fix variable names
cor_extcovs$variable1 %>% unique()
orig_name <- cor_extcovs$variable1 %>% unique() %>% c()
replacement_name <- c("Gestational age", "Birthweight",
                      "Maternal education", "Maternal BMI", "Maternal smoking",
                      "Maternal age", 
                      "miRClock-GA")
for (i in 1:length(orig_name)) {
  cor_extcovs$variable1 <- gsub(orig_name[i], replacement_name[i], cor_extcovs$variable1, fixed = TRUE)
  cor_extcovs$variable2 <- gsub(orig_name[i], replacement_name[i], cor_extcovs$variable2, fixed = TRUE)
}

# correlation matrix
cor_extcovs_mat <- cor_extcovs[, c(1:3)] %>% 
  pivot_wider(., 
              names_from = "variable1", 
              values_from = "r")
cor_extcovs_mat <- cor_extcovs_mat[c(nrow(cor_extcovs_mat), 1:(nrow(cor_extcovs_mat) - 1)), ] %>%
  as.data.frame(.)
rownames(cor_extcovs_mat) <- cor_extcovs_mat[, "variable2"]
cor_extcovs_mat <- cor_extcovs_mat[, -1]
cor_extcovs_mat[is.na(cor_extcovs_mat)] <- 1

# P matrix
p_extcovs_mat <- cor_extcovs[, c(1, 2, 9)] %>% 
  pivot_wider(., 
              names_from = "variable1", 
              values_from = "p")
p_extcovs_mat <- p_extcovs_mat[c(nrow(p_extcovs_mat), 1:(nrow(p_extcovs_mat) - 1)), ] %>% 
  as.data.frame()
rownames(p_extcovs_mat) <- p_extcovs_mat[, "variable2"]
p_extcovs_mat <- p_extcovs_mat[, -1]
p_extcovs_mat[is.na(p_extcovs_mat)] <- 0

# plot
cor_extcovs_matrix <- ggcorrplot::ggcorrplot(cor_extcovs_mat,
                                     #p.mat = p_extcovs_mat,
                                     #insig = "blank",
                                     sig.level = .05,
                                     outline.col = "white",
                                     ggtheme = ggplot2::theme_gray,
                                     #hc.order = TRUE,
                                     title = "Correlation Extended Covariates",
                                     legend.title = "Correlation",
                                     #tl.cex = 2,
                                     colors = c("blue", "white", "red"),
                                     method = "square", # "circle"
                                     lab = TRUE,
                                     lab_size = 3
) +
  scale_y_discrete(limits = rev(rownames(cor_extcovs_mat))) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5,
                              size = 15),
    axis.title.x = element_blank(), 
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 10,
                               angle = 35, 
                               vjust = 1,
                               hjust = 1),
    axis.text.y = element_text(size = 10),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 10),
    text = element_text(family = "Times New Roman")
  ) 

png(paste0("./results/step3/plots/cor_extcovs_matrix_", date, ".png"), width = 10, height = 7, units = "in", res = 800)
cor_extcovs_matrix
dev.off()
# ==================================================================================================
# Sensitivity Check: Correlating GA with outcomes in the full GenR-cohort
# ==================================================================================================
load("./data/data_full_sensitivity_check_step3_05_01_26.Rdata")

names.use <- names(data_full)[(names(data_full) %in% c(outcome, outcomes, covariates_sensitivity))]
df.subset <- data_full[, names.use]

# force as numeric for corr.test
df.subset$GENDER <- df.subset$GENDER %>% as.numeric()
df.subset$covariate_education <- df.subset$covariate_education %>% as.numeric()
df.subset$covariate_smoking <- df.subset$covariate_smoking %>% as.numeric()
#names_fix <- as.data.frame(matrix(c(outcomes, outcomes_names_fixed), nrow = length(outcomes)))
colnames(df.subset) <- gsub("_", " ", colnames(df.subset))
colnames(df.subset)[1:3] <- c("GA", "Gender", "Birthweight") 

# correlate
correlation_full.cohort <- corr.test(df.subset,
                                     use = "complete.obs",
                                     method = "pearson")

cor_matrix <- correlation_full.cohort$r %>%
  as.data.frame(.)
p_matrix <- correlation_full.cohort$p %>%
  as.data.frame(.)

# plot
cor_matrix_full_cohort <- ggcorrplot::ggcorrplot(cor_matrix,
                                                 p.mat = p_matrix,
                                                 insig = "blank",
                                                 outline.col = "white",
                                                 ggtheme = ggplot2::theme_gray,
                                                 #hc.order = TRUE,
                                                 colors = c("blue", "white", "red"),
                                                 tl.cex = 20) + 
  theme(axis.text.x = element_text(angle = 90, 
                                   vjust = 0.5, 
                                   hjust = 1),
        text = element_text(family = "Times New Roman"))
# saving plot & results
png(paste0("./results/step3/plots/correlation_matrix_GA_full_cohort_", date, ".png"), width = 25, height = 25, units = "in", res = 800)
cor_matrix_full_cohort
dev.off()

write.xlsx(cor_matrix, 
           file = paste0("./results/step3/GA_corr_matrix_full.cohort_", date, ".xlsx"),
           overwrite = FALSE)
write.xlsx(p_matrix, 
           file = paste0("./results/step3/GA_p_matrix_full.cohort_", date, ".xlsx"),
           overwrite = FALSE)