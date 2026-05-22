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
#miRNAs_logCPM_with_IDC <- read.xlsx("./data/miRNA_GenR_counts_TMM_WIN_logCPM.xlsx", 1,
#                                    colNames = TRUE, rowNames = FALSE)[, c(1, 3:2085)] # Dropping column Sample.Name
miRNAs_logCPM <- read.xlsx("./data/miRNA_GenR_counts_TMM_WIN_logCPM.xlsx", 1,
                           colNames = TRUE, rowNames = FALSE)[, c(1, 3:2085)] # Dropping column Sample.Name
miRNAs_covariates <- read.xlsx("./data/miRNA_GenR.xlsx", 10,
                               colNames = TRUE, rowNames = TRUE) %>%
  select(., c("IDC", "GENDER", "WEIGHT",
              "Haemolysis", "Concentration", "Plaat",
              "Bcell", "CD4T", "CD8T", "Gran", "Mono", "NK", "nRBC",
              "GESTBIR")
  )

# Reconstruct miRNAs_covariates for dataset correcting for all covariates due to missing cell types
missing_cell_types <- as.logical(!is.na(miRNAs_covariates$Bcell))
miRNAs_covariates_NAcells <- miRNAs_covariates[missing_cell_types, ]
# Touwen
Touwen <- read_sav("./data/Fadila final moto only 4006 updated.sav") %>%
  select(., c("IDC", "IDM", 
              "cor2FINAL", "cor3FINAL",
              "hypoFINAL", "hyperFINAL",
              "age_wksFINAL"))
colnames(Touwen) <- c("IDC", "IDM", 
                      "Touwen_3_months_motor_total",
                      "Touwen_3_months_tone_total",
                      "Touwen_3_months_tone_hypotone",
                      "Touwen_3_months_tone_hypertone",
                      "age_touwen_3months")
# GA estimation method
GA_estimate_method <- read_sav("./data/CHILD-ALLGENERALDATA_10022025.sav") %>%
  select(., c("IDC", "IDM",
              "DATERING"))
# BMI SDs scores
bmi_0_4 <- read_sav("./data/Child_Growth_0-4Y_20250526.sav") %>%
  select(., c("IDC", 
             #"SDSBMI_CB05t10m", "age_CB05t10m", # BMI at 6 months; not  "BMI_CB05t10m"
              #"SDSBMI_CB10t13m", "age_CB10t13m", # BMI at 1 year; not "BMI_CB10t13m"
              "SDSBMI_CB13t17m", "age_CB13t17m", # BMI at 1.5 year; not "BMI_CB13t17m"
              #"SDSBMI_CB23t29m", "age_CB23t29m", # BMI at 2 years; not "BMI_CB23t29m"
              "SDSBMI_CB35t44m", "age_CB35t44m")) # BMI at 3 years; not "BMI_CB35t44m"
bmi_6 <- read_sav("./data/Child_Growth_Visit05Y_20250910.sav") %>%
  select(., c("IDC",
              "sdsfbmiforage", "agey_child_v05y")) # BMI at 6; not "bmi_child_v05y"
bmi_10 <- read_sav("./data/Child_Growth_Visit09Y_20250910.sav") %>%
  select(., c("IDC",
              "sdsfbmi_child_v09y", "agey_child_v109y")) # BMI at 10; not "bmi_child_v09y"
bmi_14 <- read_sav("./data/CHILDGROWTH13_10122020.sav") %>%
  select(., c("IDC", 
              "sdsbmiforage13childF", "AGECHILD13"))
bmi_17 <- read_sav("./data/CHILDGROWTH17_01102024.sav") %>%
  select(., c("IDC", 
              "sdsbmiforage17childT", "agechild_antro17"))

# CBCL
CBCL_18mths <- read_sav("./data/Child_CBCL_GR1029_20250918.sav") %>%
  select(., c("IDC",
              "attentionprob.tscore_child_q18m",
              "internprob.tscore_child_q18m",
              "externprob.tscore_child_q18m",
              "totalprob.tscore_child_q18m",
  ))
CBCL_3 <- read_sav("./data/Child_CBCL_Quest36M_20250918.sav") %>%
  select(., c("IDC",
              "attentionprob.tscore_child_qm.35m",
              "internprob.tscore_child_qm.35m",
              "externprob.tscore_child_qm.35m" , 
              "totalprob.tscore_child_qm.35m",
              "agem_child_q1.36m"))
CBCL_6 <- read_sav("./data/Child_CBCL_GR1075_20250805.sav") %>%
  select(., c("IDC",
              "Attention_Problems_TScore_5",
              "Internalizing_Problems_TScore_5",
              "Externalizing_Problems_TScore_5",
              "Total_Problems_TScore_5",
              "agechild_GR1075"))
CBCL_10 <- read_sav("./data/Child_CBCL_Quest09Y_20250805.sav") %>%
  select(., c("IDC",
              "Attention_Problems_TScore_9m",
              "Internalizing_Problems_TScore_9m", 
              "Externalizing_Problems_TScore_9m",
              "Total_Problems_TScore_9m",
              "AgeChild_CBCL9m"))
CBCL_14 <- read_sav("./data/Child_CBCL_GR1093_20251020.sav") %>%
  select(., c("IDC", 
              "Attention_Problems_TScore_14",
              "Internalizing_Problems_TScore_14", 
              "Externalizing_Problems_TScore_14",
              "Total_Problems_TScore_14",
              "AGECHILD_GR1093"))
# data Isabel
load("./data/df_for_tim_2025-07-15.RData")
df <- df %>% select(.,
                    c("IDC", "IDM",
                      #"covariate_gestationalage", # already in miRNAs_covariates
                      #"covariate_birthweigth", # birthweight # already in miRNAs_covariates
                      "physical_cdi_finemotor_6months", "physical_cdi_grossmotor_6months", "age_cdi_6months", # motor development
                      "physical_cdi_finemotor_12months", "physical_cdi_grossmotor_12months", "age_cdi_12months", 
                      "physical_cdi_finemotor_18months", "physical_cdi_grossmotor_18months", "age_cdi_18months",
                      "physical_cdi_finemotor_24months", "physical_cdi_grossmotor_24months", "age_cdi_24months",
                      #"physical_adiposity_peak_PWV", "physical_adiposity_peak_BMI", "physical_adiposity_peak_AGE",
                      #"physical_adiposity_rebound_BMI", "physical_adiposity_rebound_AGE",
                      #"adaptive_cdi_selfhelp_12months", 
                      "language_mcdi_expressive_24months", "language_mcdi_comprehensive_24months", "age_mcdi_24months", # adaptive development
                      "language_lds_phrasedevelopment_30months", "language_lds_vocabularydevelopment_30months", "age_lds_parca_30months",
                      "language_mcdi_expressive_36months", "language_mcdi_comprehensive_36months", "age_mcdi_36months",
                      "cognition_parca_nonverbalcognition_30months", # cognitive development
                      "cognition_brief_executivefunction_4yrs", "age_brief_4yrs",
                      "cognition_son_IQ_6yrs", "age_son_6yrs",
                      "academicachievement_12", "age_academicachievement_12", "reportcito",
                      "wisc_IQ_14yrs", "wisc_age_14yrs",
                      "brief_executivefunctioning_total_14yrs", "brief_executivefunctioning_age_14yrs",
                      #"socioemotional_cdi_socialskills_12months", # behavioural development 
                      #"socioemotional_cbcl_internalizing_18months", "socioemotional_cbcl_externalizing_18months", # in other dataset
                      #"socioemotional_cbcl_internalizing_36months", "socioemotional_cbcl_externalizing_36months", # in other dataset
                      #"socioemotional_cbcl_internalizing_6yrs", "socioemotional_cbcl_externalizing_6yrs", # in other dataset
                      #"socioemotional_cbcl_internalizing_10yrs", "socioemotional_cbcl_externalizing_10yrs", "age_cbcl_10yrs", # in other dataset
                      #"socioemotional_cbcl_internalizing_14yrs", "socioemotional_cbcl_externalizing_14yrs", "age_cbcl_14yrs", # in other dataset
                      "covariate_country_of_origin", # for imputation
                      "covariate_education", "covariate_maternal_bmi", "covariate_smoking", # maternal variables
                      "Sample_Plate_450k", "Sample_Plate_epic", # for imputation
                      "Bcell_450K", "Bcell_epic", # Retrace on which array the clocks were constructed, removing after because also in miRNAs_covariates
                      "BohlinJ2016_methylclock_450Kbirth", "BohlinJ2016_methylclock_EPICbirth",
                      "KnightA2016_EPIC_methylclock_450Kbirth", "KnightA2016_EPIC_methylclock_EPICbirth",
                      "HaftornK2021_EPIC_methylclock_450Kbirth", "HaftornK2021_EPIC_methylclock_EPICbirth"))
# AGE_M_V2 age mother at intake
data_mother_age <- read_sav("./data/CHILD-ALLGENERALDATA_10022025.sav") %>% 
  filter(.,  IDM %in% df$IDM) %>%
  select(., c("IDM", "AGE_M_v2"))
# ==================================================================================================
# Data QC
# ==================================================================================================
# Set IDC, IDM variables as character, GA estimation method, miRNA&methylation sample plates and reportcito as factors, gender as 0-1 var and factos
miRNAs_logCPM$IDC <- miRNAs_logCPM$IDC %>% as.character()
miRNAs_covariates$IDC <- miRNAs_covariates$IDC %>% as.character()
miRNAs_covariates$GENDER <- as.factor(as.numeric(miRNAs_covariates$GENDER) - 1)
miRNAs_covariates$Plaat <- miRNAs_covariates$Plaat %>% as.factor()
Touwen$IDC <- Touwen$IDC %>% as.character()
Touwen$IDM <- Touwen$IDM %>% as.character()
GA_estimate_method$IDC <- GA_estimate_method$IDC %>% as.character()
GA_estimate_method$IDM <- GA_estimate_method$IDM %>% as.character()
GA_estimate_method$DATERING <- ifelse(GA_estimate_method$DATERING == 9, NA, GA_estimate_method$DATERING) # set GA estimation method = 9 as NAs
GA_estimate_method$DATERING <- GA_estimate_method$DATERING %>% factor()
bmi_0_4$IDC <- bmi_0_4$IDC %>% as.character()
bmi_6$IDC <- bmi_6$IDC %>% as.character()
bmi_10$IDC <- bmi_10$IDC %>% as.character()
bmi_14$IDC <- bmi_14$IDC %>% as.character()
bmi_17$IDC <- bmi_17$IDC %>% as.character()
CBCL_18mths$IDC <- CBCL_18mths$IDC %>% as.character()
CBCL_3$IDC <- CBCL_3$IDC %>% as.character()
CBCL_6$IDC <- CBCL_6$IDC %>% as.character()
CBCL_10$IDC <- CBCL_10$IDC %>% as.character()
CBCL_14$IDC <- CBCL_14$IDC %>% as.character()
df$IDC <- df$IDC %>% as.character()
df$IDM <- df$IDM %>% as.character()
df$Sample_Plate_450k <- factor(df$Sample_Plate_450k)
df$Sample_Plate_epic <- factor(df$Sample_Plate_epic)
df$reportcito <- factor(df$reportcito)
df$covariate_education <- df$covariate_education %>% factor()
df$covariate_smoking <- df$covariate_smoking %>% factor()
data_mother_age$IDM <- data_mother_age$IDM %>% as.character()

# array stuff
array_is_450k <- c()
array_is_epic <- c()
for (i in 1:nrow(df)) {
  if (!is.na(df[i, "Bcell_450K"])) {
    array_is_450k <- append(array_is_450k, df[i, "IDC"])
  } else if (!is.na(df[i, "Bcell_epic"])) {
    array_is_epic <- append(array_is_epic, df[i, "IDC"])
  } 
}
array_is_450k %in% array_is_epic # should all be false

miRNAs_covariates$array <- NA
for (i in 1:nrow(miRNAs_covariates)) {
  if (miRNAs_covariates[i, "IDC"] %in% array_is_450k) {
    miRNAs_covariates[i, "array"] <- "450k"
  } else if (miRNAs_covariates[i, "IDC"] %in% array_is_epic) {
    miRNAs_covariates[i, "array"] <- "epic"
  } else {
    miRNAs_covariates[i, "array"] <- NA
  }
}
miRNAs_covariates$array <- factor(miRNAs_covariates$array)

# array stuff for df DNAmClocks
df$Bohlin_complete <- ifelse(!is.na(df$BohlinJ2016_methylclock_450Kbirth), 
                                      df$BohlinJ2016_methylclock_450Kbirth, 
                                      df$BohlinJ2016_methylclock_EPICbirth)
df$Haftorn_complete <- ifelse(!is.na(df$HaftornK2021_EPIC_methylclock_450Kbirth), 
                                       df$HaftornK2021_EPIC_methylclock_450Kbirth, 
                                       df$HaftornK2021_EPIC_methylclock_EPICbirth)
df$Knight_complete <- ifelse(!is.na(df$KnightA2016_EPIC_methylclock_450Kbirth), 
                                      df$KnightA2016_EPIC_methylclock_450Kbirth, 
                                      df$KnightA2016_EPIC_methylclock_EPICbirth)
array_is_450k <- c()
array_is_epic <- c()
for (i in 1:nrow(df)) {
  if (!is.na(df[i, "BohlinJ2016_methylclock_450Kbirth"])) {
    array_is_450k <- append(array_is_450k, df[i, "IDC"])
  } else if (!is.na(df[i, "BohlinJ2016_methylclock_EPICbirth"])) {
    array_is_epic <- append(array_is_epic, df[i, "IDC"])
  } 
}

df$array <- NA
for (i in 1:nrow(df)) {
  if (df[i, "IDC"] %in% array_is_450k) {
    df[i, "array"] <- "450k"
  } else if (df[i, "IDC"] %in% array_is_epic) {
    df[i, "array"] <- "epic"
  } else {
    df[i, "array"] <- NA
  }
}

df$array <- factor(df$array)
# checked if array matches up between miRNAs_covariates and df, can be deleted now
df$array <- NULL

# ==================================================================================================
# Merge data
# ==================================================================================================
data <- miRNAs_covariates %>% 
  left_join(., GA_estimate_method,
            by = "IDC")
data <- data[, c(1, 16, 17, 14, 2:4, 6, 5, 15, 7:13)] #%>%
data <- data %>% left_join(., Touwen,
            by = c("IDC", "IDM")) %>%
  left_join(., bmi_0_4, 
            by = "IDC") %>%
  left_join(., bmi_6,
            by = "IDC") %>%
  left_join(., bmi_10,
            by = "IDC") %>%
  left_join(., bmi_14,
            by = "IDC") %>%
  left_join(., bmi_17,
            by = "IDC") %>%
  left_join(., CBCL_18mths,
            by = "IDC") %>%
  left_join(., CBCL_3,
            by = "IDC")%>%
    left_join(., CBCL_6,
              by = "IDC")%>%
    left_join(., CBCL_10,
              by = "IDC")%>%
    left_join(., CBCL_14,
              by = "IDC") %>%
  left_join(., df,
            by = c("IDC", "IDM")) %>%
  left_join(., data_mother_age,
            by = "IDM")
# Variables that can be dropped
data$Bcell_450K <- NULL                             
data$Bcell_epic <- NULL
data$BohlinJ2016_methylclock_450Kbirth <- NULL  
data$BohlinJ2016_methylclock_EPICbirth <- NULL  
data$KnightA2016_EPIC_methylclock_450Kbirth <- NULL  
data$KnightA2016_EPIC_methylclock_EPICbirth <- NULL  
data$HaftornK2021_EPIC_methylclock_450Kbirth <- NULL  
data$HaftornK2021_EPIC_methylclock_EPICbirth <- NULL  

# number and proportion of complete cases in data
cbind(
  "#" = table(ifelse(complete.cases(miRNAs_covariates), "complete", "incomplete")),
  "%" = round(100 * table(!complete.cases(miRNAs_covariates)) / nrow(miRNAs_covariates), 2)
  )

# fix colnames
names <- matrix(NA, nrow = 101, ncol = 2) %>% as.data.frame()
names$V1 <- colnames(data)

colnames(data) <- c("IDC", "IDM", "DATERING", 
                    "GESTBIR", "GENDER", "WEIGHT", 
                    "Haemolysis", "Plaat", "Concentration", # miRNA vars, incl plate
                    "array", "Bcell", "CD4T", # DNAm array & cell proportions
                    "CD8T", "Gran", "Mono", 
                    "NK", "nRBC", 
                    "Touwen_3_months_motor_total", "Touwen_3_months_tone_total", # Touwen
                    "Touwen_3_months_tone_hypotone", "Touwen_3_months_tone_hypertone", "age_touwen_3_months", 
                    "BMI_18_months", "age_BMI_18_months", # BMI
                    "BMI_3_years", "age_BMI_3_years", 
                    "BMI_6_years", "age_BMI_6_years", 
                    "BMI_10_years", "age_BMI_10_years", 
                    "BMI_14_years", "age_BMI_13_years", 
                    "BMI_17_years", "age_BMI_17_years",
                    "CBCL_attention_18_months", "CBCL_internalizing_problems_18_months", # CBCL @ 18 months
                    "CBCL_externalizing_problems_18_months",  "CBCL_total_problems_18_months", 
                    "CBCL_attention_3_years", "CBCL_internalizing_problems_3_years", # CBCL @ 3 years
                    "CBCL_externalizing_problems_3_years",  "CBCL_total_problems_3_years",  "age_CBCL_3_years",
                    "CBCL_attention_6_years", "CBCL_internalizing_problems_6_years", # CBCL @ 6 years
                    "CBCL_externalizing_problems_6_years",  "CBCL_total_problems_6_years",  "age_CBCL_6_years",
                    "CBCL_attention_10_years", "CBCL_internalizing_problems_10_years", # CBCL @ 10 years
                    "CBCL_externalizing_problems_10_years",  "CBCL_total_problems_10_years",  "age_CBCL_10_years",
                    "CBCL_attention_14_years", "CBCL_internalizing_problems_14_years", # CBCL @ 14 years
                    "CBCL_externalizing_problems_14_years",  "CBCL_total_problems_14_years",  "age_CBCL_14_years",
                    "CDI_finemotor_6_months", "CDI_grossmotor_6_months", "age_CDI_6_months", # CDI
                    "CDI_finemotor_12_months", "CDI_grossmotor_12_months","age_CDI_12_months", 
                    "CDI_finemotor_18_months", "CDI_grossmotor_18_months", "age_CDI_18_months", 
                    "CDI_finemotor_24_months", "CDI_grossmotor_24_months", "age_CDI_24_months", 
                    "MCDI_expressive_24_months", "MCDI_comprehensive_24_months",  "age_MCDI_24_months", # language
                    "LDS_phrasedevelopment_30_months", "LDS_vocabularydevelopment_30_months", "age_LDS_PARCA_30_months", 
                    "MCDI_expressive_36_months", "MCDI_comprehensive_36_months", "age_MCDI_36_months", 
                    "PARCA_nonverbal_cognition_30_months", 
                    "BRIEF_executive_function_4_years", "age_BRIEF_4_years", # cognition
                    "son_IQ_6_years", "age_son_6_years", 
                    "academic_achievement_12", "age_academic_achievement_12", "reportcito", 
                    "wisc_IQ_14_years", "wisc_age_14_years", 
                    "BRIEF_executive_functioning_total_14_years", "BRIEF_executive_functioning_age_14_years", 
                    "country_of_origin", 
                    "covariate_education", "covariate_maternal_bmi", "covariate_smoking", # maternal variables
                    "Sample_Plate_450k", "Sample_Plate_epic", # DNAm plates
                    "Bohlin_complete", "Haftorn_complete", "Knight_complete", # DNAmClocks
                    "maternal_age") # maternal variables
names$V2 <- colnames(data)

descriptives_quick <- describe(data)
# BRIEF executive functioning at 4 needs to be rescored
data$BRIEF_executive_function_4_years <- data$BRIEF_executive_function_4_years * -1

# data to be used for imputation
impute_me <- data %>%
  zap_labels() %>%
  zap_label()

# Check if any variable has only one unique value
sapply(impute_me, function(x) length(unique(x)))

# Count NA values in each column
na_counts_base <- lapply(impute_me, function(x) sum(is.na(x)))
print(na_counts_base[na_counts_base > 0])

# Sort by missingness
order_original <- impute_me$IDC
impute_me$proportion_missing <- apply(impute_me, 1, function(x) sum(is.na(x))/length(x))
impute_me <- impute_me[order(impute_me$proportion_missing), ]
impute_me$proportion_missing <- NULL
order_new <- impute_me$IDC
# ==================================================================================================
# Save data
# ==================================================================================================
save(data, impute_me,
     names, order_original, order_new,
     miRNAs_logCPM,
     miRNAs_covariates, miRNAs_covariates_NAcells,
     missing_cell_types,
     file = paste0("./data/data_pre_imputation_", date, ".Rdata"))

# ==================================================================================================
# Repeat merging data for full cohort for sensitivity check Step 3
# ==================================================================================================
data_full <- miRNAs_covariates %>% 
  full_join(., GA_estimate_method,
            by = "IDC")
data_full <- data_full[, c(1, 16, 17, 14, 2:4, 6, 5, 15, 7:13)] #%>%
data_full <- data_full %>% left_join(., Touwen,
                           by = c("IDC", "IDM")) %>%
  left_join(., bmi_0_4, 
            by = "IDC") %>%
  left_join(., bmi_6,
            by = "IDC") %>%
  left_join(., bmi_10,
            by = "IDC") %>%
  left_join(., bmi_14,
            by = "IDC") %>%
  left_join(., bmi_17,
            by = "IDC") %>%
  left_join(., CBCL_18mths,
            by = "IDC") %>%
  left_join(., CBCL_3,
            by = "IDC")%>%
  left_join(., CBCL_6,
            by = "IDC")%>%
  left_join(., CBCL_10,
            by = "IDC")%>%
  left_join(., CBCL_14,
            by = "IDC") %>%
  left_join(., df,
            by = c("IDC", "IDM")) 

# Variables that can be dropped
data_full$Bcell_450K <- NULL                             
data_full$Bcell_epic <- NULL
data_full$BohlinJ2016_methylclock_450Kbirth <- NULL  
data_full$BohlinJ2016_methylclock_EPICbirth <- NULL  
data_full$KnightA2016_EPIC_methylclock_450Kbirth <- NULL  
data_full$KnightA2016_EPIC_methylclock_EPICbirth <- NULL  
data_full$HaftornK2021_EPIC_methylclock_450Kbirth <- NULL  
data_full$HaftornK2021_EPIC_methylclock_EPICbirth <- NULL  

# fix colnames
names_full <- matrix(NA, nrow = 100, ncol = 2) %>% as.data.frame()
names_full$V1 <- colnames(data_full)

colnames(data_full) <- c("IDC", "IDM", "DATERING", 
                    "GESTBIR", "GENDER", "WEIGHT", 
                    "Haemolysis", "Plaat", "Concentration", # miRNA vars, incl plate
                    "array", "Bcell", "CD4T", # DNAm array & cell proportions
                    "CD8T", "Gran", "Mono", 
                    "NK", "nRBC", 
                    "Touwen_3_months_motor_total", "Touwen_3_months_tone_total", # Touwen
                    "Touwen_3_months_tone_hypotone", "Touwen_3_months_tone_hypertone", "age_touwen_3_months", 
                    "BMI_18_months", "age_BMI_18_months", # BMI
                    "BMI_3_years", "age_BMI_3_years", 
                    "BMI_6_years", "age_BMI_6_years", 
                    "BMI_10_years", "age_BMI_10_years", 
                    "BMI_14_years", "age_BMI_13_years", 
                    "BMI_17_years", "age_BMI_17_years",
                    "CBCL_attention_18_months", "CBCL_internalizing_problems_18_months", # CBCL @ 18 months
                    "CBCL_externalizing_problems_18_months",  "CBCL_total_problems_18_months", 
                    "CBCL_attention_3_years", "CBCL_internalizing_problems_3_years", # CBCL @ 3 years
                    "CBCL_externalizing_problems_3_years",  "CBCL_total_problems_3_years",  "age_CBCL_3_years",
                    "CBCL_attention_6_years", "CBCL_internalizing_problems_6_years", # CBCL @ 6 years
                    "CBCL_externalizing_problems_6_years",  "CBCL_total_problems_6_years",  "age_CBCL_6_years",
                    "CBCL_attention_10_years", "CBCL_internalizing_problems_10_years", # CBCL @ 10 years
                    "CBCL_externalizing_problems_10_years",  "CBCL_total_problems_10_years",  "age_CBCL_10_years",
                    "CBCL_attention_14_years", "CBCL_internalizing_problems_14_years", # CBCL @ 14 years
                    "CBCL_externalizing_problems_14_years",  "CBCL_total_problems_14_years",  "age_CBCL_14_years",
                    "CDI_finemotor_6_months", "CDI_grossmotor_6_months", "age_CDI_6_months", # CDI
                    "CDI_finemotor_12_months", "CDI_grossmotor_12_months","age_CDI_12_months", 
                    "CDI_finemotor_18_months", "CDI_grossmotor_18_months", "age_CDI_18_months", 
                    "CDI_finemotor_24_months", "CDI_grossmotor_24_months", "age_CDI_24_months", 
                    "MCDI_expressive_24_months", "MCDI_comprehensive_24_months",  "age_MCDI_24_months", # language
                    "LDS_phrasedevelopment_30_months", "LDS_vocabularydevelopment_30_months", "age_LDS_PARCA_30_months", 
                    "MCDI_expressive_36_months", "MCDI_comprehensive_36_months", "age_MCDI_36_months", 
                    "PARCA_nonverbal_cognition_30_months", 
                    "BRIEF_executive_function_4_years", "age_BRIEF_4_years", # cognition
                    "son_IQ_6_years", "age_son_6_years", 
                    "academic_achievement_12", "age_academic_achievement_12", "reportcito", 
                    "wisc_IQ_14_years", "wisc_age_14_years", 
                    "BRIEF_executive_functioning_total_14_years", "BRIEF_executive_functioning_age_14_years", 
                    "country_of_origin", 
                    "covariate_education", "covariate_maternal_bmi", "covariate_smoking", # maternal variables
                    "Sample_Plate_450k", "Sample_Plate_epic", # DNAm plates
                    "Bohlin_complete", "Haftorn_complete", "Knight_complete") # DNAmClocks
names_full$V2 <- colnames(data_full)

descriptives_quick_full <- describe(data_full)
# BRIEF executive functioning at 4 needs to be rescored
data_full$BRIEF_executive_function_4_years <- data_full$BRIEF_executive_function_4_years * -1

# ==================================================================================================
# Save data
# ==================================================================================================
save(data_full,
     names_full,
     file = paste0("./data/data_full_sensitivity_check_step3_", date, ".Rdata"))
