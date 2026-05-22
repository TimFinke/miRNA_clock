# ==================================================================================================
# Dependencies & Functions
# ==================================================================================================
source("./Functions.R")

# ==================================================================================================
# Load data
# ==================================================================================================
load("./data/data_pre_imputation_23_11_25.Rdata")
# imputed data
load("./data/parallel_imputed_data_23_11_25_RF.Rdata")
# complete cases post-QC step 1
load("./data/data_step1_post_QC_24_11_25.Rdata")
# results complete cases data
load("./results/step1/step1_results_CC_24_11_25.Rdata")
# results imputed data
load("./results/step1/step1_results_imp_24_11_25.Rdata")

# ==================================================================================================
# Descriptives
# ==================================================================================================
descriptives_basic <- c("GESTBIR", "WEIGHT",
                        "maternal_age", "covariate_maternal_bmi", 
                        "Haemolysis", "Concentration",
                        "Bcell", "CD4T", "CD8T", "Gran", "Mono", "NK", "nRBC")

descriptives <- describe(data_imputed_par$data)[descriptives_basic, c(2, 3, 5, 4, 8, 9)]
descriptives <- descriptives %>% round(., 3)
descriptives[c(1), c(2, 3)] <- descriptives[c(1), c(2, 3)] %>% round(., 1)
descriptives[c(2, 6), ] <- descriptives[c(2, 6), ] %>% round(., 0)
descriptives[c(3, 4), c(2:6)] <- descriptives[c(3, 4), c(2:6)] %>% round(., 1)

descriptives <- rbind(
  c(paste0(data_imputed_par$data %>% filter(., GENDER == 1) %>% nrow(.), " (", round(data_imputed_par$data %>% filter(., GENDER == 1) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  #c(paste0(data_imputed_par$data %>% filter(., GENDER == 0) %>% nrow(.), " (", round(data_imputed_par$data %>% filter(., GENDER == 0) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100), "%)"),
  #  rep("", 8)),
  descriptives[c(1:4), ],
  c(rep("", 9)),
  c(paste0(data_imputed_par$data %>% filter(., covariate_education == 3) %>% nrow(.), 
           " (", 
           round(data_imputed_par$data %>% filter(., covariate_education == 3) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(paste0(data_imputed_par$data %>% filter(., covariate_education == 2) %>% nrow(.), 
           " (", 
           round(data_imputed_par$data %>% filter(., covariate_education == 2) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(paste0(data_imputed_par$data %>% filter(., covariate_education == 1) %>% nrow(.), 
           " (", 
           round(data_imputed_par$data %>% filter(., covariate_education == 1) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(rep("", 9)),
  c(paste0(data_imputed_par$data %>% filter(., covariate_smoking == 1) %>% nrow(.), 
           " (", 
           round(data_imputed_par$data %>% filter(., covariate_smoking == 1) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(paste0(data_imputed_par$data %>% filter(., covariate_smoking == 2) %>% nrow(.), 
           " (", 
           round(data_imputed_par$data %>% filter(., covariate_smoking == 2) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(paste0(data_imputed_par$data %>% filter(., covariate_smoking == 3) %>% nrow(.), 
           " (", 
           round(data_imputed_par$data %>% filter(., covariate_smoking == 3) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1),
           "%)"),
    rep("", 8)),
  c(rep("", 9)),
  c(paste0(data_imputed_par$data %>% filter(., Haemolysis == 0) %>% nrow(.), " (", round(data_imputed_par$data %>% filter(., Haemolysis == 0) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  c(paste0(data_imputed_par$data %>% filter(., Haemolysis == 1) %>% nrow(.), " (", round(data_imputed_par$data %>% filter(., Haemolysis == 1) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  c(paste0(data_imputed_par$data %>% filter(., Haemolysis == 2) %>% nrow(.), " (", round(data_imputed_par$data %>% filter(., Haemolysis == 2) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1), "%)"),
    rep("", 8)),
  c(paste0(data_imputed_par$data %>% filter(., Haemolysis == 3) %>% nrow(.), " (", round(data_imputed_par$data %>% filter(., Haemolysis == 3) %>% nrow(.) / data_imputed_par$data %>% nrow(.) * 100, 1), "%)"),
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
descriptives %>%
  flextable::flextable()
## Saving descriptives
save(descriptives,
     file =  paste0("./results/step1/descriptives_", date,".Rdata"))

# ==================================================================================================
# Results
# ==================================================================================================
# Save results complete cases
# For all miRNAs
step1_results <- glm_miRNAs[, c(1, 3:7)] %>% 
  arrange(., FDR)
step1_results$miRNA <- gsub(".", "-", step1_results$miRNA, fixed = TRUE)
# For the 129 FDR significant miRNAs
step1_results_FDR <- glm_miRNAs_FDRsig[, c(1, 3:7)] %>% 
  arrange(., FDR)
step1_results_FDR$miRNA <- gsub(".", "-", step1_results_FDR$miRNA, fixed = TRUE)

write.xlsx(step1_results, file.path(paste0("./results/step1/step1_results_CC_", date,".xlsx")), 
           colNames = TRUE, rowNames = FALSE,
           overwrite = FALSE)
write.xlsx(step1_results_FDR, file.path(paste0("./results/step1/step1_results_CC_FDR_", date,".xlsx")), 
           colNames = TRUE, rowNames = FALSE,
           overwrite = FALSE)
# For all miRNAs
step1_results_imp <- glm_imp_miRNAs[, c(1, 3:7)] %>% arrange(., FDR)
step1_results_imp$miRNA <- gsub(".", "-", step1_results_imp$miRNA, fixed = TRUE)
# For the 123 FDR significant miRNAs
step1_results_imp_FDR <- glm_imp_miRNAs_FDRsig[, c(1, 3:7)] %>% arrange(., FDR)
step1_results_imp_FDR$miRNA <- gsub(".", "-", step1_results_imp_FDR$miRNA, fixed = TRUE)

write.xlsx(step1_results_imp, file.path(paste0("./results/step1/step1_results_imp_", date,".xlsx")), 
           colNames = TRUE, rowNames = FALSE,
           overwrite = FALSE)
write.xlsx(step1_results_imp_FDR, file.path(paste0("./results/step1/step1_results_imp_FDR_", date,".xlsx")), 
           colNames = TRUE, rowNames = FALSE,
           overwrite = FALSE)



#load("./results/step1/cc_and_imp_10imps10its.Rdata")
#load("./results/step1/cc_and_imp.Rdata")

#load("./results/step1/cc_and_imp100imps60its.Rdata")
#load("./results/step1/cc_and_imp100imps60its_07_08_25.Rdata")

### Checking results complete cases vs imputed
# Top miRNAs in imp data that were also in cc data
glm_imp_miRNAs_FDRsig[order(glm_imp_miRNAs_FDRsig$FDR),]$miRNA %in% glm_miRNAs_FDRsig$miRNA
glm_imp_miRNAs_FDRsig[order(glm_imp_miRNAs_FDRsig$FDR),]$miRNA
# Fromm top 15: last 3 not in prior top 15
glm_imp_miRNAs_FDRsig[order(glm_imp_miRNAs_FDRsig$FDR),]$miRNA[1:10] %in% glm_miRNAs_FDRsig[order(glm_miRNAs_FDRsig$FDR),]$miRNA[1:10]
glm_imp_miRNAs_FDRsig[order(glm_imp_miRNAs_FDRsig$FDR),]$miRNA[1:15]
glm_miRNAs_FDRsig[order(glm_miRNAs_FDRsig$FDR),]$miRNA[1:15]
# Top miRNAs in cc data that were NOT in imp data
glm_miRNAs_FDRsig[order(glm_miRNAs_FDRsig$FDR),]$miRNA %!in% glm_imp_miRNAs_FDRsig$miRNA

glm_miRNAs_FDRsig$miRNA
compare <- full_join(glm_miRNAs_FDRsig, glm_imp_miRNAs_FDRsig, 
                     by = "miRNA",
                     suffix = c(".cc", ".imp"))

compare$Variable.cc <- NULL
compare$Variable.imp <- NULL

plot(compare$Coefficients.cc, compare$Coefficients.imp)
cor(compare$Coefficients.cc, compare$Coefficients.imp, use = "complete.obs")

plot(compare$P_values.cc, compare$P_values.imp)
cor(compare$P_values.cc, compare$P_values.imp, use = "complete.obs")

plot(compare$FDR.cc, compare$FDR.imp)
cor(compare$FDR.cc, compare$FDR.imp, use = "complete.obs")

plot(compare$Z_score.cc, compare$Z_score.imp)
cor(compare$Z_score.cc, compare$Z_score.imp, use = "complete.obs")

### same but all miRNAs
compare_all <- full_join(glm_miRNAs, glm_imp_miRNAs, 
                         by = "miRNA",
                         suffix = c(".cc", ".imp"))

compare_all$Variable.cc <- NULL
compare_all$Variable.imp <- NULL

plot(compare_all$Coefficients.cc, compare_all$Coefficients.imp)
cor(compare_all$Coefficients.cc, compare_all$Coefficients.imp, use = "complete.obs")

plot(compare_all$Z_score.cc, compare_all$Z_score.imp)
cor(compare_all$Z_score.cc, compare_all$Z_score.imp, use = "complete.obs")

### same but miRNAs in both models
compare_both <- inner_join(glm_miRNAs_FDRsig, glm_imp_miRNAs_FDRsig, 
                           by = "miRNA",
                           suffix = c(".cc", ".imp"))

compare_both$Variable.cc <- NULL
compare_both$Variable.imp <- NULL

plot(compare_both$Coefficients.cc, compare_both$Coefficients.imp)
cor(compare_both$Coefficients.cc, compare_both$Coefficients.imp, use = "complete.obs")

plot(compare_both$Z_score.cc, compare_both$Z_score.imp)
cor(compare_both$Z_score.cc, compare_both$Z_score.imp, use = "complete.obs")
# Check on miRNA FDR sig in either datasets
compare_FDRs <- compare_all %>% 
  filter(., miRNA %in% compare$miRNA)

plot(compare_FDRs$Coefficients.cc, compare_FDRs$Coefficients.imp)
cor(compare_FDRs$Coefficients.cc, compare_FDRs$Coefficients.imp, use = "complete.obs")

plot(compare_FDRs$Z_score.cc, compare_FDRs$Z_score.imp)
cor(compare_FDRs$Z_score.cc, compare_FDRs$Z_score.imp, use = "complete.obs")

# ==================================================================================================
# Figures
# ==================================================================================================
# Fix miR-name notation for figures
glm_imp_miRNAs$miRNA <- gsub(".", "-", glm_imp_miRNAs$miRNA, fixed = TRUE)

### Volcano plot regression
png(paste0("./results/step1/plots/volcanoplot_imp_", date, ".png"), width = 15, height = 8, units = "in", res = 800)
plot_volcano(glm_imp_miRNAs, "miRNA", top_n_labels = 10, plot_title = "Gestational Age at Birth")
dev.off()

### Plotting top microRNAs
# QQ plot top miRNA & Gestational Age
qqplot(miRNAs_logCPM$miR.150.5p, miRNAs_covariates$GESTBIR)
# Set 0-1 to Male-Female for legend
miRNAs_covariates <- miRNAs_covariates %>%
  mutate(Gender = case_when(
    GENDER == 0 ~ "Male",
    GENDER == 1 ~ "Female"
  )) %>%
  mutate(Gender = factor(Gender, levels = c("Male", "Female")))
# top positive miRNA = miR.150.5p, top negative miRNA = miR.373.3p
png(paste0("./results/step1/plots/topmiRNA.miR.150.5p_", date, ".png"), width = 10, height = 5, units = "in", res = 800)
miRNAs_logCPM %>%
  ggplot(., mapping = aes(x = miR.150.5p, y = miRNAs_covariates$GESTBIR, colour = miRNAs_covariates$Gender)) +
  geom_point(alpha = 0.4) +  
  geom_smooth(method = "lm", se = FALSE, alpha = 0.6) +
   theme_minimal() +
  scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
  labs(title = "MiR-150-5p Expression vs. Gestational Age",
       x = "miRNA Expression",
       y = "Gestational Age") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5,
                              size = 22),
    axis.title = element_text(size = 15),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 12),
    text = element_text(family = "Times New Roman")
  )
dev.off()

# Top negative miRNA miR-373-3p
png(paste0("./results/step1/plots/topmiRNA.miR.373.3p_", date, ".png"), width = 10, height = 5, units = "in", res = 800)
miRNAs_logCPM %>%
  ggplot(., mapping = aes(x = miR.373.3p, y = miRNAs_covariates$GESTBIR, colour = miRNAs_covariates$Gender)) +
  geom_point(alpha = 0.4) +  
  geom_smooth(method = "lm", se = FALSE, alpha = 0.6) +
  theme_minimal() +
  scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
  labs(title = "MiR-373-3p Expression vs. Gestational Age",
       x = "miRNA Expression",
       y = "Gestational Age") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5,
                              size = 22),
    axis.title = element_text(size = 15),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 12),
    text = element_text(family = "Times New Roman")
  )
dev.off()

# Top validated miRNA let-7d-5p
png(paste0("./results/step1/plots/topmiRNA.let.7d.5p_", date, ".png"), width = 10, height = 5, units = "in", res = 800)
miRNAs_logCPM %>%
  ggplot(., mapping = aes(x = let.7d.5p, y = miRNAs_covariates$GESTBIR, colour = miRNAs_covariates$Gender)) +
  geom_point(alpha = 0.4) +  
  geom_smooth(method = "lm", se = FALSE, alpha = 0.6) +
  theme_minimal() +
  scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
  labs(title = "Let-7d-5p Expression vs. Gestational Age",
       x = "miRNA Expression",
       y = "Gestational Age") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5,
                              size = 22),
    axis.title = element_text(size = 15),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 12),
    text = element_text(family = "Times New Roman")
  )
dev.off()

# combination of all three plots
png(paste0("./results/step1/plots/topmiRNA.combo_", date, ".png"), width = 10, height = 15 , units = "in", res = 800)
cowplot::plot_grid(
  miRNAs_logCPM %>%
    ggplot(., mapping = aes(x = let.7d.5p, y = miRNAs_covariates$GESTBIR, colour = miRNAs_covariates$Gender)) +
    geom_point(alpha = 0.2) +  
    geom_smooth(method = "lm", se = FALSE, alpha = 0.7) +
    theme_minimal() +
    scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
    scale_y_continuous(breaks = seq(28, 44, 
                                    by = 4),
                       limits = c(28, 44)) +
    labs(title = "Let-7d-5p Expression vs. Gestational Age",
         subtitle = "Generation R",
         x = "miRNA Expression",
         y = "Gestational Age") +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5,
                                size = 22),
      plot.subtitle = element_text(hjust = 0.5,
                                   size = 15),
      axis.title = element_text(size = 15),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 12),
      text = element_text(family = "Times New Roman")
    ),
  miRNAs_logCPM %>%
    ggplot(., mapping = aes(x = miR.150.5p, y = miRNAs_covariates$GESTBIR, colour = miRNAs_covariates$Gender)) +
    geom_point(alpha = 0.2) +  
    geom_smooth(method = "lm", se = FALSE, alpha = 0.7) +
    theme_minimal() +
    scale_y_continuous(breaks = seq(28, 44, 
                                    by = 4),
                       limits = c(28, 44)) +
    scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
    labs(title = "MiR-150-5p Expression vs. Gestational Age",
         subtitle = "Generation R",
         x = "miRNA Expression",
         y = "Gestational Age") +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5,
                                size = 22),
      plot.subtitle = element_text(hjust = 0.5,
                                   size = 15),
      axis.title = element_text(size = 15),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 12),
      text = element_text(family = "Times New Roman")
    ),
  miRNAs_logCPM %>%
    ggplot(., mapping = aes(x = miR.373.3p, y = miRNAs_covariates$GESTBIR, colour = miRNAs_covariates$Gender)) +
    geom_point(alpha = 0.2) +  
    geom_smooth(method = "lm", se = FALSE, alpha = 0.7) +
    theme_minimal() +
    scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
    scale_y_continuous(breaks = seq(28, 44, 
                                    by = 4),
                       limits = c(28, 44)) +
    labs(title = "MiR-373-3p Expression vs. Gestational Age",
         subtitle = "Generation R",
         x = "miRNA Expression",
         y = "Gestational Age") +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5,
                                size = 22),
      plot.subtitle = element_text(hjust = 0.5,
                                   size = 15),
      axis.title = element_text(size = 15),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 12),
      text = element_text(family = "Times New Roman")
    ), 
  ncol = 1, nrow = 3,
  labels = c("A", "C", "E"))
dev.off()

# Append Gen3G plots
system(paste0("convert +append ./results/step1/plots/topmiRNA.combo_20_03_26.png ./results/Gen3G/topmiRNA.combo_20_03_26.png ./results/step1/plots/topmiRNA.combo.both_cohorts_", date, ".png"))
