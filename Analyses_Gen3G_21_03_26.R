# ==================================================================================================
# Dependencies & Functions
# ==================================================================================================
source("./Functions.R")

# store package versions
knitr::write_bib(c(.packages(), "bookdown"), paste0("./r-references_Gen3G_", date, ".bib"))
# ==================================================================================================
# Load data
# ==================================================================================================
### datasets required:

# variables for descriptives table; these should be in miRNAs_covariates_Gen3G
# also integrated in descriptives table (see code later) are maternal education and smoking, but not in this set of vars
descriptives_Gen3G <- c(outcome, "WEIGHT", # Gender is assumed to be 0-1 with 0 for males and 1 for females
                        "maternal_age", "covariate_maternal_bmi",
                        "Haemolysis", "Concentration",
                        "Bcell", "CD4T", "CD8T", "Gran", "Mono", "NK", "nRBC")
## miRNA expression values
data_Gen3G = read.xlsx("data/n216/filtered/data_clean/Midas/miRNA_GenR_counts_TMM_logCPM_02_02_2026.xlsx") # n=216 samples
colnames(data_Gen3G) = gsub("hsa-", "", colnames(data_Gen3G))
colnames(data_Gen3G) = gsub("-", ".", colnames(data_Gen3G))

## covariates data
# dataframe with IDC (ID-variable), relevant variables and covariates
miRNAs_covariates = read.csv("data/covariates_all_nodup.overlap.tsv", sep="\t") # n=216 samples

## ordered on ID
miRNAs_covariates = miRNAs_covariates[match(data_Gen3G$Sample.Name, miRNAs_covariates$IDC), ] # were not in the same order

miRNAs_logCPM = data_Gen3G # I did not get this filter, so matrix are identical: data_Gen3G <- miRNAs_logCPM[c(1:649), ]
miRNAs_covariates_Gen3G = miRNAs_covariates # I did not get this filter, so matrix are identical: miRNAs_covariates_Gen3G <- miRNAs_covariates_NAcells[c(1:649), ]

# file contains weights of model A for both lambda.min, lambda.1se, as well as results step 1 in GenR
output_Gen3G <- read.xlsx("./data/output_Gen3G_03_12_25.xlsx")
# ==================================================================================================
# Step 1: GLM Analyses
# ==================================================================================================
## Run GLM main effect model on complete cases
glm <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables)
glm_miRNAs <- glm %>% 
  filter(., Variable == "miRNA")
glm_miRNAs$FDR <- p.adjust(glm_miRNAs$P_values, method = "fdr")
glm_miRNAs_FDRsig <- glm_miRNAs %>% filter(., FDR <= .05)
cat(" * ", nrow(glm_miRNAs_FDRsig), " genes FDR significant (model base)\n")

## Run GLM interaction model on complete cases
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

## Saving data
save(glm,
     glm_miRNAs,
     glm_miRNAs_FDRsig,
     glm_int,
     glm_int_miRNAs,
     glm_int_miRNAs_FDRsig,
     glm_int_term_miRNAs,
     glm_int_term_miRNAs_FDRsig,
     file =  paste0("./results/step1/step1_results_Gen3G_", date,".Rdata"))
# ==================================================================================================
# Step 1: GLM Analyses with additional haemolysis related variables
# ==================================================================================================
# percent of reads mapping to miR-486-5p
variable_additional1 <- "miR486_proportion"
variables_extra1 <- c("GENDER", "Concentration", "Plaat", # Haemolysis standard variable taken out now
                      "Bcell", "CD4T", "Gran", "Mono", "NK", "nRBC", variable_additional1)
## Run GLM main effect model on complete cases
glm_add_haemo1 <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables_extra1)
glm_add_haemo1_miRNAs <- glm_add_haemo1 %>% 
  filter(., Variable == "miRNA")
glm_add_haemo1_miRNAs$FDR <- p.adjust(glm_add_haemo1_miRNAs$P_values, method = "fdr")
glm_add_haemo1_miRNAs_FDRsig <- glm_add_haemo1_miRNAs %>% filter(., FDR <= .05)
cat(" * ", nrow(glm_add_haemo1_miRNAs_FDRsig), " genes FDR significant (model base + miR-486 prop.)\n")

# ratio of miR-451a/ miR-23a-3p
variable_additional2 <- "hemo_ratio"
variables_extra2 <- c("GENDER", "Concentration", "Plaat", # Haemolysis standard variable taken out now
                      "Bcell", "CD4T", "Gran", "Mono", "NK", "nRBC", variable_additional2)
## Run GLM main effect model on complete cases
glm_add_haemo2 <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables_extra2)
glm_add_haemo2_miRNAs <- glm_add_haemo2 %>% 
  filter(., Variable == "miRNA")
glm_add_haemo2_miRNAs$FDR <- p.adjust(glm_add_haemo2_miRNAs$P_values, method = "fdr")
glm_add_haemo2_miRNAs_FDRsig <- glm_add_haemo2_miRNAs %>% filter(., FDR <= .05)
cat(" * ", nrow(glm_add_haemo2_miRNAs_FDRsig)," genes FDR significant (model base + hemolysis ratio)\n")

# percent of reads mapping to miR-486-5p + ratio of miR-451a/ miR-23a-3p
variables_extra3 <- c("GENDER", "Concentration", "Plaat", # Haemolysis standard variable taken out now
                      "Bcell", "CD4T", "Gran", "Mono", "NK", "nRBC", variable_additional1, variable_additional2)
## Run GLM main effect model on complete cases
glm_add_haemo3 <- run_glm(miRNAs_logCPM, outcome, miRNAs_covariates, variables_extra3)
glm_add_haemo3_miRNAs <- glm_add_haemo3 %>% 
  filter(., Variable == "miRNA")
glm_add_haemo3_miRNAs$FDR <- p.adjust(glm_add_haemo3_miRNAs$P_values, method = "fdr")
glm_add_haemo3_miRNAs_FDRsig <- glm_add_haemo3_miRNAs %>% filter(., FDR <= .05)
cat(" * ", nrow(glm_add_haemo3_miRNAs_FDRsig)," genes FDR significant (model base + miR-486 prop. + hemolysis ratio)\n")

## Saving data
save(glm_add_haemo1,
     glm_add_haemo1_miRNAs,
     glm_add_haemo1_miRNAs_FDRsig,
     glm_add_haemo2,
     glm_add_haemo2_miRNAs,
     glm_add_haemo2_miRNAs_FDRsig,
     glm_add_haemo3,
     glm_add_haemo3_miRNAs,
     glm_add_haemo3_miRNAs_FDRsig,
     file =  paste0("./results/step1/step1_results_Gen3G_add_haemo_", date,".Rdata"))
# ==================================================================================================
# Step 1: Descriptives
# ==================================================================================================
### assumed data_imputed_par was similar to covariate file, used miRNAs_covariates_Gen3G instead
### covariate_education not available in Gen3G
### Hemolysis in Gen3G range from 0 to 4, bin together 3 and 4  
descriptives <- describe(miRNAs_covariates_Gen3G)[descriptives_Gen3G, c(2, 3, 5, 4, 8, 9)]
descriptives <- descriptives %>% round(., 3)
descriptives[c(1), c(2, 3)] <- descriptives[c(1), c(2, 3)] %>% round(., 1)
descriptives[c(2, 6), ] <- descriptives[c(2, 6), ] %>% round(., 0)
descriptives[c(3, 4), c(2:6)] <- descriptives[c(3, 4), c(2:6)] %>% round(., 1)

descriptives <- rbind(
  c(paste0(miRNAs_covariates_Gen3G %>% filter(., GENDER == 1) %>% nrow(.), " (", round(miRNAs_covariates_Gen3G %>% filter(., GENDER == 1) %>% nrow(.) / miRNAs_covariates_Gen3G %>% nrow(.) * 100), "%)"),
    rep("", 8)),
  c(paste0(miRNAs_covariates_Gen3G %>% filter(., GENDER == 0) %>% nrow(.), " (", round(miRNAs_covariates_Gen3G %>% filter(., GENDER == 0) %>% nrow(.) / miRNAs_covariates_Gen3G %>% nrow(.) * 100), "%)"),
    rep("", 8)),
  descriptives[c(1:4), ],
  c(rep("", 9)),
  c(paste0(miRNAs_covariates_Gen3G %>% filter(., covariate_smoking == 0) %>% nrow(.), 
           " (", 
           round(miRNAs_covariates_Gen3G %>% filter(., covariate_smoking == 0) %>% nrow(.) / miRNAs_covariates_Gen3G %>% nrow(.) * 100),
           "%)"),
    rep("", 8)),
  c(paste0(miRNAs_covariates_Gen3G %>% filter(., covariate_smoking == 1) %>% nrow(.), 
           " (", 
           round(miRNAs_covariates_Gen3G %>% filter(., covariate_smoking == 1) %>% nrow(.) / miRNAs_covariates_Gen3G %>% nrow(.) * 100),
           "%)"),
    rep("", 8)),
  c(rep("", 9)),
  c(paste0(miRNAs_covariates_Gen3G %>% filter(., Haemolysis == 0) %>% nrow(.), " (", round(miRNAs_covariates_Gen3G %>% filter(., Haemolysis == 0) %>% nrow(.) / miRNAs_covariates_Gen3G %>% nrow(.) * 100), "%)"),
    rep("", 8)),
  c(paste0(miRNAs_covariates_Gen3G %>% filter(., Haemolysis == 1) %>% nrow(.), " (", round(miRNAs_covariates_Gen3G %>% filter(., Haemolysis == 1) %>% nrow(.) / miRNAs_covariates_Gen3G %>% nrow(.) * 100), "%)"),
    rep("", 8)),
  c(paste0(miRNAs_covariates_Gen3G %>% filter(., Haemolysis == 2) %>% nrow(.), " (", round(miRNAs_covariates_Gen3G %>% filter(., Haemolysis == 2) %>% nrow(.) / miRNAs_covariates_Gen3G %>% nrow(.) * 100), "%)"),
    rep("", 8)),
  c(paste0(miRNAs_covariates_Gen3G %>% filter(., Haemolysis %in% c(3,4)) %>% nrow(.), " (", round(miRNAs_covariates_Gen3G %>% filter(., Haemolysis %in% c(3,4)) %>% nrow(.) / miRNAs_covariates_Gen3G %>% nrow(.) * 100), "%)"),
    rep("", 8)),
  descriptives[c(6), ], 
  c(rep("", 9)),
  descriptives[c(7:13), ]
  
) %>% as.data.frame()
rownames(descriptives) <- c("N females", "N males", 
                            "Gestational age (weeks)", "Birth weight (g)",
                            "Maternal age", "Maternal BMI",
                            "Maternal smoking", "No", "Yes, continued during pregnancy", # how smoking is categorized in GenR, might be different in Gen3G?
                            "Haemolysis", "None", "A little", "Some", "Most",# might want to add additional haemolysis variables here as well?
                            "MiRNA concentration prior to dilution (pM)",
                            "Cell type proportions", 
                            "Bcell", "CD4T", "CD8T", "Granulocytes", "Monocytes", "NK", "nRBC")
colnames(descriptives) <- c("N", "Mean", "Median", "SD", "Min", "Max")

descriptives <- cbind(Variable=rownames(descriptives),
                      descriptives)
descriptives %>%
  flextable::flextable()

## Saving descriptives
save(descriptives,
     file =  paste0("./results/step1/descriptives_Gen3G_", date,".Rdata"))
# ==================================================================================================
# Step 1: Figures
# ==================================================================================================
# Fix miR-name notation for figures
glm_miRNAs$miRNA <- gsub(".", "-", glm_miRNAs$miRNA, fixed = TRUE)

### Volcano plot regression
png(paste0("./results/step1/plots/volcanoplot_Gen3G_", date, ".png"), width = 15, height = 8, units = "in", res = 800)
plot_volcano(glm_miRNAs, "miRNA", top_n_labels = 10, plot_title = "Gestational Age at Birth") 
dev.off()

png(paste0("./results/step1/plots/volcanoplot_Gen3G_", date, ".haemo2.png"), width = 15, height = 8, units = "in", res = 800)
plot_volcano(glm_add_haemo2_miRNAs, "miRNA", top_n_labels = 10, plot_title = "Gestational Age at Birth") 
dev.off()

### manually set top positive and top negative associated miRNA, miRNAs enetered now are top ones in GenR
top_mirna_pos <- "miR.150.5p"
top_mirna_neg <- "miR.373.3p"

# Set 0-1 to Male-Female for legend
miRNAs_covariates_Gen3G <- miRNAs_covariates_Gen3G %>%
  mutate(Gender = case_when(
    GENDER == 0 ~ "Male",
    GENDER == 1 ~ "Female"
  )) %>%
  mutate(Gender = factor(Gender, levels = c("Male", "Female")))
# combination of all three topmiRNA plots
png(paste0("./results/step1/plots/topmiRNA.combo_", date, ".png"), width = 10, height = 15 , units = "in", res = 800)
cowplot::plot_grid(
  data_Gen3G[, c(2:ncol(data_Gen3G))] %>%
    ggplot(., mapping = aes(x = let.7d.5p, y = miRNAs_covariates_Gen3G[[outcome]], colour = miRNAs_covariates_Gen3G$Gender)) +
    geom_point(alpha = 0.2) +  
    geom_smooth(method = "lm", se = FALSE, alpha = 0.7) +
    theme_minimal() +
    scale_y_continuous(breaks = seq(28, 44, 
                                    by = 4),
                       limits = c(28, 44)) +
    scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
    labs(title = paste0("Let-7d-5p expression vs. Gestational Age"),
         subtitle = "Gen3G",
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
  data_Gen3G[, c(2:ncol(data_Gen3G))] %>%
    ggplot(., mapping = aes(x = miR.150.5p, y = miRNAs_covariates_Gen3G[[outcome]], colour = miRNAs_covariates_Gen3G$Gender)) +
    geom_point(alpha = 0.2) +  
    geom_smooth(method = "lm", se = FALSE, alpha = 0.7) +
    theme_minimal() +
    scale_y_continuous(breaks = seq(28, 44, 
                                    by = 4),
                       limits = c(28, 44)) +
    scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
    labs(title = paste0("MiR-150-5p expression vs. Gestational Age"),
         subtitle = "Gen3G",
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
  data_Gen3G[, c(2:ncol(data_Gen3G))] %>%
    ggplot(., mapping = aes(x = miR.373.3p, y = miRNAs_covariates_Gen3G[[outcome]], colour = miRNAs_covariates_Gen3G$Gender)) +
    geom_point(alpha = 0.2) +  
    geom_smooth(method = "lm", se = FALSE, alpha = 0.7) +
    theme_minimal() +
    scale_y_continuous(breaks = seq(28, 44, 
                                    by = 4),
                       limits = c(28, 44)) +
    scale_color_manual(name = "Gender", values = c("Male" = "blue", "Female" = "red")) +
    labs(title = paste0("MiR-373-3p expression vs. Gestational Age"),
         subtitle = "Gen3G",
         x = "miRNA Expression",
         y = "Gestational Age") +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5,
                                size = 22),
      axis.title = element_text(size = 15),
      legend.title = element_text(size = 15),
      plot.subtitle = element_text(hjust = 0.5,
                                   size = 15),
      legend.text = element_text(size = 12),
      text = element_text(family = "Times New Roman")
    ), 
  ncol = 1, nrow = 3,
  labels = c("B", "D", "F"))
dev.off()
# ==================================================================================================
# Step 2 prep: Residualizing miRNA expression levels on same covariates as in step 1
# ==================================================================================================
# Regress covariates on miRNA, residuals used for clock
data_Gen3G_residuals <- get_res(data_Gen3G, miRNAs_covariates_Gen3G, variables_extra3,
                                imputed_data = FALSE)
cat(" * miR available for clock ",ncol(data_Gen3G_residuals), " \n")

### miRNA not in the same order
### filter and order miRNA to match "data_Gen3G_residuals" with "output_Gen3G"
shared_miRNA = intersect(colnames(data_Gen3G_residuals), output_Gen3G$miRNA)
cat(" * shared miR ",length(shared_miRNA), " \n")
data_Gen3G_residuals = data_Gen3G_residuals[, shared_miRNA]
output_Gen3G = output_Gen3G[match(colnames(data_Gen3G_residuals), output_Gen3G$miRNA), ]
cat(" * including ",nrow(subset(output_Gen3G, Weights_lambda.min!=0)), " miR in lambda.min model\n")
cat(" * including ",nrow(subset(output_Gen3G, Weights_lambda.1se!=0)), " miR in lambda.1se model\n")
# ==================================================================================================
# Step 2: Predictions on validation data
# ==================================================================================================
## Complete cases data
predictions_Gen3G <- list()
predictions_Gen3G[[outcome]] <- miRNAs_covariates_Gen3G[[outcome]]
# Get the miRNA expression columns from data_Gen3G
#miRNA_columns <- names(data_Gen3G_residuals)#[2:ncol(data_Gen3G_residuals)]  # miRNA expression columns

# Calculate the miRClock-GA score for each participant for lambda.min
predictions_Gen3G[["miRClockGA.lambda.min"]] <- apply(data_Gen3G_residuals, 1, function(row) { 
  intercept <- output_Gen3G$Intercept_lambda.min[1]
  weighted_sum <- sum(row * output_Gen3G$Weights_lambda.min)
  intercept + weighted_sum
})
# Calculate the miRClock-GA score for each participant for lambda.1se
predictions_Gen3G[["miRClockGA.lambda.1se"]] <- apply(data_Gen3G_residuals, 1, function(row) { 
  intercept <- output_Gen3G$Intercept_lambda.1se[1]
  weighted_sum <- sum(row * output_Gen3G$Weights_lambda.1se)
  intercept + weighted_sum
})
# View the predictions
head(data.frame(predictions_Gen3G))

# ==================================================================================================
# Step 2: Benchmark models 
# ==================================================================================================
## Check quality of model
benchmark_Gen3G <- data.frame(
  Cohort = rep("Gen3G", 2),
  Seed = rep("123", 2),
  Model = rep("A", 2),
  Set = rep("Validation", 2),
  Lambda.type = c("Minimal", "1 SE"),
  Lambda = c(0.05483757,
             0.08731691),
  MSE = c(mean((predictions_Gen3G[["miRClockGA.lambda.min"]] - predictions_Gen3G[[outcome]]) ^ 2, na.rm = TRUE),
          mean((predictions_Gen3G[["miRClockGA.lambda.1se"]] - predictions_Gen3G[[outcome]]) ^ 2, na.rm = TRUE)),
  RMSE = c(sqrt(mean((predictions_Gen3G[["miRClockGA.lambda.min"]] - predictions_Gen3G[[outcome]]) ^ 2, na.rm = TRUE)),
           sqrt(mean((predictions_Gen3G[["miRClockGA.lambda.1se"]] - predictions_Gen3G[[outcome]]) ^ 2, na.rm = TRUE))),
  MAE = c(Metrics::mdae(predictions_Gen3G[[outcome]], predictions_Gen3G[["miRClockGA.lambda.min"]]),
          Metrics::mdae(predictions_Gen3G[[outcome]], predictions_Gen3G[["miRClockGA.lambda.1se"]])),
  Rsquared = c(cor(predictions_Gen3G[[outcome]], 
                   predictions_Gen3G[["miRClockGA.lambda.min"]]) ^ 2 %>% round(., 3),
               cor(predictions_Gen3G[[outcome]], 
                   predictions_Gen3G[["miRClockGA.lambda.1se"]]) ^ 2 %>% round(., 3)
  ),
  Correlation = c(cor(predictions_Gen3G[[outcome]], 
                      predictions_Gen3G[["miRClockGA.lambda.min"]]) %>% round(., 3),
                  cor(predictions_Gen3G[[outcome]], 
                      predictions_Gen3G[["miRClockGA.lambda.1se"]]) %>% round(., 3)
  )
)

benchmark_Gen3G
# saving benchmark outcomes
write.xlsx(benchmark_Gen3G, 
           file = paste0("./results/step2/benchmark_Gen3G", date, ".xlsx"),
           overwrite = TRUE)

# ==================================================================================================
# Plotting deviation between miRClock-GA and GA in Gen3G
# ==================================================================================================
fig_data <- cbind.data.frame(
  predictions_Gen3G[[outcome]],
  predictions_Gen3G[["miRClockGA.lambda.min"]],
  predictions_Gen3G[["miRClockGA.lambda.1se"]])
colnames(fig_data) <- c("GA", "miRClock.GA_min", "miRClock.GA_1se")
fig_data$error_min <- fig_data$miRClock.GA_min - fig_data$GA
fig_data$deviation_min <- fig_data$miRClock.GA_min - fig_data$error_min
fig_data$error_1se <- fig_data$miRClock.GA_1se - fig_data$GA
fig_data$deviation_1se <- fig_data$miRClock.GA_1se - fig_data$error_1se

model.min <- lm(miRClock.GA_min ~ GA, data = fig_data)
model.1se <- lm(miRClock.GA_1se ~ GA, data = fig_data)
fig_data$predicted_min <- predict(model.min)
fig_data$residuals_min <- residuals(model.min)
fig_data$predicted_1se <- predict(model.1se)
fig_data$residuals_1se <- residuals(model.1se)

miRClock.GA_deviations_lambda.min <- fig_data %>%
  ggplot(., aes(GA, miRClock.GA_min)) +
  geom_segment(aes(xend = GA, yend = deviation_min), alpha = 0.5, color = "grey20") +
  geom_point(aes(color = abs(error_min)), 
             size = 2,
             show.legend = TRUE,
             alpha = 1) +  
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", color = "black", alpha = 1) +
  geom_abline(intercept = 0, slope = 1, color = "black") +
  scale_x_continuous(breaks = seq(32, 44, 
                                  by = 1),
                     limits = c(32, 44)) +
  scale_y_continuous(breaks = seq(32, 44, 
                                  by = 1),
                     limits = c(32, 44)) +
  scale_color_gradient(low = "blue", high = "red", limits = c(0, 7.03)) +
  theme_minimal() + 
  labs(title = "Deviation miRClock-GA from GA",
       subtitle = "Predicted GA vs Observed GA in Gen3G",
       x = "Gestational age",
       y = "miRClock-GA",
       color = "Absolute deviation"
       
  ) +
  theme(
    plot.title = element_text(hjust = 0.5,
                              size = 22),
    plot.subtitle = element_text(hjust = 0.5,
                                 size = 15),
    axis.title = element_text(size = 15),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 12),
    text = element_text(family = "Times New Roman"),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.5)
  )

miRClock.GA_deviations_lambda.1se <- fig_data %>%
  ggplot(., aes(GA, miRClock.GA_1se)) +
  geom_segment(aes(xend = GA, yend = deviation_1se), alpha = 0.5, color = "grey20") +
  geom_point(aes(color = abs(error_1se)), 
             size = 2,
             show.legend = TRUE,
             alpha = 1) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", color = "black", alpha = 1) +
  geom_abline(intercept = 0, slope = 1, color = "black") +
  scale_x_continuous(breaks = seq(32, 44, 
                                  by = 1),
                     limits = c(32, 44)) +
  scale_y_continuous(breaks = seq(32, 44, 
                                  by = 1),
                     limits = c(32, 44)) +
  scale_color_gradient(low = "blue", high = "red", limits = c(0, 7.29)) +
  theme_minimal() + 
  labs(title = "Deviation miRClock-GA from GA",
       subtitle = "Predicted GA vs Observed GA in Gen3G",
       x = "Gestational age",
       y = "miRClock-GA",
       color = "Absolute deviation") +
  theme(
    plot.title = element_text(hjust = 0.5,
                              size = 22),
    plot.subtitle = element_text(hjust = 0.5,
                                 size = 15),
    axis.title = element_text(size = 15),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 12),
    text = element_text(family = "Times New Roman"),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.5)
  )

png(paste0("./results/step2/plots/plots_deviations_Gen3G_lambda.min_", date, ".png"), width = 10, height = 5, units = "in", res = 800)
cowplot::plot_grid(miRClock.GA_deviations_lambda.min, 
                   ncol = 1, nrow = 1,
                   labels = c("B"))
dev.off()
png(paste0("./results/step2/plots/plots_deviations_Gen3G_lambda.1se_", date, ".png"), width = 10, height = 5, units = "in", res = 800)
cowplot::plot_grid(miRClock.GA_deviations_lambda.1se, 
                   ncol = 1, nrow = 1,
                   labels = c("B"))
dev.off()

cat("Step 2 is done\n")
