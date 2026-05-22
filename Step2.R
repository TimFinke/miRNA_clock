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
load("./data/data_pre_imputation_23_11_25.Rdata")
load("./results/step2/miRNAs_logCPM_pooled_residuals_24_11_25.Rdata")
load("./data/parallel_imputed_data_23_11_25_RF.Rdata")
# ==================================================================================================
# Data QC
# ==================================================================================================
# Reorder miRNA residuals back to original order
order_impdata <- as.data.frame(data_imputed_par$data$IDC)
colnames(order_impdata) <- "IDC"
order_orig_data <- as.data.frame(miRNAs_logCPM$IDC)
colnames(order_orig_data) <- "IDC"
miRNAs_logCPM_res_pooled_inc_IDC <- cbind.data.frame(order_impdata, miRNAs_logCPM_res_pooled)
miRNAs_logCPM_res_pooled <- left_join(order_orig_data, miRNAs_logCPM_res_pooled_inc_IDC, by = "IDC")
miRNAs_logCPM_res_pooled$IDC <- NULL
# Check residualized miRNA expression levels are the same for complete cases and imputed data
cor(miRNAs_logCPM_res_CC$let.7a.2.3p, miRNAs_logCPM_res_pooled[missing_cell_types,]$let.7a.2.3p, use = "complete.obs")
plot(miRNAs_logCPM_res_CC$let.7a.2.3p, miRNAs_logCPM_res_pooled[missing_cell_types,]$let.7a.2.3p)
# ==================================================================================================
# Make train-test splits
# ==================================================================================================
# make dataframe with gestational age and all miRNAs
miRNA_data_total <- cbind.data.frame(miRNAs_covariates[[outcome]], miRNAs_logCPM_res_pooled) # miRNAs_logCPM_res
colnames(miRNA_data_total)[1] <- outcome

# Create random samples for 10x repeated cross-validation train & test data
df_list <- list()
splits <- list()

# splits for imputed data
for (seed in seeds) {
  set.seed(seed)
  
  split_train_test <- sample(seq_len(nrow(miRNA_data_total)), 
                             size = round(nrow(miRNA_data_total) * 0.6))

  miRNA_data_train <- miRNA_data_total[split_train_test, ] 
  miRNA_data_test <- miRNA_data_total[-split_train_test, ] 
  
  splits[[paste0("split_train_test", seed)]] <- split_train_test 
  df_list[[paste0("miRNA_data_train_seed_", seed)]] <- miRNA_data_train 
  df_list[[paste0("miRNA_data_test_seed_", seed)]] <- miRNA_data_test 
  
  cat("\n Done with seed", seed, "\n", 
      "The first 10 randomly selected samples are", split_train_test[1:10], "\n")
}
# ==================================================================================================
# Training models
# ==================================================================================================
# repeated cross-validation, 10 seeds
train_model_123 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_123, family = "gaussian")
train_model_132 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_132, family = "gaussian")
train_model_213 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_213, family = "gaussian")
train_model_231 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_231, family = "gaussian")
train_model_321 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_321, family = "gaussian")
train_model_101 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_101, family = "gaussian")
train_model_111 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_111, family = "gaussian")
train_model_222 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_222, family = "gaussian")
train_model_333 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_333, family = "gaussian")
train_model_1234 <- cva.glmnet(GESTBIR ~ ., data = df_list$miRNA_data_train_seed_1234, family = "gaussian")

# Extract weights for first train-test split (seed 123)
weights_lambda.min <- coef(train_model_123, alpha = train_model_123$alpha[[11]], s = "lambda.min")
weights_lambda.1se <- coef(train_model_123, alpha = train_model_123$alpha[[11]], s = "lambda.1se")

# convert object to dataframe
weights_lambda.min <- as.data.frame(as.matrix(weights_lambda.min))
weights_lambda.1se <- as.data.frame(as.matrix(weights_lambda.1se))

# as single dataframe
weights_lambda.min <- tibble(
  miRNA = rownames(weights_lambda.min)[2:nrow(weights_lambda.min)],
  Intercept_lambda.min = rep(weights_lambda.min["(Intercept)", ], nrow(weights_lambda.min) - 1),
  Weights_lambda.min = weights_lambda.min[c(2:nrow(weights_lambda.min)),])
weights_lambda.1se <- tibble(
  miRNA = rownames(weights_lambda.1se)[2:nrow(weights_lambda.1se)],
  Intercept_lambda.1se = rep(weights_lambda.1se["(Intercept)", ], nrow(weights_lambda.1se) - 1),
  Weights_lambda.1se = weights_lambda.1se[c(2:nrow(weights_lambda.1se)),])
weights_all <- left_join(weights_lambda.min, weights_lambda.1se,
                         by = "miRNA")
# saving weights
write.xlsx(weights_all, file.path(paste0("./results/step2/step2_weights_model_A_", date,".xlsx")), 
           colNames = TRUE, rowNames = FALSE,
           overwrite = FALSE)
# saving training models
save(train_model_123, train_model_132, 
     train_model_213, train_model_231, 
     train_model_321, train_model_101, 
     train_model_111, train_model_222,
     train_model_333, train_model_1234, 
     df_list, splits,
     file = paste0("./data/training_data_pooled_imp_", date, ".Rdata"))
cat("\n Datasets saved \n")

load("./data/training_data_pooled_imp_05_12_25.Rdata")

# Plotting lambdas for each of the models
plot(train_model_123, legend.x = NULL, legend.y = NULL)
plot(train_model_132, legend.x = NULL, legend.y = NULL)
plot(train_model_213, legend.x = NULL, legend.y = NULL)
plot(train_model_231, legend.x = NULL, legend.y = NULL)
plot(train_model_321, legend.x = NULL, legend.y = NULL)
plot(train_model_101, legend.x = NULL, legend.y = NULL)
plot(train_model_111, legend.x = NULL, legend.y = NULL)
plot(train_model_222, legend.x = NULL, legend.y = NULL)
plot(train_model_333, legend.x = NULL, legend.y = NULL)
plot(train_model_1234, legend.x = NULL, legend.y = NULL)

# very consistently all for alpha = 1
train_model_123$modlist
train_model_132$modlist
train_model_213$modlist
train_model_231$modlist
train_model_321$modlist
train_model_101$modlist
train_model_111$modlist
train_model_222$modlist
train_model_333$modlist
train_model_1234$modlist

plot(train_model_123$modlist[[11]])
plot(train_model_132$modlist[[11]])
plot(train_model_213$modlist[[11]])
plot(train_model_231$modlist[[11]])
plot(train_model_321$modlist[[11]])
plot(train_model_101$modlist[[11]])
plot(train_model_111$modlist[[11]])
plot(train_model_222$modlist[[11]])
plot(train_model_333$modlist[[11]])
plot(train_model_1234$modlist[[11]])

train_model_123$modlist[[11]]
train_model_132$modlist[[11]]
train_model_213$modlist[[11]]
train_model_231$modlist[[11]]
train_model_321$modlist[[11]]
train_model_101$modlist[[11]]
train_model_111$modlist[[11]]
train_model_222$modlist[[11]]
train_model_333$modlist[[11]]
train_model_1234$modlist[[11]]

# ==================================================================================================
# Sanity check: comparing results step 1 with miRNAs in current models
# ==================================================================================================
# lambda.min is the value of λ that gives minimum mean cross-validated error, 
# while lambda.1se is the value of λ that gives the most regularized model 
# such that the cross-validated error is within one standard error of the minimum
step1_results_imp <- read.xlsx("./results/step1/step1_results_imp_25_11_25.xlsx")

compare_training_123.1se <- compare_coefs(train_model_123, "lambda.1se")
compare_training_132.1se <- compare_coefs(train_model_132, "lambda.1se")
compare_training_213.1se <- compare_coefs(train_model_213, "lambda.1se")
compare_training_231.1se <- compare_coefs(train_model_231, "lambda.1se")
compare_training_321.1se <- compare_coefs(train_model_321, "lambda.1se")
compare_training_101.1se <- compare_coefs(train_model_101, "lambda.1se")
compare_training_111.1se <- compare_coefs(train_model_111, "lambda.1se")
compare_training_222.1se <- compare_coefs(train_model_222, "lambda.1se")
compare_training_333.1se <- compare_coefs(train_model_333, "lambda.1se")
compare_training_1234.1se <- compare_coefs(train_model_1234, "lambda.1se")

# lambda.min
compare_training_123.min <- compare_coefs(train_model_123, "lambda.min")
compare_training_132.min <- compare_coefs(train_model_132, "lambda.min")
compare_training_213.min <- compare_coefs(train_model_213, "lambda.min")
compare_training_231.min <- compare_coefs(train_model_231, "lambda.min")
compare_training_321.min <- compare_coefs(train_model_321, "lambda.min")
compare_training_101.min <- compare_coefs(train_model_101, "lambda.min")
compare_training_111.min <- compare_coefs(train_model_111, "lambda.min")
compare_training_222.min <- compare_coefs(train_model_222, "lambda.min")
compare_training_333.min <- compare_coefs(train_model_333, "lambda.min")
compare_training_1234.min <- compare_coefs(train_model_1234, "lambda.min")

# Check on first training model
View(compare_training_123.min$coef_train_model_common)
View(compare_training_123.min$coef_train_model_all)
# Comparing miRNAs in train-set 1 with those in train-set 2
compare_training_123.min$coef_train_model_common$miRNA %in% compare_training_213.min$coef_train_model_common$miRNA

# ==================================================================================================
# Making output for Gen3G
# ==================================================================================================
#output_Gen3G <- left_join(compare_training_123.min$coef_train_model_all, 
#                          compare_training_123.1se$coef_train_model_all,
#                          by = c("miRNA", "Coefficients", "SE", "P_values", "Z_score", "FDR"),
#                          suffix = c("_lambda.min", "_lambda.1se"))[, c(1, 2, 8, 3:7)]

output_Gen3G <- left_join(weights_all, 
                          step1_results_imp %>% mutate(
                            miRNA = gsub("-", ".", step1_results_imp$miRNA)
                          ),
                          by = "miRNA")
write.xlsx(output_Gen3G, 
           file = paste0("./data/output_Gen3G_", date, ".xlsx"),
           overwrite = FALSE)
# ==================================================================================================
# Sanity check: Check on 1se vs minimal lambda
# ==================================================================================================
compare_lambdas.min <- make_predictions(train_model_123, 
                                        train_data =  df_list$miRNA_data_train_seed_123, 
                                        test_data = df_list$miRNA_data_test_seed_123,
                                        # alpha = 1, 
                                        lambda = "lambda.min")
compare_lambdas.1se <-  make_predictions(train_model_123, 
                                         train_data =  df_list$miRNA_data_train_seed_123, 
                                         test_data = df_list$miRNA_data_test_seed_123,
                                         # alpha = 1, 
                                         lambda = "lambda.1se")
# in train data
cbind(compare_lambdas.min$prediction_train_data, compare_lambdas.1se$prediction_train_data)
cor(compare_lambdas.min$prediction_train_data, compare_lambdas.1se$prediction_train_data)
plot(compare_lambdas.min$prediction_train_data, compare_lambdas.1se$prediction_train_data)

# in test data
cbind(compare_lambdas.min$prediction_test_data, compare_lambdas.1se$prediction_test_data)
cor(compare_lambdas.min$prediction_test_data, compare_lambdas.1se$prediction_test_data)
plot(compare_lambdas.min$prediction_test_data, compare_lambdas.1se$prediction_test_data)

# ==================================================================================================
# Predictions on train and test data
# ==================================================================================================
predictions <- list()
# Predictions for train and test data
for (seed in seeds) {
  predictions[[paste0("seed_", seed, "_lambda.min")]] <- make_predictions(get(paste0("train_model_", seed)),
                                                                          train_data = df_list[[paste0("miRNA_data_train_seed_", seed)]],
                                                                          test_data = df_list[[paste0("miRNA_data_test_seed_", seed)]],
                                                                          lambda = "lambda.min")
  predictions[[paste0("seed_", seed, "_lambda.1se")]] <- make_predictions(get(paste0("train_model_", seed)),
                                                                          train_data = df_list[[paste0("miRNA_data_train_seed_", seed)]],
                                                                          test_data = df_list[[paste0("miRNA_data_test_seed_", seed)]],
                                                                          lambda = "lambda.1se")
}

# All training models together
predictions$all_training <- as.data.frame(matrix(NA, nrow = 1017))
for (seed in seeds) {
  
  predictions$all_training <- cbind.data.frame(predictions$all_training,
                                               df_list[[paste0("miRNA_data_train_seed_", seed)]][[outcome]],
                                               predictions[[paste0("seed_", seed, "_lambda.min")]][["prediction_train_data"]],
                                               predictions[[paste0("seed_", seed, "_lambda.1se")]][["prediction_train_data"]])
  }
predictions$all_training$V1 <- NULL
# All testing models together
predictions$all_testing <- as.data.frame(matrix(NA, nrow = 678))
for (seed in seeds) {
  
  predictions$all_testing <- cbind.data.frame(predictions$all_testing,
                                              df_list[[paste0("miRNA_data_test_seed_", seed)]][[outcome]],
                                              predictions[[paste0("seed_", seed, "_lambda.min")]][["prediction_test_data"]],
                                              predictions[[paste0("seed_", seed, "_lambda.1se")]][["prediction_test_data"]])
}
predictions$all_testing$V1 <- NULL
# Colnames predictions
predictions_colnames <- c()
for (seed in seeds) {
  predictions_colnames <- c(predictions_colnames, paste0(seed, "_", outcome), paste0(seed, "_lambda.min"), paste0(seed, "_lambda.1se"))
  }
colnames(predictions$all_training) <- predictions_colnames
colnames(predictions$all_testing) <- predictions_colnames

#View(predictions$all_training)
#View(predictions$all_testing)

### Correlation miRClock-GA with Gestational Age
# Correlation GA with miRClock-GA with lambda.min (2) and lambda.1se (3) for the first seed in imputed data
for (seed in seeds) {
  cat(paste0("The correlation in imputed data between Gestational Age and miRClock-GA (lambda.min) for seed ", seed, " is: ", 
             cor(predictions$all_testing[, grep(paste0(seed, "_"), 
                                                names(predictions$all_testing), 
                                                value = TRUE)][, 1], 
                 predictions$all_testing[, grep(paste0(seed, "_"), 
                                                names(predictions$all_testing), 
                                                value = TRUE)][, 2], method = "pearson") %>% 
               round(., 3), 
             "\n"))
  cat(paste0("The correlation in imputed data between Gestational Age and miRClock-GA (lambda.1se) for seed ", seed, " is: ",
             cor(predictions$all_testing[, grep(paste0(seed, "_"), 
                                                names(predictions$all_testing), 
                                                value = TRUE)][, 1], 
                 predictions$all_testing[, grep(paste0(seed, "_"), 
                                                names(predictions$all_testing), 
                                                value = TRUE)][, 3], method = "pearson") %>% 
               round(., 3), 
             "\n"))
  }

# ==================================================================================================
# Benchmark models
# ==================================================================================================
## Check quality of models imputed data
benchmark <- data.frame()

for (i in 1:length(seeds)) {
  cat(paste0(seeds[i], "\n"))
  add_to_benchmark <- data.frame(
    Cohort = rep("Generation R", 4),
    Seed = rep(seeds[i], 4),
    Model = rep(LETTERS[i], 4),
    Set = rep(c("Train in GenR", "Test in GenR"), 2),
    Lambda.type = c(rep("Minimal", 2), rep("1 SE", 2)),
    Lambda = c(get(paste0("train_model_", seeds[i]))[["modlist"]][[11]][["lambda.min"]],
               get(paste0("train_model_", seeds[i]))[["modlist"]][[11]][["lambda.min"]],
               get(paste0("train_model_", seeds[i]))[["modlist"]][[11]][["lambda.1se"]],
               get(paste0("train_model_", seeds[i]))[["modlist"]][[11]][["lambda.1se"]]),
    MSE = c(print(get(paste0("train_model_", seeds[i]))[["modlist"]][[11]])[["Measure"]][[1]],
            mean((predictions$all_testing[[paste0(seeds[i], "_lambda.min")]] - predictions$all_testing[[paste0(seeds[i], "_", outcome)]]) ^ 2, na.rm = TRUE),
            print(get(paste0("train_model_", seeds[i]))[["modlist"]][[11]])[["Measure"]][[2]],
            mean((predictions$all_testing[[paste0(seeds[i], "_lambda.1se")]] - predictions$all_testing[[paste0(seeds[i], "_", outcome)]]) ^ 2, na.rm = TRUE)),
    RMSE = c(sqrt(print(get(paste0("train_model_", seeds[i]))[["modlist"]][[11]])[["Measure"]][[1]]),
             sqrt(mean((predictions$all_testing[[paste0(seeds[i], "_lambda.min")]] - predictions$all_testing[[paste0(seeds[i], "_", outcome)]]) ^ 2, na.rm = TRUE)),
             sqrt(print(get(paste0("train_model_", seeds[i]))[["modlist"]][[11]])[["Measure"]][[2]]),
             sqrt(mean((predictions$all_testing[[paste0(seeds[i], "_lambda.1se")]] - predictions$all_testing[[paste0(seeds[i], "_", outcome)]]) ^ 2, na.rm = TRUE))),
    MAE = c(Metrics::mdae(predictions$all_training[[paste0(seeds[i], "_", outcome)]], predictions$all_training[[paste0(seeds[i], "_lambda.min")]]),
            Metrics::mdae(predictions$all_testing[[paste0(seeds[i], "_", outcome)]], predictions$all_testing[[paste0(seeds[i], "_lambda.min")]]),
            Metrics::mdae(predictions$all_training[[paste0(seeds[i], "_", outcome)]], predictions$all_training[[paste0(seeds[i], "_lambda.1se")]]),
            Metrics::mdae(predictions$all_testing[[paste0(seeds[i], "_", outcome)]], predictions$all_testing[[paste0(seeds[i], "_lambda.1se")]])),
    Rsquared = c(cor(predictions$all_training[, grep(paste0(seeds[i], "_"), names(predictions$all_training), value = TRUE)][, 1],
                       predictions$all_training[, grep(paste0(seeds[i], "_"), names(predictions$all_training), value = TRUE)][, 2]) ^ 2 %>% round(., 3),
                   cor(predictions$all_testing[, grep(paste0(seeds[i], "_"), names(predictions$all_testing), value = TRUE)][, 1], 
                       predictions$all_testing[, grep(paste0(seeds[i], "_"), names(predictions$all_testing), value = TRUE)][, 2]) ^ 2 %>% round(., 3),
                   cor(predictions$all_training[, grep(paste0(seeds[i], "_"), names(predictions$all_training), value = TRUE)][, 1],
                       predictions$all_training[, grep(paste0(seeds[i], "_"), names(predictions$all_training), value = TRUE)][, 3]) ^ 2 %>% round(., 3),
                   cor(predictions$all_testing[, grep(paste0(seeds[i], "_"), names(predictions$all_testing), value = TRUE)][, 1], 
                       predictions$all_testing[, grep(paste0(seeds[i], "_"), names(predictions$all_testing), value = TRUE)][, 3]) ^ 2 %>% round(., 3)
                   ),
    Correlation = c(cor(predictions$all_training[, grep(paste0(seeds[i], "_"), names(predictions$all_training), value = TRUE)][, 1],
                        predictions$all_training[, grep(paste0(seeds[i], "_"), names(predictions$all_training), value = TRUE)][, 2]) %>% round(., 3),
                    cor(predictions$all_testing[, grep(paste0(seeds[i], "_"), names(predictions$all_testing), value = TRUE)][, 1], 
                        predictions$all_testing[, grep(paste0(seeds[i], "_"), names(predictions$all_testing), value = TRUE)][, 2]) %>% round(., 3),
                    cor(predictions$all_training[, grep(paste0(seeds[i], "_"), names(predictions$all_training), value = TRUE)][, 1],
                        predictions$all_training[, grep(paste0(seeds[i], "_"), names(predictions$all_training), value = TRUE)][, 3]) %>% round(., 3),
                    cor(predictions$all_testing[, grep(paste0(seeds[i], "_"), names(predictions$all_testing), value = TRUE)][, 1], 
                        predictions$all_testing[, grep(paste0(seeds[i], "_"), names(predictions$all_testing), value = TRUE)][, 3]) %>% round(., 3)
                    )
  )
  
  benchmark <-  rbind(benchmark, add_to_benchmark)
}

benchmark
## Add results Gen3G
benchmark_Gen3G <- read.xlsx("./results/Gen3G/Frederique/13_2/benchmark_Gen3G13_02_26.xlsx")
#benchmark_Gen3G$Model <- rep("A", 12)

benchmark_complete <- rbind.data.frame(benchmark[, c(1:8, 10:ncol(benchmark))], 
                                       filter(benchmark_Gen3G, Model == 0))
benchmark_complete[c(41, 42), "Model"] <- c("A", "A")
benchmark_complete[c(41, 42), "Set"] <- c("Validation in Gen3G", "Validation in Gen3G")
# Gave Gen3G wrong lambda for their benchmark table, fixing here
benchmark_complete[c(41, 42), "Lambda"] <- c(get(paste0("train_model_", seeds[1]))[["modlist"]][[11]][["lambda.min"]],
                                             get(paste0("train_model_", seeds[1]))[["modlist"]][[11]][["lambda.1se"]])
# ==================================================================================================
# Benchmark Model A in Generation R with the miRNAs present in Gen3G
# ==================================================================================================
keep_5_50_Gen3G <- cbind.data.frame(rownames(as.data.frame(readRDS("./results/Gen3G/Frederique/13_2/keep_vector.rds"))),
                                    as.data.frame(readRDS("./results/Gen3G/Frederique/13_2/keep_vector.rds")))
colnames(keep_5_50_Gen3G) <- c("miRNA", "keep_5_in_50")
keep_5_50_Gen3G$miRNA <- gsub("hsa.", "", keep_5_50_Gen3G$miRNA)
keep_5_50_Gen3G$miRNA <- gsub("-", ".", keep_5_50_Gen3G$miRNA)
keep_5_50_TRUE <- keep_5_50_Gen3G %>% filter(., keep_5_in_50 == TRUE)
table(keep_5_50_Gen3G$keep_5_in_50) # 680 of 2110

# MiRClock-GA with all miRNAs as per original models
miRClock_lambda.min <- weights_lambda.min %>% filter(., Weights_lambda.min != 0)
miRClock_lambda.1se <- weights_lambda.1se %>% filter(., Weights_lambda.1se != 0)
# MiRClock-GA with the miRNAs present in Gen3G at sufficient expression
miRClock_lambda.min_in_Gen3G <- miRClock_lambda.min %>% filter(., miRNA %in% keep_5_50_TRUE$miRNA)  # 26 of 53 miRNAs in model were included
miRClock_lambda.1se_in_Gen3G <- miRClock_lambda.1se %>% filter(., miRNA %in% keep_5_50_TRUE$miRNA)  # 15 of 26 miRNAs in model were included
# Making sure right order for calculation from weigths
output_GenR <- output_Gen3G %>%
  left_join(., miRClock_lambda.min_in_Gen3G, by = "miRNA", suffix = c(".Gen3G", ".GenR")) %>%
  left_join(., miRClock_lambda.1se_in_Gen3G, by = "miRNA", suffix = c(".Gen3G", ".GenR"))
# Setting Intercept NAs to the intercept and Weight NAs to 0
output_GenR$Intercept_lambda.min.GenR <- unique(output_GenR$Intercept_lambda.min.GenR)[2]
output_GenR$Intercept_lambda.1se.GenR <- unique(output_GenR$Intercept_lambda.1se.GenR)[2]
output_GenR$Weights_lambda.min.GenR[is.na(output_GenR$Weights_lambda.min.GenR)] <- 0
output_GenR$Weights_lambda.1se.GenR[is.na(output_GenR$Weights_lambda.1se.GenR)] <- 0

## Predict limited miRClock-GA
predictions_GenR_miRNAs_Gen3G <- list()
predictions_GenR_miRNAs_Gen3G[[outcome]] <- miRNAs_covariates[[outcome]]
# Get the miRNA expression columns from data_Gen3G
#miRNA_columns <- names(data_Gen3G_residuals)#[2:ncol(data_Gen3G_residuals)]  # miRNA expression columns

# Calculate the miRClock-GA score for each participant for lambda.min
predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.min"]] <- apply(miRNAs_logCPM_res_pooled, 1, function(row) { 
  intercept <- output_GenR$Intercept_lambda.min.GenR[1]
  weighted_sum <- sum(row * output_GenR$Weights_lambda.min.GenR)
  intercept + weighted_sum
})
# Calculate the miRClock-GA score for each participant for lambda.1se
predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.1se"]] <- apply(miRNAs_logCPM_res_pooled, 1, function(row) { 
  intercept <- output_GenR$Intercept_lambda.1se.GenR[1]
  weighted_sum <- sum(row * output_GenR$Weights_lambda.1se.GenR)
  intercept + weighted_sum
})
# View the predictions
head(data.frame(predictions_GenR_miRNAs_Gen3G))
## Check quality of model
benchmark_GenR_miRNAs_Gen3G <- data.frame(
  Cohort = rep("GenR_miRNAs_Gen3G", 2),
  Seed = rep("123", 2),
  Model = rep("A", 2),
  Set = rep("Test Gen3G miRNAs in GenR", 2),
  Lambda.type = c("Minimal", "1 SE"),
  Lambda = c(get(paste0("train_model_", seeds[1]))[["modlist"]][[11]][["lambda.min"]],
             get(paste0("train_model_", seeds[1]))[["modlist"]][[11]][["lambda.1se"]]),
  MSE = c(mean((predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.min"]] - predictions_GenR_miRNAs_Gen3G[[outcome]]) ^ 2, na.rm = TRUE),
          mean((predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.1se"]] - predictions_GenR_miRNAs_Gen3G[[outcome]]) ^ 2, na.rm = TRUE)),
  RMSE = c(sqrt(mean((predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.min"]] - predictions_GenR_miRNAs_Gen3G[[outcome]]) ^ 2, na.rm = TRUE)),
           sqrt(mean((predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.1se"]] - predictions_GenR_miRNAs_Gen3G[[outcome]]) ^ 2, na.rm = TRUE))),
  MAE = c(Metrics::mdae(predictions_GenR_miRNAs_Gen3G[[outcome]], predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.min"]]),
          Metrics::mdae(predictions_GenR_miRNAs_Gen3G[[outcome]], predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.1se"]])),
  Rsquared = c(cor(predictions_GenR_miRNAs_Gen3G[[outcome]], 
                   predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.min"]]) ^ 2 %>% round(., 3),
               cor(predictions_GenR_miRNAs_Gen3G[[outcome]], 
                   predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.1se"]]) ^ 2 %>% round(., 3)
  ),
  Correlation = c(cor(predictions_GenR_miRNAs_Gen3G[[outcome]], 
                      predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.min"]]) %>% round(., 3),
                  cor(predictions_GenR_miRNAs_Gen3G[[outcome]], 
                      predictions_GenR_miRNAs_Gen3G[["miRClockGA.lambda.1se"]]) %>% round(., 3)
  )
)

benchmark_completer <- rbind.data.frame(benchmark_complete, 
                                       benchmark_GenR_miRNAs_Gen3G[, c(1:8, 10:ncol(benchmark_GenR_miRNAs_Gen3G))])
# save benchmark
write.xlsx(benchmark_completer, 
           file = paste0("./results/step2/benchmark_", date, ".xlsx"),
           overwrite = FALSE)
# ==================================================================================================
# Plots benchmarks
# ==================================================================================================
benchmark1 <- benchmark_completer  %>%
  mutate(
    # Explicitly set the order here
    Set = factor(Set, levels = c(
      "Train in GenR", 
      "Test in GenR",
      "Test Gen3G miRNAs in GenR", 
      "Validation in Gen3G")),
    Model.Lambda = paste0("Split ", Model, ", Lambda ", Lambda.type)
  ) %>%
  ggplot(., mapping = aes(Correlation, Model.Lambda)) +
  geom_point(#position = position_nudge(y = c(.2, -.2, .2, -.2)),
             aes(colour = Set, shape = Lambda.type), size = 3) +
  #geom_line(#position =  position_nudge_line(line_nudge = 0),
  #          aes(linetype = Lambda)) +
  geom_vline(aes(xintercept = benchmark %>% filter(., Set == "Train in GenR" & Lambda.type == "Minimal") %>% select(., "Correlation") %>% unlist(.) %>% mean(.)),
             linetype = "twodash",
             colour = "blue" 
  ) +
  geom_vline(aes(xintercept = benchmark %>% filter(., Set == "Train in GenR" & Lambda.type == "1 SE") %>% select(., "Correlation") %>% unlist(.) %>% mean(.)),
             linetype = "dotted",
             colour = "blue" 
  ) +
  geom_vline(aes(xintercept = benchmark %>% filter(., Set == "Test in GenR" & Lambda.type == "Minimal") %>% select(., "Correlation") %>% unlist(.) %>% mean(.)),
             linetype = "twodash",
             colour = "red" 
  ) +
  geom_vline(aes(xintercept = benchmark %>% filter(., Set == "Test in GenR" & Lambda.type == "1 SE") %>% select(., "Correlation") %>% unlist(.) %>% mean(.)),
             linetype = "dotted",
             colour = "red" 
  ) +
  scale_colour_manual(name = "Set", 
                      values = c("Train in GenR" = "blue", "Test in GenR" = "red", "Test Gen3G miRNAs in GenR" = "orange", "Validation in Gen3G" = "Purple")) +
  scale_shape_manual(name = "Lambda",
                     values = c("1 SE" = 18,
                                "Minimal" = 16)) +
  scale_linetype_manual(values = c("dotted", "twodash")) + 
  theme_minimal() + 
  labs(title = "Correlation Repeated CV models Gestational Age",
       subtitle = "Predicted GA vs Observed GA",
       x = "Correlation Predicted GA with Observed GA",
       y = "Splits Repeated CV"
       ) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5,
                              size = 15),
    plot.subtitle = element_text(hjust = 0.5,
                                 size = 10),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    text = element_text(family = "Times New Roman")
  ) +
  xlim(0, 1) +
  scale_y_discrete(limits = rev)

benchmark2 <- benchmark_completer %>%
  mutate(
    # Explicitly set the order here
    Set = factor(Set, levels = c(
      "Train in GenR", 
      "Test in GenR",
      "Test Gen3G miRNAs in GenR", 
      "Validation in Gen3G")),
    Model.Lambda = paste0("Split ", Model, ", Lambda ", Lambda.type)
  ) %>%
  ggplot(., mapping = aes(Rsquared, Model.Lambda)) +
  geom_point(#position = position_nudge(y = c(.2, -.2, .2, -.2)),
    aes(colour = Set, shape = Lambda.type), size = 3) +
  #geom_line(#position =  position_nudge_line(line_nudge = 0),
  #  aes(linetype = Lambda.type)) +
  geom_vline(aes(xintercept = benchmark %>% filter(., Set == "Train in GenR" & Lambda.type == "Minimal") %>% select(., "Rsquared") %>% unlist(.) %>% mean(.)),
             linetype = "twodash",
             colour = "blue" 
             ) +
  geom_vline(aes(xintercept = benchmark %>% filter(., Set == "Train in GenR" & Lambda.type == "1 SE") %>% select(., "Rsquared") %>% unlist(.) %>% mean(.)),
             linetype = "dotted",
             colour = "blue" 
             ) +
  geom_vline(aes(xintercept = benchmark %>% filter(., Set == "Test in GenR" & Lambda.type == "Minimal") %>% select(., "Rsquared") %>% unlist(.) %>% mean(.)),
             linetype = "twodash",
             colour = "red" 
  ) +
  geom_vline(aes(xintercept = benchmark %>% filter(., Set == "Test in GenR" & Lambda.type == "1 SE") %>% select(., "Rsquared") %>% unlist(.) %>% mean(.)),
             linetype = "dotted",
             colour = "red" 
  ) +
  scale_colour_manual(name = "Set", 
                      values = c("Train in GenR" = "blue", "Test in GenR" = "red", "Test Gen3G miRNAs in GenR" = "orange", "Validation in Gen3G" = "Purple")) +
  scale_shape_manual(name = "Lambda",
                     values = c("1 SE" = 18,
                                "Minimal" = 16)) +
  scale_linetype_manual(values = c("dotted", "twodash")) + 
  theme_minimal() + 
  labs(title = expression("R" ^2* " Repeated CV Models Gestational Age"),
       subtitle = "Predicted GA vs Observed GA",
       x = expression("R" ^2* " Predicted GA with Observed GA"),
       y = "Splits Repeated CV"
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5,
                              size = 15),
    plot.subtitle = element_text(hjust = 0.5,
                                 size = 10),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    text = element_text(family = "Times New Roman")
  ) +
  xlim(0, 1) +
  scale_y_discrete(limits = rev)

# Plot benchmark correlation
png(paste0("./results/step2/plots/benchmark_cor_", date, ".png"), width = 11, height = 6, units = "in", res = 800)
benchmark1
dev.off()

# Plot benchmark Rsquared
png(paste0("./results/step2/plots/benchmark_Rsquared_", date, ".png"), width = 11, height = 6, units = "in", res = 800)
benchmark2
dev.off()
# Plot benchmark both
png(paste0("./results/step2/plots/benchmark_", date, ".png"), width = 11, height = 12, units = "in", res = 800)
cowplot::plot_grid(benchmark1,
                   benchmark2,
                   ncol = 1)
dev.off()

# Save results
save(compare_training_101.min, compare_training_111.min, 
     compare_training_123.min, compare_training_132.min,
     compare_training_213.min, compare_training_222.min,
     compare_training_231.min, compare_training_321.min,
     compare_training_333.min, compare_training_1234.min,
     
     compare_training_101.1se, compare_training_111.1se, 
     compare_training_123.1se, compare_training_132.1se,
     compare_training_213.1se, compare_training_222.1se,
     compare_training_231.1se, compare_training_321.1se,
     compare_training_333.1se, compare_training_1234.1se,
     benchmark, benchmark1, benchmark2,
     predictions,
     df_list,
     file = paste0("./results/step2/output_predictions_&_benchmarks_imp_", date, ".Rdata")) 

# ==================================================================================================
# Making residuals for miRClock-GA; miRClock-AA
# ==================================================================================================
# Get IDCs for all train and test sets in imputed data
IDCs <- list()

for (seed in seeds) {
  IDCs[[paste0("train_", seed)]] <- miRNAs_logCPM[splits[[paste0("split_train_test", seed)]], "IDC"]  %>% as.data.frame()
  IDCs[[paste0("test_", seed)]] <- miRNAs_logCPM[-splits[[paste0("split_train_test", seed)]], "IDC"] %>% as.data.frame()
  }
for (i in names(IDCs)) {
  colnames(IDCs[[paste0(i)]])[1] <- "IDC"
}

# miRClock-AA
for (seed in seeds) {
  
  IDCs[[paste0("train_", seed)]] <- cbind.data.frame(IDCs[[paste0("train_", seed)]], 
                                                    predictions$all_training[[grep(paste0(seed, "_"), names(predictions$all_training), value = TRUE)[1]]],
                                                    predictions$all_training[[grep(paste0(seed, "_"), names(predictions$all_training), value = TRUE)[2]]],
                                                    predictions$all_training[[grep(paste0(seed, "_"), names(predictions$all_training), value = TRUE)[3]]]
  )
  
  colnames(IDCs[[paste0("train_", seed)]])[2:4] <- c(outcome, "miRClockGA.lambda.min", "miRClockGA.lambda.1se")
  
  IDCs[[paste0("train_", seed)]][["miRClockGA.lambda.min.diff"]] <- IDCs[[paste0("train_", seed)]][["miRClockGA.lambda.min"]] - IDCs[[paste0("train_", seed)]][[outcome]]
  IDCs[[paste0("train_", seed)]][["miRClockGA.lambda.1se.diff"]] <- IDCs[[paste0("train_", seed)]][["miRClockGA.lambda.1se"]] - IDCs[[paste0("train_", seed)]][[outcome]]
  IDCs[[paste0("train_", seed)]][["miRClockGA.lambda.min.res"]] <- glm(paste0("miRClockGA.lambda.min ~ ", outcome), data = IDCs[[paste0("train_", seed)]], family = gaussian())$residuals
  IDCs[[paste0("train_", seed)]][["miRClockGA.lambda.1se.res"]] <- glm(paste0("miRClockGA.lambda.1se ~ ", outcome), data = IDCs[[paste0("train_", seed)]], family = gaussian())$residuals
  
  
  IDCs[[paste0("test_", seed)]] <- cbind.data.frame(IDCs[[paste0("test_", seed)]], 
                                                    predictions$all_testing[[grep(paste0(seed, "_"), names(predictions$all_testing), value = TRUE)[1]]],
                                                    predictions$all_testing[[grep(paste0(seed, "_"), names(predictions$all_testing), value = TRUE)[2]]],
                                                    predictions$all_testing[[grep(paste0(seed, "_"), names(predictions$all_testing), value = TRUE)[3]]]
                                                    )
  
  colnames(IDCs[[paste0("test_", seed)]])[2:4] <- c(outcome, "miRClockGA.lambda.min", "miRClockGA.lambda.1se")
  
  IDCs[[paste0("test_", seed)]][["miRClockGA.lambda.min.diff"]] <- IDCs[[paste0("test_", seed)]][["miRClockGA.lambda.min"]] - IDCs[[paste0("test_", seed)]][[outcome]]
  IDCs[[paste0("test_", seed)]][["miRClockGA.lambda.1se.diff"]] <- IDCs[[paste0("test_", seed)]][["miRClockGA.lambda.1se"]] - IDCs[[paste0("test_", seed)]][[outcome]]
  IDCs[[paste0("test_", seed)]][["miRClockGA.lambda.min.res"]] <- glm(paste0("miRClockGA.lambda.min ~ ", outcome), data = IDCs[[paste0("test_", seed)]], family = gaussian())$residuals
  IDCs[[paste0("test_", seed)]][["miRClockGA.lambda.1se.res"]] <- glm(paste0("miRClockGA.lambda.1se ~ ", outcome), data = IDCs[[paste0("test_", seed)]], family = gaussian())$residuals
  
  }

# save data for step 3
save(IDCs, 
     file = paste0("./results/step2/data_step3_imp_", date, ".Rdata"))

# ==================================================================================================
# Ploting deviation between miRClock-GA and GA in Generation R
# ==================================================================================================
fig_data <- cbind.data.frame(
  predictions$all_testing$`123_GESTBIR`,
  predictions$all_testing$`123_lambda.min`,
  predictions$all_testing$`123_lambda.1se`)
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
  scale_x_continuous(breaks = seq(floor(min(fig_data$GA)), 
                                  ceiling(max(fig_data$GA)), 
                                  by = 1),
                     limits = c(floor(min(fig_data$GA)), 
                                ceiling(max(fig_data$GA)))) +
  scale_y_continuous(breaks = seq(floor(min(fig_data$GA)), 
                                  ceiling(max(fig_data$GA)), 
                                  by = 1),
                     limits = c(floor(min(fig_data$GA)), 
                                ceiling(max(fig_data$GA)))) + # breaks = seq(floor(min(fig_data$GA)), ceiling(max(fig_data$GA)), by = 1)
  scale_color_gradient(low = "blue", high = "red", limits = c(0, 7.03)) +
  theme_minimal() + 
  labs(title = "Deviation miRClock-GA from GA",
       subtitle = "Predicted GA vs Observed GA in Generation R",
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
    panel.grid.major = element_line(color = "grey88", linewidth = 0.5),
    text = element_text(family = "Times New Roman")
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
  scale_x_continuous(breaks = seq(floor(min(fig_data$GA)), 
                                  ceiling(max(fig_data$GA)), 
                                  by = 1),
                     limits = c(floor(min(fig_data$GA)), 
                                ceiling(max(fig_data$GA)))) +
  scale_y_continuous(breaks = seq(floor(min(fig_data$GA)), 
                                  ceiling(max(fig_data$GA)), 
                                  by = 1),
                     limits = c(floor(min(fig_data$GA)), 
                                ceiling(max(fig_data$GA)))) + # breaks = seq(floor(min(fig_data$GA)), ceiling(max(fig_data$GA)), by = 1)
  scale_color_gradient(low = "blue", high = "red", limits = c(0, 7.29)) +
  theme_minimal() + 
  labs(title = "Deviation miRClock-GA from GA",
       subtitle = "Predicted GA vs Observed GA in Generation R",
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
    panel.grid.major = element_line(color = "grey88", linewidth = 0.5),
    text = element_text(family = "Times New Roman")
  )

png(paste0("./results/step2/plots/plots_deviations_GenR_lambda.min_", date, ".png"), width = 10, height = 5, units = "in", res = 800)
cowplot::plot_grid(miRClock.GA_deviations_lambda.min, 
                   ncol = 1, nrow = 1,
                   labels = c("A"))
dev.off()
png(paste0("./results/step2/plots/plots_deviations_GenR_lambda.1se_", date, ".png"), width = 10, height = 5, units = "in", res = 800)
cowplot::plot_grid(miRClock.GA_deviations_lambda.1se, 
                   ncol = 1, nrow = 1,
                   labels = c("A"))
dev.off()
# ==================================================================================================
# Add Gen3G results
# ==================================================================================================
system(paste0("convert -append ./results/step2/plots/plots_deviations_GenR_lambda.min_20_03_26.png ./results/Gen3G/plots_deviations_Gen3G_lambda.min_23_03_26.png ./results/step2/plots/plots_deviations_both_cohorts_lambda.min_", date, ".png"))
system(paste0("convert -append ./results/step2/plots/plots_deviations_GenR_lambda.1se_20_03_26.png ./results/Gen3G/plots_deviations_Gen3G_lambda.1se_23_03_26.png ./results/step2/plots/plots_deviations_both_cohorts_lambda.1se_", date, ".png"))
