# Clean console and environment
rm(list = ls())
cat("\014")

# ==================================================================================================
# Load data
# ==================================================================================================
datapath <- "/home/t.finke/miRClockGA/"
cat(paste0("\n Data path is: ", datapath, " \n"))
source(file.path(datapath, "Functions.R"))

load(file.path(datapath, "./results/Input_PheWas_09_12_25.Rdata"))
cat("\n Loading data was successful \n")

phewas.allseeds <- list()

cat(paste0("\n Phewas results will be saved at ./results/step3/Phewas_SLURM_all_seeds_", date, ".Rdata \n"))
# ==================================================================================================
# Run analyses
# ==================================================================================================
for (seed in seeds) {
  start <- Sys.time()
  cat(paste0("\n Started with regression models for lambda.min at seed ", seed, " on train data \n"))
  print(start, quote = FALSE)
  phewas.train.lambda.min <- get_coefs_full(phen = outcomes, 
                                      imputed_data = imputed_data_miRClockGA.train, # imputed_data_miRClockGA.test or imputed_data_miRClockGA.train
                                      IDC_data = IDCs,
                                      test_or_train = "train",
                                      age_var = age_var,
                                      base_var = outcome,
                                      miR_var = "miRClockGA.lambda.min",
                                      seed = seed)
  
  end <- Sys.time() - start
  cat(paste0("\n Done with regression models for lambda.min at seed ", seed, " on train data \n"))
  print(end, quote = FALSE)
  
  start <- Sys.time()
  cat(paste0("\n Started with regression models for lambda.min at seed ", seed, " on test data \n"))
  print(start, quote = FALSE)
  phewas.test.lambda.min <- get_coefs_full(phen = outcomes, 
                                             imputed_data = imputed_data_miRClockGA.test, # imputed_data_miRClockGA.test or imputed_data_miRClockGA.train
                                             IDC_data = IDCs,
                                             test_or_train = "test",
                                             age_var = age_var,
                                             base_var = outcome,
                                             miR_var = "miRClockGA.lambda.min",
                                             seed = seed)
  
  end <- Sys.time() - start
  cat(paste0("\n Done with regression models for lambda.min at seed ", seed, " on test data \n"))
  print(end, quote = FALSE)
  
  start <- Sys.time()
  cat(paste0("\n Started with regression models for lambda.1se at seed ", seed, " on train data \n"))
  print(start, quote = FALSE)
  phewas.train.lambda.1se <- get_coefs_full(phen = outcomes, 
                                      imputed_data = imputed_data_miRClockGA.train,
                                      IDC_data = IDCs,
                                      test_or_train = "train",
                                      age_var = age_var,
                                      base_var = outcome,
                                      miR_var = "miRClockGA.lambda.1se",
                                      seed = seed)
  
  end <- Sys.time() - start
  cat(paste0("\n Done with regression models for lambda.1se at seed ", seed, " on train data \n"))
  print(end, quote = FALSE)
  
  start <- Sys.time()
  cat(paste0("\n Started with regression models for lambda.1se at seed ", seed, " on test data \n"))
  print(start, quote = FALSE)
  phewas.test.lambda.1se <- get_coefs_full(phen = outcomes, 
                                                   imputed_data = imputed_data_miRClockGA.test,
                                                   IDC_data = IDCs,
                                                   test_or_train = "test",
                                                   age_var = age_var,
                                                   base_var = outcome,
                                                   miR_var = "miRClockGA.lambda.1se",
                                                   seed = seed)
  
  end <- Sys.time() - start
  cat(paste0("\n Done with regression models for lambda.1se at seed ", seed, " on test data \n"))
  print(end, quote = FALSE)
  
  
  phewas.allseeds[[paste0("phewas.train_lambda.min_seed.", seed)]] <- phewas.train.lambda.min
  phewas.allseeds[[paste0("phewas.test_lambda.min_seed.", seed)]] <- phewas.test.lambda.min
  
  phewas.allseeds[[paste0("phewas.train_lambda.1se_seed.", seed)]] <- phewas.train.lambda.1se
  phewas.allseeds[[paste0("phewas.test_lambda.1se_seed.", seed)]] <- phewas.test.lambda.1se
  
  cat(paste0("\n Saved all Phewas results for seed ", seed, " \n"))
  }
# ==================================================================================================
# Saving output
# ==================================================================================================
save(phewas.allseeds,
     file = paste0("./results/step3/Phewas_SLURM_all_seeds_", date, ".Rdata"))
cat(paste0("\n Saved complete Phewas results at ./results/step3/Phewas_SLURM_all_seeds_", date, ".Rdata \n"))
