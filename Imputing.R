# Clean console and environment
rm(list = ls())
cat("\014")

library("tidyverse")
library("mice")

# Date (for marking output file)
date <- format(Sys.Date(), '%d_%m_%y')

# ==================================================================================================
# Load data
# ==================================================================================================
datapath <- "/home/t.finke/miRClockGA/data"
data <- load(file.path(datapath, "data_pre_imputation_23_11_25.Rdata"))#imputation_data
cat("Loading data was successful \n")

method_RF_full <- make.method(impute_me, defaultMethod = "rf")
# Factors giving NAs
method_RF_full["DATERING"] <- "rf"
method_RF_full["array"] <- "rf"
method_RF_full["covariate_education"] <- "rf"
method_RF_full["covariate_smoking"] <- "rf"
method_RF_full["Sample_Plate_450k"] <- "rf"
method_RF_full["Sample_Plate_epic"] <- "rf"

# ==================================================================================================
# Imputation
# ==================================================================================================
start <- Sys.time()
cat("Started with imputation at \n")
print(start, quote = FALSE)

data_imputed_par <- futuremice(impute_me, method = method_RF_full, 
                               m = 100, maxit = 60, 
                               ntree = 10, 
                               rfPackage = "ranger",
                               n.core = 8, 
                               parallelseed = 123) #2025

end <- Sys.time() - start
cat("Done with imputation \n")
print(end, quote = FALSE)

# ==================================================================================================
# Saving output
# ==================================================================================================
save(data_imputed_par, method_RF_full,
     file = file.path(datapath, paste0("parallel_imputed_data_", date, "_RF.Rdata")))