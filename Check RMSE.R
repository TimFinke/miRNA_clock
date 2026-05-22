# dependencies
source("./Functions.R")
# data
load("./data/training_data_pooled_imp_05_12_25.Rdata")
load("./results/step2/output_predictions_&_benchmarks_imp_05_12_25.Rdata")
# descriptives
df_list$miRNA_data_test_seed_123$GESTBIR %>% describe(.)
df_list$miRNA_data_test_seed_123$GESTBIR
# make df
df <- cbind.data.frame(predictions$all_testing$`123_GESTBIR`,
                       predictions$all_testing$`123_lambda.min`,
                       predictions$all_testing$`123_lambda.1se`)

colnames(df) <- c("GA", "miRClock.GA_lambda.min", "miRClock.GA_lambda.1se")

df2 <- df
df3 <- df

df[df[, 1] < 37, ] %>% nrow()
df[df[, 1] > 41.571, ] %>% nrow()

for (i in 1:nrow(df2)) {
  if (df2[i, 1] < 37) {
    df2[i, ] <- NA
  }
}

for (i in 1:nrow(df3)) {
  if (df3[i, 1] < 37 | df3[i, 1] > 41.571) {
    df3[i, ] <- NA
  }
}

MSE <- c(mean((df$miRClock.GA_lambda.min - df$GA) ^ 2, na.rm = TRUE),
         mean((df2$miRClock.GA_lambda.min - df2$GA) ^ 2, na.rm = TRUE),
         mean((df3$miRClock.GA_lambda.min - df3$GA) ^ 2, na.rm = TRUE),
         mean((df$miRClock.GA_lambda.1se - df$GA) ^ 2, na.rm = TRUE),
         mean((df2$miRClock.GA_lambda.1se - df2$GA) ^ 2, na.rm = TRUE),
         mean((df3$miRClock.GA_lambda.1se - df3$GA) ^ 2, na.rm = TRUE))
RMSE <- c(sqrt(mean((df$miRClock.GA_lambda.min - df$GA) ^ 2, na.rm = TRUE)),
          sqrt(mean((df2$miRClock.GA_lambda.min - df2$GA) ^ 2, na.rm = TRUE)),
          sqrt(mean((df3$miRClock.GA_lambda.min - df3$GA) ^ 2, na.rm = TRUE)),
          sqrt(mean((df$miRClock.GA_lambda.1se - df$GA) ^ 2, na.rm = TRUE)),
          sqrt(mean((df2$miRClock.GA_lambda.1se - df2$GA) ^ 2, na.rm = TRUE)),
          sqrt(mean((df3$miRClock.GA_lambda.1se - df3$GA) ^ 2, na.rm = TRUE)))
cor <- c(cor(df$miRClock.GA_lambda.min, df$GA, use = "complete.obs"),
         cor(df2$miRClock.GA_lambda.min, df2$GA, use = "complete.obs"),
         cor(df3$miRClock.GA_lambda.min, df3$GA, use = "complete.obs"),
         cor(df$miRClock.GA_lambda.1se, df$GA, use = "complete.obs"),
         cor(df2$miRClock.GA_lambda.1se, df2$GA, use = "complete.obs"),
         cor(df3$miRClock.GA_lambda.1se, df3$GA, use = "complete.obs"))

check_RMSE <- tibble(
  "Subset" = c("GenR_full_min", "GenR_lowercap_min", "GenR_bothcap_min", "GenR_full_1se", "GenR_lowercap_1se", "GenR_bothcap_1se"),
  "MSE" = MSE %>% round(., 4),
  "RMSE" = RMSE %>% round(., 4),
  "Correlation" = cor %>% round(., 2),
  "Rsquared" = cor^2 
  )

save(check_RMSE,
     file = paste0("./results/step3/check_RMSE_", date, ".Rdata"))
