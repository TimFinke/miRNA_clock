# Packages
library("tidyverse")
library("openxlsx")
library("haven")
library("psych")
library("ggrepel")
library("mice")

# Step 2
library("glmnet")
library("glmnetUtils")
library("Metrics")

# Step 3
library("mitools")
library("broom")
library("poolr")
library("patchwork")
library("ggh4x")
#library("viridis") # install_github("sjmgarnier/viridis") 
# Create r-references
#knitr::write_bib(c(.packages(), "bookdown"), paste0("./r-references_", date, ".bib"))

# ==================================================================================================
# Pathways
# ==================================================================================================
# Create relevant directories
if(!dir.exists(file.path("./data/"))){
  dir.create(file.path("./data/"))
}
if(!dir.exists(file.path("./results/"))){
  dir.create(file.path("./results/"))
}
if(!dir.exists(file.path("./results/step1"))){
  dir.create(file.path("./results/step1"))
}
if(!dir.exists(file.path("./results/step1/plots/"))){
  dir.create(file.path("./results/step1/plots/"))
}
if(!dir.exists(file.path("./results/step2"))){
  dir.create(file.path("./results/step2"))
}
if(!dir.exists(file.path("./results/step2/plots/"))){
  dir.create(file.path("./results/step2/plots/"))
}
if(!dir.exists(file.path("./results/step3"))){
  dir.create(file.path("./results/step3"))
}
if(!dir.exists(file.path("./results/step3/plots/"))){
  dir.create(file.path("./results/step3/plots/"))
}
if(!dir.exists(file.path("./results/supplements"))){
  dir.create(file.path("./results/supplements"))
}
# ==================================================================================================
## Relevant variables and values
# ==================================================================================================
# Variables in step 1 & 2
variables <- c("GENDER", "Haemolysis","Concentration", "Plaat", 
               "Bcell", "CD4T", "Gran", "Mono", "NK", "nRBC")
outcome <- "GESTBIR"
#outcome_impdata <- "covariate_gestationalage" not relevant anymore, same name used in newly imputed data as in CC data
# Date for marking output file
date <- format(Sys.Date(), '%d_%m_%y')
seeds <- c(123, 132, 213, 231, 321,
           101, 111, 222, 333, 1234)
# Figure settings
colour_scheme <- c("grey65", "blue", "red") #viridis::viridis(4)
res <- 800
width <- 20
height <- 15
# ==================================================================================================
## Functions Step 1
# ==================================================================================================
# !%in%
"%!in%" <- function(x, y) {!("%in%"(x, y))}
# run GLM model on miRNA data, optional interaction terms
"run_glm" <- function(miRNA_data_inc_IDC, outcome, covariate_data, variables, 
                       alt_formula = FALSE, interaction_term = FALSE,
                       imputed_data = FALSE, imputed_dataset) {
  
  start_full_model <- Sys.time()
  
  miRNA_data <- miRNA_data_inc_IDC[, c(2:ncol(miRNA_data_inc_IDC))]
  
  results_df <- data.frame(
    miRNA = character(),
    Variable = character(),
    Coefficients = numeric(),
    SE = numeric(),
    P_values = numeric(),
    Z_score = numeric(),
    stringsAsFactors = FALSE
  )
  
  if (imputed_data == FALSE) {
    for (miRNA in colnames(miRNA_data)) {
      start <- Sys.time()
      covariate_data[[miRNA]] <- miRNA_data[[miRNA]]
      
      if (isTRUE(alt_formula)) {
        if (isTRUE(interaction_term)) {
          formula <- reformulate(termlabels = c(outcome,  paste(outcome, "GENDER", sep = ":"), variables), response = miRNA) 
        } else {
          formula <- reformulate(termlabels = c(outcome, variables), response = miRNA)
        }
      } else {
        if (isTRUE(interaction_term)) {
          formula <- reformulate(termlabels = c(miRNA, paste(miRNA, "GENDER", sep = ":"), variables), response = outcome) 
        } else {
          formula <- reformulate(termlabels = c(miRNA, variables), response = outcome)
        }
      }
      
      model <- glm(formula, data = covariate_data, family = gaussian(), na.action = na.exclude)
      summary_model <- summary(model)
      coefficients <- coef(summary_model)
      SE <- summary_model$coefficients[, 2]
      p_values <- summary_model$coefficients[, 4]
      
      results <- data.frame(
        miRNA = miRNA,
        Variable = rownames(coefficients),
        Coefficients = coefficients[, 1],
        SE = SE,
        P_values = p_values,
        Z_score = qnorm((p_values / 2), lower.tail = FALSE)
      )
      
      results_df <- rbind.data.frame(results_df, results)
      
      end <- Sys.time() - start
      cat("Done with loop for", miRNA, "\n")
      print(end, quote = FALSE)
    }
  } else if (imputed_data == TRUE) {
    
    if (inherits(imputed_dataset, "mids") == FALSE) {
      cat("Data is not an imputed dataset object (mids). \n")
      cat("Stopping the model, check if dataset or imputed_data-flag is correct. \n")
      break
    } else if (inherits(imputed_dataset, "mids") == TRUE) {
      cat("Data is an imputed dataset object (mids). \n")
      cat("Continuing merging miRNA expression data and imputed dataset and then running the glm for all imputed datasets. \n")
      
      # make sure order is the same
      order_impdata <- as.data.frame(imputed_dataset$data$IDC)
      colnames(order_impdata) <- "IDC"
      miRNA_data_ordered <- left_join(order_impdata, miRNA_data_inc_IDC, by = "IDC") # order on IDC in imputed dataset
      miRNA_data_ordered$IDC <- NULL # drop IDC variable prior to merging
      data_imputed_new <- mice:::cbind.mids(imputed_dataset, miRNA_data_ordered) # merging
      
      
      for (miRNA in colnames(miRNA_data)) {
        start <- Sys.time()
        #data_imputed_new[[miRNA]] <- miRNA_data[[miRNA]]
        
        if (isTRUE(alt_formula)) {
          if (isTRUE(interaction_term)) {
            formula <- paste(miRNA, "~", paste(c(outcome, paste(outcome, "GENDER", sep = ":"), variables), collapse = " + "))
          } else {
            formula <- paste(miRNA, "~", paste(c(outcome, variables), collapse = " + "))
          }
        } else {
          if (isTRUE(interaction_term)) {
            formula <- paste(outcome, "~", paste(c(miRNA, paste(miRNA, "GENDER", sep = ":"), variables), collapse = " + "))
          } else {
            formula <- paste(outcome, "~", paste(c(miRNA, variables), collapse = " + "))
          }
        }
        
        model_imputed <- with(data_imputed_new, glm(as.formula(formula), family = gaussian())) 
        pooled_miRNA_glm <- pool(model_imputed)
        summary_model <- summary(pooled_miRNA_glm)
        
        results <- data.frame(
          miRNA = rep(miRNA, length(summary_model$term)),
          Variable = as.character(summary_model$term),
          Coefficients = summary_model$estimate,
          SE = summary_model$std.error,
          P_values = summary_model$p.value,
          Z_score = qnorm((summary_model$p.value / 2), lower.tail = FALSE))
        
        results_df <- rbind.data.frame(results_df, results)
        
        end <- Sys.time() - start
        cat("Done with loop for", miRNA, "\n")
        print(end, quote = FALSE)
      }
      
    }
    
  }
  
  for (i in seq_len(nrow(results_df))) {
    if (results_df$Variable[i] %in% colnames(miRNA_data)) {
      results_df$Variable[i] <- "miRNA"
    }
  }
  
  end_full_model <- Sys.time() - start_full_model
  cat("Done with running the full model \n")
  print(end_full_model, quote = FALSE)
  
  
  return(results_df)
}

# Volcano plot
"plot_volcano" <- function(glm_results, variable_of_interest, top_n_labels = 10, plot_title = NULL) {
  # Filter for the selected variable
  glm_res_filtered <- glm_results %>% filter(Variable == variable_of_interest)
  
  # Classify significance and direction
  glm_res_filtered <- glm_res_filtered %>%
    mutate(Significance = case_when(
      Coefficients > 0 & FDR < 0.05 ~ "Upregulated",
      Coefficients < 0 & FDR < 0.05 ~ "Downregulated",
      TRUE ~ "Not significant"
    )) %>%
    mutate(Significance = factor(Significance, levels = c("Upregulated", "Not significant", "Downregulated")))
  
  # Select the top N most significant miRNAs (lowest FDR)
  top_miRNAs_pos <- glm_res_filtered %>%
    filter(., Significance == "Upregulated") %>%
    filter(FDR < 0.05) %>%
    arrange(FDR) %>%
    slice_head(n = top_n_labels) %>%
    arrange(desc(FDR))
  
  top_miRNAs_neg <- glm_res_filtered %>%
    filter(., Significance == "Downregulated") %>%
    filter(FDR < 0.05) %>%
    arrange(FDR) %>%
    slice_head(n = top_n_labels)
  
  # Set default title if not provided
  if (is.null(plot_title)) {
    plot_title <- paste("Volcano Plot:", variable_of_interest)
  }
  
  # Create volcano plot
  plot1 <- ggplot(glm_res_filtered, aes(x = Coefficients, y = -log10(FDR))) +
    geom_point(aes(color = Significance)) +
    scale_color_manual(name = "Significance", 
                       values = c("Upregulated" = "red", 
                                  "Downregulated" = "blue", 
                                  "Not significant" = "gray")) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray") +
    labs(title = plot_title,
         x = "Regression coefficient (B)", 
         y = "-Log10 FDR-corrected P value") +
    theme_minimal() +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5,
                                size = 22),
      axis.title = element_text(size = 15),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 12),
      text = element_text(family = "Times New Roman")
    ) + 
    geom_label_repel(data = rbind.data.frame(top_miRNAs_pos, top_miRNAs_neg), aes(label = miRNA),
                     size = 3, box.padding = 0.5, max.overlaps = Inf) +
    coord_flip()
  
  plot2 <- top_miRNAs_pos %>%
    mutate(
      CI_lower = Coefficients - (1.96 * SE),
      CI_upper = Coefficients + (1.96 * SE)
    ) %>%
    ggplot(., 
           aes(Coefficients, forcats::fct_inorder(miRNA))) +
    scale_color_manual(name = "Significance", 
                       values = c("Upregulated" = "red", 
                                  "Downregulated" = "blue", 
                                  "Not significant" = "gray")) +
    geom_point(aes(color = Significance),
               size = 2,
               show.legend = FALSE) +
    geom_linerange(aes(xmin = CI_lower, 
                       xmax = CI_upper,
                       color = Significance),
                   linewidth = 0.8,
                   show.legend = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
    xlim(min(glm_res_filtered$Coefficients) - (1.96 * max(glm_res_filtered$SE)), max(glm_res_filtered$Coefficients) + (1.96 * max(glm_res_filtered$SE))) +
    labs(title = "Coefficients top-10 Upregulated miRNAs",
         x = "Regression coefficient (B)", 
         y = "Upregulated miRNAs") +
    theme(
      plot.title = element_text(hjust = .5,
                                size = 22),
      axis.title = element_text(size = 15),
      text = element_text(family = "Times New Roman")
    ) +
    theme_minimal()
  
  plot3 <- top_miRNAs_neg %>%
    mutate(
      CI_lower = Coefficients - (1.96 * SE),
      CI_upper = Coefficients + (1.96 * SE)
    ) %>%
    ggplot(., 
           aes(Coefficients, forcats::fct_inorder(miRNA))) +
    scale_color_manual(name = "Significance", values = c("Upregulated" = "red", "Downregulated" = "blue", "Not significant" = "gray")) +
    geom_point(aes(color = Significance),
               size = 2,
               show.legend = FALSE) +
    geom_linerange(aes(xmin = CI_lower, 
                       xmax = CI_upper,
                       color = Significance),
                   linewidth = 0.8,
                   show.legend = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
    xlim(min(glm_res_filtered$Coefficients) - (1.96 * max(glm_res_filtered$SE)), max(glm_res_filtered$Coefficients) + (1.96 * max(glm_res_filtered$SE))) +
    labs(title = "Coefficients top-10 Downregulated miRNAs",
         x = "Regression coefficient (B)", 
         y = "Downregulated miRNAs") +
    theme(
      plot.title = element_text(hjust = .5, 
                                size = 22),
      axis.title = element_text(size = 15),
      text = element_text(family = "Times New Roman")
    ) +
    theme_minimal()  
  
  
  #left_col <- ggdraw() + draw_label("Gestational Age", fontface = "bold")
  right_col <- cowplot::plot_grid(plot2, 
                                  plot3, 
                                  nrow = 2, 
                                  labels = c("B", "C"))
  #plot_grid(title, bottom_row, flow_timeseries, nocol = 3, labels = c("", "", "C"),
  #          rel_heights = c(0.2, 1, 1))
  
  cowplot::plot_grid(plot1,
                     right_col,
                     rel_widths = c(2, 1),
                     ncol = 2,
                     #nrow = 2,
                     labels = c("A", ""))
}

# ==================================================================================================
## Functions Step 2
# ==================================================================================================
# Get residuals from GLM model for step 2
"get_res" <- function(miRNA_data_inc_IDC, covariate_data, variables, 
                       imputed_data = FALSE, imputed_dataset) {
  
  start_full_model <- Sys.time()
  
  miRNA_data_res <- miRNA_data_inc_IDC[, c(2:ncol(miRNA_data_inc_IDC))]  
  
  if (imputed_data == FALSE) {
    for (miRNA in colnames(miRNA_data_res)) {
      
      start <- Sys.time()
      
      covariate_data[[miRNA]] <- miRNA_data_res[[miRNA]]
      
      formula <- reformulate(termlabels = c(variables), response = miRNA)
      
      model <- glm(formula, data = covariate_data, family = gaussian(), na.action = na.exclude)
      
      miRNA_data_res[[miRNA]] <- residuals(model)
      
      end <- Sys.time() - start
      cat("Done with loop for", miRNA, "\n")
      print(end, quote = FALSE)
    }
  } else if (imputed_data == TRUE) {
    if (inherits(imputed_dataset, "mids") == FALSE) {
      cat("Data is not an imputed dataset object (mids). \n")
      cat("Stopping the model, check if dataset or imputed_data-flag is correct. \n")
      break
      
    } else if (inherits(imputed_dataset, "mids") == TRUE) {
      cat("Data is an imputed dataset object (mids). \n")
      cat("Continuing merging miRNA expression data and imputed dataset and then running the glm for all imputed datasets. \n")
      
      # make sure order is the same
      order_impdata <- as.data.frame(imputed_dataset$data$IDC)
      colnames(order_impdata) <- "IDC"
      miRNA_data_ordered <- left_join(order_impdata, miRNA_data_inc_IDC, by = "IDC") # order on IDC in imputed dataset
      miRNA_data_ordered$IDC <- NULL # drop IDC variable prior to merging
      data_imputed_new <- mice:::cbind.mids(imputed_dataset, miRNA_data_ordered) # merging
      
      for (miRNA in colnames(miRNA_data_res)) {
        start <- Sys.time()
        #data_imputed_new[[miRNA]] <- miRNA_data_res[[miRNA]]
        
        formula <- paste(miRNA, "~", paste(c(variables), collapse = " + "))
        
        model_imputed <- with(data_imputed_new, glm(as.formula(formula), family = gaussian())) 
        
        # get residuals for all imputations
        RS <- NULL
        
        for(i in 1:data_imputed_new$m) {
          RS <- rbind.data.frame(RS,  residuals(model_imputed$analyses[[i]]))
        }
        
        #rownames(RS) <- rownames(miRNA_data_res)
        RS_mean <- RS %>% colMeans(.) %>% as.data.frame() # pooling residuals over all imputations
        colnames(RS_mean) <- miRNA
        rownames(RS_mean) <- rownames(miRNA_data_res)
        miRNA_data_res[[miRNA]] <- RS_mean[[miRNA]]
        
        end <- Sys.time() - start
        cat("Done with loop for", miRNA, "\n")
        print(end, quote = FALSE)
      }
    }
  }
  end_full_model <- Sys.time() - start_full_model
  cat("Done with running the full model \n")
  print(end_full_model, quote = FALSE)
  
  return(miRNA_data_res)
  
}

# Sanity check: comparing results step 1 with miRNAs in the current models
"compare_coefs" <- function(training_model, s = c("lambda.min", "lamda.1se")) {
  
  coef_training_model <- as.data.frame(as.matrix(coef(training_model$modlist[[11]], s = s))) # coef(training_model, 1)
  coef_training_model$miRNA <- gsub(".", "-", rownames(coef_training_model), fixed = TRUE)
  colnames(coef_training_model)[1] <- "Coefficients_train"
  coef_training_model <- coef_training_model[-1, c(2,1)]
  
  # join df with results step 1
  coef_training_model <- left_join(coef_training_model, step1_results_imp, by = "miRNA")
  coef_training_model$Coefficients_train <- ifelse(coef_training_model$Coefficients_train == 0, NA, coef_training_model$Coefficients_train)
  
  # output
  N_miRNAs_in_model <- coef_training_model %>% filter(., Coefficients_train > 0 | Coefficients_train < 0) %>% nrow()
  corr_common_miRNAs <- cor(coef_training_model$Coefficients_train, coef_training_model$Coefficients, use = "complete.obs")
  
  coef_train_model_common <- coef_training_model %>% filter(., !is.na(Coefficients_train) & FDR <= .05)
  
  # save output
  output <- list()
  
  output$N_miRNAs_in_model <- N_miRNAs_in_model #[[paste0("N_miRNAs_in_model")]]
  output[[paste0("corr_common_miRNAs")]] <- corr_common_miRNAs
  output[[paste0("coef_train_model_common")]] <- coef_train_model_common
  output[[paste0("coef_train_model_all")]] <- coef_training_model
  
  cat(paste0("This model (based on ", s, " of ", round(training_model$modlist[[11]][[s]], 5), ") has"), N_miRNAs_in_model, "miRNAs in it, of which", 
      nrow(coef_train_model_common), paste0("(", round(nrow(coef_train_model_common)/N_miRNAs_in_model * 100, 1), "%)"), 
      "survive multiple testing correction in the results of Step 1. \n",
      "The correlation between coefficients of common miRNAs is", round(corr_common_miRNAs, 3), "\n")
  
  return(output)
}

# Predictions all training and test sets
"make_predictions" <- function(model_fit,
                               train_data, 
                               test_data,
                               alpha = 1, 
                               lambda = c("lambda.min", "lambda.1se")) {
  
  prediction_train_data <- predict(model_fit,
                                   newdata = train_data,
                                   alpha = alpha,
                                   s = model_fit$modlist[[11]][[lambda]])
  
  prediction_test_data <- predict(model_fit,
                                  newdata = test_data,
                                  alpha = alpha,
                                  s = model_fit$modlist[[11]][[lambda]])
  output <- list()
  
  output[[paste0("prediction_train_data")]] <- prediction_train_data
  output[[paste0("prediction_test_data")]] <- prediction_test_data
  
  return(output)
}
# ==================================================================================================
## Functions Step 3
# ==================================================================================================
# Get R2 miRClock-GA models & baseline(s)
"get_coefs_full" <- function(phen, 
                             imputed_data, 
                             IDC_data,
                             test_or_train = c("train", "test"),
                             age_var, base_var, 
                             miR_var, seed,
                             DNAm_var = NA) {
  
  # Start timer
  start_full_model <- Sys.time()
  cat(paste0("\n Model started at: \n"))
  print(start_full_model, quote = FALSE)
  
  ### Subset data to fit the right seed
  long_data <- complete(imputed_data, action = "long", include = TRUE) # imputed_data_miRClockGA.test
  
  imputed_data_seed <- long_data %>% 
    group_by(.imp) %>%
    filter(., IDC %in% IDC_data[[paste0(test_or_train, "_", seed)]][["IDC"]]) %>% # IDCs$test_123$IDC
    ungroup() %>% 
    as.data.frame()
  
  imputed_data_seed <- as.mids(imputed_data_seed)
  
  cat(paste0("\n The ", test_or_train, " set seed was set using seed ", seed, "\n"))
  
  ### Define output
  cols <- c("outcome",
            "R2_cov", "F_cov", "P_cov",
            
            "R2_GA", "F_GA", "P_GA",
            
            "R2_miR.raw", "F_miR.raw", "P_miR.raw",
            "R2_miR.res", "F_miR.res", "P_miR.res",
            
            "R2_Bohlin.raw", "F_Bohlin.raw", "P_Bohlin.raw",
            "R2_Bohlin.res", "F_Bohlin.res", "P_Bohlin.res",
            
            "R2_Knight.raw", "F_Knight.raw", "P_Knight.raw",
            "R2_Knight.res", "F_Knight.res", "P_Knight.res",
            
            "R2_Haftorn.raw", "F_Haftorn.raw", "P_Haftorn.raw",
            "R2_Haftorn.res", "F_Haftorn.res", "P_Haftorn.res",

            "N")
  
  output_total <- list()
  
  output <- as.data.frame(matrix(NA, nrow = length(phen), ncol =  length(cols)))
  output_ext <- as.data.frame(matrix(NA, nrow =  length(phen), ncol =  length(cols)))
  
  colnames(output) <- cols
  colnames(output_ext) <- cols
  
  # Define clock variables
  miR_var.raw <- paste0(miR_var, "_", seed) # miRClockGA.lambda.min_123
  miR_var.diff <- paste0(miR_var, ".diff_", seed) # miRClockGA.lambda.min
  miR_var.res <- paste0(miR_var, ".res_", seed)
  
  cat(paste0("\n Raw miRClockGA is set as: ", miR_var.raw, "\n"))
  cat(paste0("\n Difference miRClockGA is set as: ", miR_var.diff, "\n"))
  cat(paste0("\n Residual miRClockGA is set as: ", miR_var.res, "\n"))
  
  for (i in 1:length(phen)) {  
    
    outcome_var <- phen[i]
    age_var_name <- age_var[i]
    
    start <- Sys.time()
    cat(paste0("\n Running models for ", outcome_var, "\n", ""))
    cat(paste0("Started running model ", i, " out of ", length(phen), " at: \n"))
    print(start, quote = FALSE)
    
    tryCatch({
      
      ### Setting formulas
      if (is.na(age_var_name)) {
        
        ### regular models
        # covariate model
        form0 <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC")
        # GA / raw clock model
        form1_GA <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ")")
        form1_miR.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", miR_var.raw, ")")
        form1_Bohlin.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", "Bohlin.raw", ")")
        form1_Knight.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", "Knight.raw", ")")
        form1_Haftorn.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", "Haftorn.raw", ")")
        # Residual clock models for additional R2 on top of GA model
        form2_miR.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ") + (", miR_var.res,")")
        form2_Bohlin.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ") + (", "Bohlin.res",")")
        form2_Knight.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ") + (", "Knight.res",")")
        form2_Haftorn.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ") + (", "Haftorn.res",")")
        # Difference clock models for additional R2 on top of GA model
        form2_miR.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ") + (", miR_var.diff,")")
        form2_Bohlin.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ") + (", "Bohlin.diff",")")
        form2_Knight.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ") + (", "Knight.diff",")")
        form2_Haftorn.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + (", base_var, ") + (", "Haftorn.diff",")")
        
        ### extended models
        # covariate model
        form0_ext <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi")
        # GA / raw clock model
        form1_ext_GA <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ")")
        form1_ext_miR.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", miR_var.raw, ")")
        form1_ext_Bohlin.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", "Bohlin.raw", ")")
        form1_ext_Knight.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", "Knight.raw", ")")
        form1_ext_Haftorn.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", "Haftorn.raw", ")")
        # Residual clock models for additional R2 on top of GA model
        form2_ext_miR.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ") + (", miR_var.res,")")
        form2_ext_Bohlin.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ") + (", "Bohlin.res",")")
        form2_ext_Knight.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ") + (", "Knight.res",")")
        form2_ext_Haftorn.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ") + (", "Haftorn.res",")")
        # Difference clock models for additional R2 on top of GA model
        form2_ext_miR.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ") + (", miR_var.diff,")")
        form2_ext_Bohlin.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ") + (", "Bohlin.diff",")")
        form2_ext_Knight.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ") + (", "Knight.diff",")")
        form2_ext_Haftorn.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + (", base_var, ") + (", "Haftorn.diff",")")
        
      } else if (!is.na(age_var_name)){
        
        ### regular models
        # covariate model
        form0 <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name)
        # GA / raw clock model
        form1_GA <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ")")
        form1_miR.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", miR_var.raw, ")")
        form1_Bohlin.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", "Bohlin.raw", ")")
        form1_Knight.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", "Knight.raw", ")")
        form1_Haftorn.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", "Haftorn.raw", ")")
        # Residual clock models for additional R2 on top of GA model
        form2_miR.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ") + (", miR_var.res,")")
        form2_Bohlin.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ") + (", "Bohlin.res",")")
        form2_Knight.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ") + (", "Knight.res",")")
        form2_Haftorn.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ") + (", "Haftorn.res",")")
        # Difference clock models for additional R2 on top of GA model
        form2_miR.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ") + (", miR_var.diff,")")
        form2_Bohlin.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ") + (", "Bohlin.diff",")")
        form2_Knight.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ") + (", "Knight.diff",")")
        form2_Haftorn.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + ", age_var_name, " + (", base_var, ") + (", "Haftorn.diff",")")
        
        ### extended models
        # covariate model
        form0_ext <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name)
        # GA / raw clock model
        form1_ext_GA <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ")")
        form1_ext_miR.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", miR_var.raw, ")")
        form1_ext_Bohlin.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", "Bohlin.raw", ")")
        form1_ext_Knight.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", "Knight.raw", ")")
        form1_ext_Haftorn.raw <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", "Haftorn.raw", ")")
        # Residual clock models for additional R2 on top of GA model
        form2_ext_miR.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ") + (", miR_var.res,")")
        form2_ext_Bohlin.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ") + (", "Bohlin.res",")")
        form2_ext_Knight.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ") + (", "Knight.res",")")
        form2_ext_Haftorn.res <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ") + (", "Haftorn.res",")")
        # Difference clock models for additional R2 on top of GA model
        form2_ext_miR.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ") + (", miR_var.diff,")")
        form2_ext_Bohlin.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ") + (", "Bohlin.diff",")")
        form2_ext_Knight.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ") + (", "Knight.diff",")")
        form2_ext_Haftorn.diff <- paste0(outcome_var, " ~ GENDER + Haemolysis + Concentration + Plaat + Bcell + CD4T + Gran + NK  + Mono  + nRBC + covariate_smoking + maternal_age + covariate_education + covariate_maternal_bmi + ", age_var_name, " + (", base_var, ") + (", "Haftorn.diff",")")
        
      }

      # Null model
      mod0_0 <- with(imputed_data_seed, exp = lm(as.formula(paste(outcome_var, "~ 1")), na.action = na.exclude))
      ### Regular models
      ## Running pooled regressions
      # Covariate model
      mod0 <- with(imputed_data_seed, exp = lm(as.formula(form0), na.action = na.exclude))
      # GA / raw clock model
      mod1_GA <- with(imputed_data_seed, exp = lm(as.formula(form1_GA), na.action = na.exclude))
      mod1_miR.raw <- with(imputed_data_seed, exp = lm(as.formula(form1_miR.raw), na.action = na.exclude))
      mod1_Bohlin.raw <- with(imputed_data_seed, exp = lm(as.formula(form1_Bohlin.raw), na.action = na.exclude))
      mod1_Knight.raw <- with(imputed_data_seed, exp = lm(as.formula(form1_Knight.raw), na.action = na.exclude))
      mod1_Haftorn.raw <- with(imputed_data_seed, exp = lm(as.formula(form1_Haftorn.raw), na.action = na.exclude))
      # Residual clock models for additional R2 on top of GA model
      mod2_miR.res <- with(imputed_data_seed, exp = lm(as.formula(form2_miR.res), na.action = na.exclude))
      mod2_Bohlin.res <- with(imputed_data_seed, exp = lm(as.formula(form2_Bohlin.res), na.action = na.exclude))
      mod2_Knight.res <- with(imputed_data_seed, exp = lm(as.formula(form2_Knight.res), na.action = na.exclude))
      mod2_Haftorn.res <- with(imputed_data_seed, exp = lm(as.formula(form2_Haftorn.res), na.action = na.exclude))
      # Difference clock models for additional R2 on top of GA model
      mod2_miR.diff <- with(imputed_data_seed, exp = lm(as.formula(form2_miR.diff), na.action = na.exclude))
      mod2_Bohlin.diff <- with(imputed_data_seed, exp = lm(as.formula(form2_Bohlin.diff), na.action = na.exclude))
      mod2_Knight.diff <- with(imputed_data_seed, exp = lm(as.formula(form2_Knight.diff), na.action = na.exclude))
      mod2_Haftorn.diff <- with(imputed_data_seed, exp = lm(as.formula(form2_Haftorn.diff), na.action = na.exclude))
      ## Saving models
      # Covariate model
      output_total[[paste0(outcome_var, "_", "mod0")]] <- mod0 %>% pool(.) %>% summary(.)
      # GA / raw clock model
      output_total[[paste0(outcome_var, "_", "mod1_GA")]] <- mod1_GA %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod1_miR.raw")]] <- mod1_miR.raw %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod1_Bohlin.raw")]] <- mod1_Bohlin.raw %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod1_Knight.raw")]] <- mod1_Knight.raw %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod1_Haftorn.raw")]] <- mod1_Haftorn.raw %>% pool(.) %>% summary(.)
      # Residual clock models for additional R2 on top of GA model
      output_total[[paste0(outcome_var, "_", "mod2_miR.res")]] <- mod2_miR.res %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_Bohlin.res")]] <- mod2_Bohlin.res %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_Knight.res")]] <- mod2_Knight.res %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_Haftorn.res")]] <- mod2_Haftorn.res %>% pool(.) %>% summary(.)
      # Difference clock models for additional R2 on top of GA model
      output_total[[paste0(outcome_var, "_", "mod2_miR.diff")]] <- mod2_miR.diff %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_Bohlin.diff")]] <- mod2_Bohlin.diff %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_Knight.diff")]] <- mod2_Knight.diff %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_Haftorn.diff")]] <- mod2_Haftorn.diff %>% pool(.) %>% summary(.)
      
      cat(paste0("\n Linear models ran for regular models \n"))
      
      ### extended models
      ## Running pooled regressions
      # Covariate model
      mod0_ext <- with(imputed_data_seed, exp = lm(as.formula(form0_ext), na.action = na.exclude))
      # GA / raw clock model
      mod1_ext_GA <- with(imputed_data_seed, exp = lm(as.formula(form1_ext_GA), na.action = na.exclude))
      mod1_ext_miR.raw <- with(imputed_data_seed, exp = lm(as.formula(form1_ext_miR.raw), na.action = na.exclude))
      mod1_ext_Bohlin.raw <- with(imputed_data_seed, exp = lm(as.formula(form1_ext_Bohlin.raw), na.action = na.exclude))
      mod1_ext_Knight.raw <- with(imputed_data_seed, exp = lm(as.formula(form1_ext_Knight.raw), na.action = na.exclude))
      mod1_ext_Haftorn.raw <- with(imputed_data_seed, exp = lm(as.formula(form1_ext_Haftorn.raw), na.action = na.exclude))
      # Residual clock models for additional R2 on top of GA model
      mod2_ext_miR.res <- with(imputed_data_seed, exp = lm(as.formula(form2_ext_miR.res), na.action = na.exclude))
      mod2_ext_Bohlin.res <- with(imputed_data_seed, exp = lm(as.formula(form2_ext_Bohlin.res), na.action = na.exclude))
      mod2_ext_Knight.res <- with(imputed_data_seed, exp = lm(as.formula(form2_ext_Knight.res), na.action = na.exclude))
      mod2_ext_Haftorn.res <- with(imputed_data_seed, exp = lm(as.formula(form2_ext_Haftorn.res), na.action = na.exclude))
      # Difference clock models for additional R2 on top of GA model
      mod2_ext_miR.diff <- with(imputed_data_seed, exp = lm(as.formula(form2_ext_miR.diff), na.action = na.exclude))
      mod2_ext_Bohlin.diff <- with(imputed_data_seed, exp = lm(as.formula(form2_ext_Bohlin.diff), na.action = na.exclude))
      mod2_ext_Knight.diff <- with(imputed_data_seed, exp = lm(as.formula(form2_ext_Knight.diff), na.action = na.exclude))
      mod2_ext_Haftorn.diff <- with(imputed_data_seed, exp = lm(as.formula(form2_ext_Haftorn.diff), na.action = na.exclude))
      ## Saving models
      # Covariate model
      output_total[[paste0(outcome_var, "_", "mod0_ext")]] <- mod0_ext %>% pool(.) %>% summary(.)
      # GA / raw clock model
      output_total[[paste0(outcome_var, "_", "mod1_ext_GA")]] <- mod1_ext_GA %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod1_ext_miR.raw")]] <- mod1_ext_miR.raw %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod1_ext_Bohlin.raw")]] <- mod1_ext_Bohlin.raw %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod1_ext_Knight.raw")]] <- mod1_ext_Knight.raw %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod1_ext_Haftorn.raw")]] <- mod1_ext_Haftorn.raw %>% pool(.) %>% summary(.)
      # Residual clock models for additional R2 on top of GA model
      output_total[[paste0(outcome_var, "_", "mod2_ext_miR.res")]] <- mod2_ext_miR.res %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_ext_Bohlin.res")]] <- mod2_ext_Bohlin.res %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_ext_Knight.res")]] <- mod2_ext_Knight.res %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_ext_Haftorn.res")]] <- mod2_ext_Haftorn.res %>% pool(.) %>% summary(.)
      # Difference clock models for additional R2 on top of GA model
      output_total[[paste0(outcome_var, "_", "mod2_ext_miR.diff")]] <- mod2_ext_miR.diff %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_ext_Bohlin.diff")]] <- mod2_ext_Bohlin.diff %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_ext_Knight.diff")]] <- mod2_ext_Knight.diff %>% pool(.) %>% summary(.)
      output_total[[paste0(outcome_var, "_", "mod2_ext_Haftorn.diff")]] <- mod2_ext_Haftorn.diff %>% pool(.) %>% summary(.)
      
      cat(paste0("\n Linear models ran for extended models \n"))
      
      ### Calculate pooled R-squared regular models
      # R2 Covariate model
      r2_mod0 <- pool.r.squared(mod0)[1] 
      # R2 GA / raw clock model      
      r2_mod1_GA <- pool.r.squared(mod1_GA)[1]
      r2_mod1_miR.raw <- pool.r.squared(mod1_miR.raw)[1]
      r2_mod1_Bohlin.raw <- pool.r.squared(mod1_Bohlin.raw)[1]
      r2_mod1_Knight.raw <- pool.r.squared(mod1_Knight.raw)[1]
      r2_mod1_Haftorn.raw <- pool.r.squared(mod1_Haftorn.raw)[1]
      # R2 Residual clock models
      r2_mod2_miR.res <- pool.r.squared(mod2_miR.res)[1]
      r2_mod2_Bohlin.res <- pool.r.squared(mod2_Bohlin.res)[1]
      r2_mod2_Knight.res <- pool.r.squared(mod2_Knight.res)[1]
      r2_mod2_Haftorn.res <- pool.r.squared(mod2_Haftorn.res)[1]
      # Additional R2 Residual clock models
      #r2_add_mod2_miR.res <- r2_mod2_miR.res - r2_mod1_GA
      #r2_add_mod2_Bohlin.res <- r2_mod2_Bohlin.res - r2_mod1_GA
      #r2_add_mod2_Knight.res <- r2_mod2_Knight.res - r2_mod1_GA
      #r2_add_mod2_Haftorn.res <- r2_mod2_Haftorn.res - r2_mod1_GA
      # R2 Difference clock models
      r2_mod2_miR.diff <- pool.r.squared(mod2_miR.diff)[1]
      r2_mod2_Bohlin.diff <- pool.r.squared(mod2_Bohlin.diff)[1]
      r2_mod2_Knight.diff <- pool.r.squared(mod2_Knight.diff)[1]
      r2_mod2_Haftorn.diff <- pool.r.squared(mod2_Haftorn.diff)[1]
      # Additional R2 Residual clock models
      #r2_add_mod2_miR.diff <- r2_mod2_miR.diff - r2_mod1_GA
      #r2_add_mod2_Bohlin.diff <- r2_mod2_Bohlin.diff - r2_mod1_GA
      #r2_add_mod2_Knight.diff <- r2_mod2_Knight.diff - r2_mod1_GA
      #r2_add_mod2_Haftorn.diff <- r2_mod2_Haftorn.diff - r2_mod1_GA
      
      cat(paste0("\n Pooled R-squared calculated for regular models \n"))
      
      ### Calculate pooled R-squared extended models
      # R2 Covariate model
      r2_mod0_ext <- pool.r.squared(mod0_ext)[1] 
      # R2 GA / raw clock model      
      r2_mod1_ext_GA <- pool.r.squared(mod1_ext_GA)[1]
      r2_mod1_ext_miR.raw <- pool.r.squared(mod1_ext_miR.raw)[1]
      r2_mod1_ext_Bohlin.raw <- pool.r.squared(mod1_ext_Bohlin.raw)[1]
      r2_mod1_ext_Knight.raw <- pool.r.squared(mod1_ext_Knight.raw)[1]
      r2_mod1_ext_Haftorn.raw <- pool.r.squared(mod1_ext_Haftorn.raw)[1]
      # R2 Residual clock models
      r2_mod2_ext_miR.res <- pool.r.squared(mod2_ext_miR.res)[1]
      r2_mod2_ext_Bohlin.res <- pool.r.squared(mod2_ext_Bohlin.res)[1]
      r2_mod2_ext_Knight.res <- pool.r.squared(mod2_ext_Knight.res)[1]
      r2_mod2_ext_Haftorn.res <- pool.r.squared(mod2_ext_Haftorn.res)[1]
      # Additional R2 Residual clock models
      #r2_add_mod2_ext_miR.res <- r2_mod2_ext_miR.res - r2_mod1_ext_GA
      #r2_add_mod2_ext_Bohlin.res <- r2_mod2_ext_Bohlin.res - r2_mod1_ext_GA
      #r2_add_mod2_ext_Knight.res <- r2_mod2_ext_Knight.res - r2_mod1_ext_GA
      #r2_add_mod2_ext_Haftorn.res <- r2_mod2_ext_Haftorn.res - r2_mod1_ext_GA
      # R2 Difference clock models
      r2_mod2_ext_miR.diff <- pool.r.squared(mod2_ext_miR.diff)[1]
      r2_mod2_ext_Bohlin.diff <- pool.r.squared(mod2_ext_Bohlin.diff)[1]
      r2_mod2_ext_Knight.diff <- pool.r.squared(mod2_ext_Knight.diff)[1]
      r2_mod2_ext_Haftorn.diff <- pool.r.squared(mod2_ext_Haftorn.diff)[1]
      # Additional R2 Residual clock models
      #r2_add_mod2_ext_miR.diff <- r2_mod2_ext_miR.diff - r2_mod1_ext_GA
      #r2_add_mod2_ext_Bohlin.diff <- r2_mod2_ext_Bohlin.diff - r2_mod1_ext_GA
      #r2_add_mod2_ext_Knight.diff <- r2_mod2_ext_Knight.diff - r2_mod1_ext_GA
      #r2_add_mod2_ext_Haftorn.diff <- r2_mod2_ext_Haftorn.diff - r2_mod1_ext_GA

      cat(paste0("\n Pooled R-squared calculated for extended models \n"))
      
      # R2 of regular models
      output[i, 1] <- outcome_var
      
      output[i, 2] <- r2_mod0 # R2 covariate model 
      output[i, 5] <- r2_mod1_GA # R2 GA model 
      
      output[i, 8] <- r2_mod1_miR.raw # R2 miRClock-GA raw model 
      output[i, 11] <- r2_mod2_miR.res # R2 miRClock-GA residual model
      
      output[i, 14] <- r2_mod1_Bohlin.raw # R2 DNAmClock-GA Bohlin raw model
      output[i, 17] <- r2_mod2_Bohlin.res # R2 DNAmClock-GA Bohlin residual model
      
      output[i, 20] <- r2_mod1_Knight.raw # R2 DNAmClock-GA Knight raw model
      output[i, 23] <- r2_mod2_Knight.res # R2 DNAmClock-GA Knight residual model
      
      output[i, 26] <- r2_mod1_Haftorn.raw # R2 DNAmClock-GA Haftorn raw model
      output[i, 29] <- r2_mod2_Haftorn.res # R2 DNAmClock-GA Haftorn residual model
      
      # R2 of extended models
      output_ext[i, 1] <- outcome_var
      
      output_ext[i, 2] <- r2_mod0_ext # R2 covariate model 
      output_ext[i, 5] <- r2_mod1_ext_GA # R2 GA model 
      
      output_ext[i, 8] <- r2_mod1_ext_miR.raw # R2 miRClock-GA raw model 
      output_ext[i, 11] <- r2_mod2_ext_miR.res # R2 miRClock-GA residual model
      
      output_ext[i, 14] <- r2_mod1_ext_Bohlin.raw # R2 DNAmClock-GA Bohlin raw model
      output_ext[i, 17] <- r2_mod2_ext_Bohlin.res # R2 DNAmClock-GA Bohlin residual model
      
      output_ext[i, 20] <- r2_mod1_ext_Knight.raw # R2 DNAmClock-GA Knight raw model
      output_ext[i, 23] <- r2_mod2_ext_Knight.res # R2 DNAmClock-GA Knight residual model
      
      output_ext[i, 26] <- r2_mod1_ext_Haftorn.raw # R2 DNAmClock-GA Haftorn raw model
      output_ext[i, 29] <- r2_mod2_ext_Haftorn.res # R2 DNAmClock-GA Haftorn residual model

      ### Likelihood ratio tests (approximation; can also use D3 method from miceadds)
      ## Regular models
      test0 <- tryCatch(D1(mod0, mod0_0), error = function(e) NA)
      
      test1_GA <- tryCatch(D1(mod1_GA, mod0), error = function(e) NA)
      test1_miR.raw <- tryCatch(D1(mod1_miR.raw, mod0), error = function(e) NA)
      test1_Bohlin.raw <- tryCatch(D1(mod1_Bohlin.raw, mod0), error = function(e) NA)
      test1_Knight.raw <- tryCatch(D1(mod1_Knight.raw, mod0), error = function(e) NA)
      test1_Haftorn.raw <- tryCatch(D1(mod1_Haftorn.raw, mod0), error = function(e) NA)
      
      test2_miR.res <- tryCatch(D1(mod2_miR.res, mod1_GA), error = function(e) NA)
      test2_Bohlin.res <- tryCatch(D1(mod2_Bohlin.res, mod1_GA), error = function(e) NA)
      test2_Knight.res <- tryCatch(D1(mod2_Knight.res, mod1_GA), error = function(e) NA)
      test2_Haftorn.res <- tryCatch(D1(mod2_Haftorn.res, mod1_GA), error = function(e) NA)
      
      cat(paste0("\n Likelihood ratio tests for regular models done \n"))
      
      ## Extended models
      test0_ext <- tryCatch(D1(mod0_ext, mod0_0), error = function(e) NA)
      
      test1_ext_GA <- tryCatch(D1(mod1_ext_GA, mod0), error = function(e) NA)
      test1_ext_miR.raw <- tryCatch(D1(mod1_ext_miR.raw, mod0), error = function(e) NA)
      test1_ext_Bohlin.raw <- tryCatch(D1(mod1_ext_Bohlin.raw, mod0), error = function(e) NA)
      test1_ext_Knight.raw <- tryCatch(D1(mod1_ext_Knight.raw, mod0), error = function(e) NA)
      test1_ext_Haftorn.raw <- tryCatch(D1(mod1_ext_Haftorn.raw, mod0), error = function(e) NA)
      
      test2_ext_miR.res <- tryCatch(D1(mod2_ext_miR.res, mod1_ext_GA), error = function(e) NA)
      test2_ext_Bohlin.res <- tryCatch(D1(mod2_ext_Bohlin.res, mod1_ext_GA), error = function(e) NA)
      test2_ext_Knight.res <- tryCatch(D1(mod2_ext_Knight.res, mod1_ext_GA), error = function(e) NA)
      test2_ext_Haftorn.res <- tryCatch(D1(mod2_ext_Haftorn.res, mod1_ext_GA), error = function(e) NA)
      
      cat(paste0("\n Likelihood ratio tests for extended models done \n"))
      
      # Store F and p-values if test succeeded
      # regular models
      if (!is.na(test0[1])) {
        output[i, 3] <- test0$result[1]
        output[i, 4] <- test0$result[4]
      }
      if (!is.na(test1_GA[1])) {
        output[i, 6] <- test1_GA$result[1]
        output[i, 7] <- test1_GA$result[4]
      }
      if (!is.na(test1_miR.raw[1])) {
        output[i, 9] <- test1_miR.raw$result[1]
        output[i, 10] <- test1_miR.raw$result[4]
      }
      if (!is.na(test2_miR.res[1])) {
        output[i, 12] <- test2_miR.res$result[1]
        output[i, 13] <- test2_miR.res$result[4]
      }
      if (!is.na(test1_Bohlin.raw[1])) {
        output[i, 15] <- test1_Bohlin.raw$result[1]
        output[i, 16] <- test1_Bohlin.raw$result[4]
      }
      if (!is.na(test2_Bohlin.res[1])) {
        output[i, 18] <- test2_Bohlin.res$result[1]
        output[i, 19] <- test2_Bohlin.res$result[4]
      }
      if (!is.na(test1_Knight.raw[1])) {
        output[i, 21] <- test1_Knight.raw$result[1]
        output[i, 22] <- test1_Knight.raw$result[4]
      }
      if (!is.na(test2_Knight.res[1])) {
        output[i, 24] <- test2_Knight.res$result[1]
        output[i, 25] <- test2_Knight.res$result[4]
      }
      if (!is.na(test1_Haftorn.raw[1])) {
        output[i, 27] <- test1_Haftorn.raw$result[1]
        output[i, 28] <- test1_Haftorn.raw$result[4]
      }
      if (!is.na(test2_Haftorn.res[1])) {
        output[i, 30] <- test2_Haftorn.res$result[1]
        output[i, 31] <- test2_Haftorn.res$result[4]
      }
      output[i, ncol(output)] <- 678 #nrow(complete(imputed_data, 1))  # sample size
      
      # extended models
      if (!is.na(test0_ext[1])) {
        output_ext[i, 3] <- test0_ext$result[1]
        output_ext[i, 4] <- test0_ext$result[4]
      }
      if (!is.na(test1_ext_GA[1])) {
        output_ext[i, 6] <- test1_ext_GA$result[1]
        output_ext[i, 7] <- test1_ext_GA$result[4]
      }
      if (!is.na(test1_ext_miR.raw[1])) {
        output_ext[i, 9] <- test1_ext_miR.raw$result[1]
        output_ext[i, 10] <- test1_ext_miR.raw$result[4]
      }
      if (!is.na(test2_ext_miR.res[1])) {
        output_ext[i, 12] <- test2_ext_miR.res$result[1]
        output_ext[i, 13] <- test2_ext_miR.res$result[4]
      }
      if (!is.na(test1_ext_Bohlin.raw[1])) {
        output_ext[i, 15] <- test1_ext_Bohlin.raw$result[1]
        output_ext[i, 16] <- test1_ext_Bohlin.raw$result[4]
      }
      if (!is.na(test2_ext_Bohlin.res[1])) {
        output_ext[i, 18] <- test2_ext_Bohlin.res$result[1]
        output_ext[i, 19] <- test2_ext_Bohlin.res$result[4]
      }
      if (!is.na(test1_ext_Knight.raw[1])) {
        output_ext[i, 21] <- test1_ext_Knight.raw$result[1]
        output_ext[i, 22] <- test1_ext_Knight.raw$result[4]
      }
      if (!is.na(test2_ext_Knight.res[1])) {
        output_ext[i, 24] <- test2_ext_Knight.res$result[1]
        output_ext[i, 25] <- test2_ext_Knight.res$result[4]
      }
      if (!is.na(test1_ext_Haftorn.raw[1])) {
        output_ext[i, 27] <- test1_ext_Haftorn.raw$result[1]
        output_ext[i, 28] <- test1_ext_Haftorn.raw$result[4]
      }
      if (!is.na(test2_ext_Haftorn.res[1])) {
        output_ext[i, 30] <- test2_ext_Haftorn.res$result[1]
        output_ext[i, 31] <- test2_ext_Haftorn.res$result[4]
      }
      
      output_ext[i, ncol(output_ext)] <- 678 #nrow(complete(imputed_data, 1))  # sample size
      
      cat(paste0("\n Everything stored in output-dataframes \n"))
      
    },
    
    error = function(e) {
      output[i, 1] <- phen[i]
      output_ext[i, 1] <- phen[i]
      
    }
    )
    
    end <- Sys.time() - start
    cat(paste0("\n Done with loop for ", outcome_var, "\n"))
    cat(paste0("Done running at: \n"))
    print(end, quote = FALSE)
  }
  
  output_total[[paste0("output")]] <- output
  output_total[[paste0("output_ext")]] <- output_ext
  
  end_full_model <- Sys.time() - start_full_model
  cat(paste0("\n Done with running the full model \n"))
  print(end_full_model, quote = FALSE)
  
  return(output_total)
}

# Add column if significant or not for Galway-corrected significance level
"add_Galwey" <- function(data, 
                         N_eff_tests = N_eff_tests,
                         P_columns = P_columns) {
  for (i in 1:length(P_columns)) { # ; paste0(P_columns[i], ".Galwey") P_columns
    
    data[[paste0("Galwey_", gsub("^P_", "", P_columns[i]))]] <- ifelse(data[[paste0(P_columns[i])]] <= (.05 / N_eff_tests),
                                                                    "After Galwey correction",
                                                                    ifelse(data[[paste0(P_columns[i])]] <= .05,
                                                                           "Nominally",
                                                                           "Not significant"))
  }
  data <- data[, c(1:4, 33, 
                   5:7, 34, 
                   8:10, 35,
                   11:13, 36,
                   14:16, 37,
                   17:19, 38,
                   20:22, 39,
                   23:25, 40,
                   26:28, 41,
                   29:31, 42,
                   32)]
  return(data)
}

# Figure phewas with all epigenetic clocks per seed
"plot_phewas.ind_seed" <- function(data, 
                                   train_or_test = c("train", "test"), 
                                   seed = c("123", "132", "213", "231", "321", "101", "111", "222", "333", "1234"), 
                                   lambda = c("lambda.min", "lambda.1se"), 
                                   phen, 
                                   phen_cleaned, 
                                   category,
                                   show_legend = FALSE,
                                   panel_titles = NULL) {
  
  # Extract base and extended outputs
  output <- data[[paste0("phewas.", train_or_test, "_", lambda, "_seed.", seed)]][["output"]]
  #output$outcome_fix <- phen_cleaned
  #output$Category <- category
  output$outcome_fix <- c(phen_cleaned, rep(NA, c(nrow(output) - length(phen_cleaned)))) # phen_cleaned
  output$Category <- c(category, rep(NA, c(nrow(output) - length(phen_cleaned)))) # category
  
  output_ext <- data[[paste0("phewas.", train_or_test, "_", lambda, "_seed.", seed)]][["output_ext"]]
  #output_ext$outcome_fix <- phen_cleaned
  #output_ext$Category <- category
  output_ext$outcome_fix <- c(phen_cleaned, rep(NA, c(nrow(output_ext) - length(phen_cleaned)))) # phen_cleaned
  output_ext$Category <- c(category, rep(NA, c(nrow(output_ext) - length(phen_cleaned)))) # category
  
  # Process dataframe
  "process_output" <- function(df) {
    df_long <- df %>%
      pivot_longer(
        cols = -c(outcome_fix, Category, N),
        names_to = c(".value", "Model"),
        names_pattern = "(R2|F|P|Galwey)_(.*)"
      ) %>%
      select(outcome_fix, Category, Model, R2, F, P, Galwey, N) %>%
      filter(Model %in% c("cov", "GA", "miR.res", "Bohlin.res", "Knight.res", "Haftorn.res")) %>%
      mutate(
        Model = factor(Model, levels = c("cov", "GA", "miR.res", "Bohlin.res", "Knight.res", "Haftorn.res")),
        Outcome = factor(outcome_fix, levels = unique(outcome_fix)), #factor(gsub("_", " ", outcome, fixed = TRUE), levels = unique(gsub("_", " ", outcome, fixed = TRUE))), #gsub(".", "-", outcome, fixed = TRUE)
        Category = factor(Category, levels = c("Cognitive", "Behavioural", "Adaptive", "Motor", "Growth", " ")), 
        Galwey = factor(Galwey, levels = c("Not significant", "Nominally", "After Galwey correction"), labels = c("Not significant", "Nominally", "After Galwey correction"))
      )
    return(df_long)
  }
  
  #plot_df <- process_output(output)
  #plot_df_ext <- process_output(output_ext)
  plot_df <- process_output(output)
  plot_df <- plot_df %>% filter(., !is.na(outcome_fix))
  plot_df_ext <- process_output(output_ext)
  plot_df_ext <- plot_df_ext %>% filter(., !is.na(outcome_fix))
  
  # Define model colors
  model_colors <- c(
    "cov" = colour_scheme[1],
    "GA" = colour_scheme[2], 
    "miR.res" = colour_scheme[3],
    "Bohlin.res" = colour_scheme[3],
    "Knight.res" = colour_scheme[3],
    "Haftorn.res" = colour_scheme[3]
  )
  
  # Define model labels for legend
  model_labels <- c(
    "cov" = "Covariates",
    "GA" = "GA",
    "miR.res" = "Clock-AA",
    "Bohlin.res" = "Clock-AA",
    "Knight.res" = "Clock-AA",
    "Haftorn.res" = "Clock-AA"
  )
  
  model_labels_base_vs_ext <- c(
    "cov" = "Covariates",
    "GA" = "GA",
    "miR.res" = "miRClock-AA"
  )
  
  # Single panel plot
  "make_panel" <- function(plot_df, res_model, title_text = res_model, show_y_labels = TRUE, show_legend = FALSE, is_base_vs_ext_plot = FALSE) {
    
    df_sub <- plot_df %>%
      filter(Model %in% c("cov", "GA", res_model)) #%>%
    #  mutate(
    #    Significance = Galwey,
    #    shape_point = 21, # circle in the actual plot
    #    fill_point = ifelse(Significance == "After Galwey correction", as.character(Model), NA)
    #  )
    
    dodge <- position_dodge(width = .7) # alt: .5?
    
    if (is_base_vs_ext_plot == FALSE) {
      model_labels_plot <- model_labels
      } else if (is_base_vs_ext_plot == TRUE) {
      model_labels_plot <- model_labels_base_vs_ext
      }
      
    
    ggplot(df_sub, aes(x = R2, y = Outcome)) + 
      geom_point(
        aes(color = Model,
            fill = Model,
            shape = Galwey),
        size = 2, stroke = 0.8,
        position = dodge
      ) +
      scale_color_manual(values = model_colors, labels = model_labels_plot, name = "Model") +
      scale_fill_manual(values = model_colors, labels = model_labels_plot, name = "Model") +
      scale_shape_manual(values = c("Not significant" = 4, "Nominally" = 1, "After Galwey correction" = 21), name = "Significance") +
      guides(
        shape = guide_legend(
          override.aes = list(
            shape = c(4, 21, 19),
            fill  = c(NA, NA, NA),
            color = "black"
          )
        )
      )  +
      facet_grid2(Category ~ .,
                  scales = "free",
                  axes = "x", space = "free", switch = "y", independent = "x") +
      facetted_pos_scales(
        x = list(
          Category %in% levels(Category)[1:5] ~ scale_x_continuous(limits = c(0, .2)),
          Category  %in% levels(Category)[6] ~ scale_x_continuous(limits = c(0, .4))
        )
      ) +
      theme_minimal(base_size = 20) + # base_size = 15 before
      theme(
        axis.title.y = element_blank(),
        axis.text.y = if (show_y_labels) element_text() else element_blank(),
        text = element_text(family = "Times New Roman"),
        axis.ticks.y = if (show_y_labels) element_line() else element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = if (show_legend) "right" else "none"
      ) +
      labs(
        title = title_text,
        x = expression(R^2)
      )
  }
  
  # Build panels and merge to single figure
  "build_panels" <- function(df, show_legend = FALSE, main_title = NULL, panel_titles = NULL) {
    
    if (is.null(panel_titles)) {
      panel_titles <- c("miR.res", "Bohlin.res", "Knight.res", "Haftorn.res")
    }
    
    p1 <- make_panel(df, "miR.res", title_text = panel_titles[1], show_y_labels = TRUE,  show_legend = FALSE)
    p2 <- make_panel(df, "Bohlin.res", title_text = panel_titles[2], show_y_labels = FALSE, show_legend = FALSE)
    p3 <- make_panel(df, "Knight.res", title_text = panel_titles[3], show_y_labels = FALSE, show_legend = FALSE)
    p4 <- make_panel(df, "Haftorn.res", title_text = panel_titles[4], show_y_labels = FALSE, show_legend = show_legend)
    
    combined_plot <- p1 + p2 + p3 + p4 + plot_layout(ncol = 4, guides = "collect") + plot_annotation(main_title) &
      theme(plot.title = element_text(hjust = 0.5, 
                                      size = 22),
            text = element_text(family = "Times New Roman"))
    return(combined_plot)
  }
  
  "build_panels_base_vs_ext" <- function(df, df_ext, show_legend = FALSE, main_title = NULL) {
    
    panel_titles <- c("Base Model", "Extended Model")
    
    
    p1 <- make_panel(df, "miR.res", title_text = panel_titles[1], show_y_labels = TRUE,  show_legend = FALSE, is_base_vs_ext_plot = TRUE)
    p2 <- make_panel(df_ext, "miR.res", title_text = panel_titles[2], show_y_labels = FALSE, show_legend = show_legend, is_base_vs_ext_plot = TRUE)
    
    combined_plot <- p1 + p2 + plot_layout(ncol = 2, guides = "collect") + plot_annotation(main_title) &
      theme(plot.title = element_text(hjust = 0.5, 
                                      size = 22),
            text = element_text(family = "Times New Roman"))
    return(combined_plot)
  }
  
  combined_plot <- build_panels(plot_df, show_legend = show_legend, main_title = "Prospective Associations Epigenetic Clocks: Base Model", panel_titles = panel_titles)
  combined_plot_ext <- build_panels(plot_df_ext, show_legend = show_legend, main_title = "Prospective Associations Epigenetic Clocks: Extended Model", panel_titles = panel_titles)
  
  plot_base_vs_ext <- build_panels_base_vs_ext(plot_df, plot_df_ext, show_legend = show_legend, main_title = "Prospective Associations miRClock-AA")
  
  list(main = combined_plot, extended = combined_plot_ext, base_vs_ext = plot_base_vs_ext)
}

# Figure phewas with all epigenetic clocks for all seeds
"plot_phewas" <- function(data, 
                          train_or_test = c("train", "test"), 
                          lambda = c("lambda.min", "lambda.1se"), 
                          phen,
                          phen_cleaned, 
                          category, 
                          main_title = NULL, 
                          show_legend = TRUE) {
  seeds <- c("123", "132", "213",
             "231", "321", "101",
             "111", "222", "333",
             "1234")
  
  df_list_output <- lapply(seeds, function(s) data[[paste0("phewas.", train_or_test, "_", lambda, "_seed.", s)]][["output"]])
  df_list_output_ext <- lapply(seeds, function(s) data[[paste0("phewas.", train_or_test, "_", lambda, "_seed.", s)]][["output_ext"]])
  
  results_numeric  <- matrix(
    c(
      apply(sapply(df_list_output, function(x){return(x[,"R2_cov"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_cov"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_cov,
      Reduce(pmax, df_list_output)$R2_cov,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_cov"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_cov"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_GA"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_GA"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_GA,
      Reduce(pmax, df_list_output)$R2_GA,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_GA"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_GA"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_miR.raw"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_miR.raw"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_miR.raw,
      Reduce(pmax, df_list_output)$R2_miR.raw,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_miR.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_miR.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_miR.res"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_miR.res"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_miR.res,
      Reduce(pmax, df_list_output)$R2_miR.res,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_miR.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_miR.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Bohlin.raw"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Bohlin.raw"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_Bohlin.raw,
      Reduce(pmax, df_list_output)$R2_Bohlin.raw,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Bohlin.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Bohlin.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Bohlin.res"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Bohlin.res"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_Bohlin.res,
      Reduce(pmax, df_list_output)$R2_Bohlin.res,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Bohlin.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Bohlin.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Knight.raw"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Knight.raw"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_Knight.raw,
      Reduce(pmax, df_list_output)$R2_Knight.raw,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Knight.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Knight.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Knight.res"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Knight.res"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_Knight.res,
      Reduce(pmax, df_list_output)$R2_Knight.res,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Knight.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Knight.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Haftorn.raw"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Haftorn.raw"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_Haftorn.raw,
      Reduce(pmax, df_list_output)$R2_Haftorn.raw,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Haftorn.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Haftorn.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Haftorn.res"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output, function(x){return(x[,"R2_Haftorn.res"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output)$R2_Haftorn.res,
      Reduce(pmax, df_list_output)$R2_Haftorn.res,
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Haftorn.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output, function(x){return(x[,"R2_Haftorn.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2])
    ),
    nrow = nrow(df_list_output[[1]])
  )
  results_numeric_ext  <- matrix(
    c(
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_cov"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_cov"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_cov,
      Reduce(pmax, df_list_output_ext)$R2_cov,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_cov"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_cov"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_GA"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_GA"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_GA,
      Reduce(pmax, df_list_output_ext)$R2_GA,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_GA"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_GA"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_miR.raw"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_miR.raw"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_miR.raw,
      Reduce(pmax, df_list_output_ext)$R2_miR.raw,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_miR.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_miR.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_miR.res"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_miR.res"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_miR.res,
      Reduce(pmax, df_list_output_ext)$R2_miR.res,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_miR.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_miR.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Bohlin.raw"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Bohlin.raw"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_Bohlin.raw,
      Reduce(pmax, df_list_output_ext)$R2_Bohlin.raw,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Bohlin.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Bohlin.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Bohlin.res"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Bohlin.res"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_Bohlin.res,
      Reduce(pmax, df_list_output_ext)$R2_Bohlin.res,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Bohlin.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Bohlin.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Knight.raw"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Knight.raw"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_Knight.raw,
      Reduce(pmax, df_list_output_ext)$R2_Knight.raw,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Knight.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Knight.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Knight.res"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Knight.res"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_Knight.res,
      Reduce(pmax, df_list_output_ext)$R2_Knight.res,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Knight.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Knight.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Haftorn.raw"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Haftorn.raw"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_Haftorn.raw,
      Reduce(pmax, df_list_output_ext)$R2_Haftorn.raw,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Haftorn.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Haftorn.raw"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2]),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Haftorn.res"])}) %>% t(.), 2, mean),
      apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Haftorn.res"])}) %>% t(.), 2, median),
      Reduce(pmin, df_list_output_ext)$R2_Haftorn.res,
      Reduce(pmax, df_list_output_ext)$R2_Haftorn.res,
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Haftorn.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[1]),
      sapply(apply(sapply(df_list_output_ext, function(x){return(x[,"R2_Haftorn.res"])}) %>% t(.), 2, t.test), function(x) x$conf.int[2])
    ),
    nrow = nrow(df_list_output_ext[[1]])
  )

  results_numeric <- as.data.frame(results_numeric)
  results_numeric <- lapply(results_numeric, as.numeric) %>% as.data.frame()
  results_numeric_ext <- as.data.frame(results_numeric_ext)
  results_numeric_ext <- lapply(results_numeric_ext, as.numeric) %>% as.data.frame()
  
  results_meta <- cbind(Outcome = phen, results_numeric)
  results_meta_ext <- cbind(Outcome = phen, results_numeric_ext)
  
  colnames(results_meta) <- c("Outcome", 
                              "R2_cov_mean", "R2_cov_median", "R2_cov_min", "R2_cov_max", "R2_cov_95_low", "R2_cov_95_up",
                              "R2_GA_mean", "R2_GA_median", "R2_GA_min", "R2_GA_max", "R2_GA_95_low", "R2_GA_95_up",
                              "R2_miR.raw_mean", "R2_miR.raw_median", "R2_miR.raw_min", "R2_miR.raw_max", "R2_miR.raw_95_low", "R2_miR.raw_95_up",
                              "R2_miR.res_mean", "R2_miR.res_median", "R2_miR.res_min", "R2_miR.res_max", "R2_miR.res_95_low", "R2_miR.res_95_up",
                              "R2_Bohlin.raw_mean", "R2_Bohlin.raw_median", "R2_Bohlin.raw_min", "R2_Bohlin.raw_max", "R2_Bohlin.raw_95_low", "R2_Bohlin.raw_95_up",
                              "R2_Bohlin.res_mean", "R2_Bohlin.res_median", "R2_Bohlin.res_min", "R2_Bohlin.res_max", "R2_Bohlin.res_95_low", "R2_Bohlin.res_95_up",
                              "R2_Knight.raw_mean", "R2_Knight.raw_median", "R2_Knight.raw_min", "R2_Knight.raw_max", "R2_Knight.raw_95_low", "R2_Knight.raw_95_up",
                              "R2_Knight.res_mean", "R2_Knight.res_median", "R2_Knight.res_min", "R2_Knight.res_max", "R2_Knight.res_95_low", "R2_Knight.res_95_up",
                              "R2_Haftorn.raw_mean", "R2_Haftorn.raw_median", "R2_Haftorn.raw_min", "R2_Haftorn.raw_max", "R2_Haftorn.raw_95_low", "R2_Haftorn.raw_95_up",
                              "R2_Haftorn.res_mean", "R2_Haftorn.res_median", "R2_Haftorn.res_min", "R2_Haftorn.res_max", "R2_Haftorn.res_95_low", "R2_Haftorn.res_95_up"
  )
  
  results_meta <- results_meta %>% mutate(across(-Outcome, as.numeric))
  colnames(results_meta_ext) <- colnames(results_meta)
  results_meta_ext <- results_meta_ext %>% mutate(across(-Outcome, as.numeric))
  
  # Build data_fig and keep its ordering (as you already do)
  data_fig <- as.data.frame(matrix(c(phen, phen_cleaned, age_var, category), nrow = length(phen)))
  colnames(data_fig) <- c("Outcome raw", "Outcome", "Age", "Category")
  data_fig$Category <- factor(data_fig$Category, levels = c("Cognitive", "Behavioural", "Adaptive", "Motor", "Growth", " "))

  #data_fig <- data_fig %>% mutate(Category = factor(
  #  c(rep("Physical development", 15),
  #    "Adaptive development",
  #    rep("Social-emotional development", 3),
  #    rep("Communicative development", 7),
  #    rep("Cognitive development", 4),
  #    rep("Social-emotional development", 11),
  #    rep("Physical development", 3),
  #    rep("Cognitive development", 15))
  #))
  
  # Arrangement phenotypes
  #data_fig <- arrange(data_fig, Category, Age, Outcome)[c(40,
  #                                                        36, 34, 35, 28:33, 41:45, 37, 39, 38, # Physical development
  #                                                        1, 57, 50, 53, # Adaptive development DEZE NOGMAALS CHECKEN ADAPTIVE SLEEP PROBLEMS WAAR????
  #                                                        23, 24, 26, 27, 21, 22, # Communicative development
  #                                                        25, 5, 6, 2:4, 16:20, 14, 15, 7:13, # Cognitive development 
  #                                                        56, 58, 59, 51, 52, 54, 55, 46:49),  ] # Social-emotional development
  
  data_fig_base <- left_join(data_fig, results_meta, by = join_by("Outcome raw" == "Outcome"))
  data_fig_ext  <- left_join(data_fig, results_meta_ext, by = join_by("Outcome raw" == "Outcome"))
  
  # color / label scheme (same as iphewas individual seed)
  model_colors <- c("cov" = colour_scheme[1], "GA" = colour_scheme[2], 
                    "miR.res" = colour_scheme[3], "Bohlin.res" = colour_scheme[3],
                    "Knight.res" = colour_scheme[3], "Haftorn.res" = colour_scheme[3])
  model_labels <- c("cov" = "Covariates", "GA" = "GA",
                    "miR.res" = "Clock-AA", "Bohlin.res" = "Clock-AA",
                    "Knight.res" = "Clock-AA", "Haftorn.res" = "Clock-AA")
  
  "build_clock_plot" <- function(data_fig_table, clock_name, title_plot = NULL, show_y_labels = FALSE, show_legend = FALSE) {
    sel <- data_fig_table %>%
      select(Outcome, Category,
             starts_with("R2_cov"),
             starts_with("R2_GA"),
             starts_with(paste0("R2_", clock_name)))
    
    plot_df <- sel %>%
      pivot_longer(cols = -c(Outcome, Category),
                   names_to = c("Model", "Stat"),
                   names_pattern = paste0("R2_(cov|GA|", gsub("\\.", "\\\\.", clock_name), ")_(.*)"),
                   values_to = "Value") %>%
      pivot_wider(names_from = Stat, values_from = Value)
    
    # Preserve outcome order exactly as in data_fig_table
    outcome_levels <- gsub("_", " ", data_fig_table$Outcome, fixed = TRUE)
    plot_df$Outcome <- factor(gsub("_", " ", plot_df$Outcome, fixed = TRUE),
                              levels = unique(outcome_levels))
    #plot_df$Category <- factor(plot_df$Category, levels = c("virginica","setosa","versicolor"))
    dodge <- position_dodge(width = .7)

    p <- ggplot(plot_df, aes(x = Outcome)) +  # interaction(Category, Outcome)
      geom_linerange(aes(ymin = `95_low`, ymax = `95_up`, color = Model),
                     position = dodge, linewidth = 1) + 
      #geom_point(aes(y = median, color = Model),
      #           shape = "|", position = dodge, size = 1, stroke = 5) + 
      geom_linerange(aes(ymin = (median - 0.0008), ymax = (median + 0.0008), color = Model),
                     position = dodge, linewidth = 5) +
      scale_color_manual(values = model_colors, labels = model_labels, name = "Model") +
      
      facet_grid2(Category ~ .,
                  scales = "free",
                  axes = "x", space = "free", switch = "y", independent = "x") +
      facetted_pos_scales(
        y = list(
          # Use !is.na() for logical checks and ensure it's a valid formula
          Category %in% levels(Category)[1:5] ~ scale_y_continuous(limits = c(0, .2)),
          Category  %in% levels(Category)[6] ~ scale_y_continuous(limits = c(0, .4))
        )
      ) +
      
      #force_panelsizes(cols = ,
      #                 respect = TRUE) +
      theme(strip.placement = "outside",
            #strip.background = element_blank(),
            #ggh4x.facet.nestline = element_line(colour = "blue")
            ) +
      #facet_wrap(vars(Category), strip.position = "top", scales = "free_x", space = "free_x") + 
      #facet_grid(rows = vars(Category), scales = "free_x", space = "free_x") +
      #scale_x_discrete(guide = "axis_nested") + 
      #geom_vline(xintercept = c(3.5, 5.5, 10.5, 14.5)) +
      #theme(ggh4x.axis.nestline = element_blank()) +
      theme_minimal() +
      labs(title = title_plot,
           y = expression(R^2), 
           x = NULL, 
           color = "Model") +
      theme(#panel.spacing = unit(0, "lines"),
            axis.text.y = if (show_y_labels) element_text() else element_blank(),
            axis.ticks.y = if (show_y_labels) element_line() else element_blank(),
            legend.position = if (show_legend) "right" else "none",
            plot.title = element_text(hjust = 0.5),
            text = element_text(family = "Times New Roman")) + 
      coord_flip()
    
    return(p)
  }
  
  # Build plots for base & ext
  p_miR_base <- build_clock_plot(data_fig_base, "miR.res", "miRClock-AA", show_y_labels = TRUE,  show_legend = FALSE)
  p_Bohlin_base <- build_clock_plot(data_fig_base, "Bohlin.res", "Bohlin", show_y_labels = FALSE, show_legend = FALSE)
  p_Knight_base <- build_clock_plot(data_fig_base, "Knight.res", "Knight", show_y_labels = FALSE, show_legend = FALSE)
  p_Haftorn_base <- build_clock_plot(data_fig_base, "Haftorn.res", "Haftorn", show_y_labels = FALSE, show_legend = show_legend)
  
  p_miR_ext <- build_clock_plot(data_fig_ext, "miR.res", "miRClock-AA", show_y_labels = TRUE,  show_legend = FALSE)
  p_Bohlin_ext <- build_clock_plot(data_fig_ext, "Bohlin.res", "Bohlin", show_y_labels = FALSE, show_legend = FALSE)
  p_Knight_ext <- build_clock_plot(data_fig_ext, "Knight.res", "Knight", show_y_labels = FALSE, show_legend = FALSE)
  p_Haftorn_ext <- build_clock_plot(data_fig_ext, "Haftorn.res", "Haftorn", show_y_labels = FALSE, show_legend = show_legend)
  
  # combine with patchwork, collect guides, and add main title centered if requested
  combined_base <- (p_miR_base + p_Bohlin_base + p_Knight_base + p_Haftorn_base) + plot_layout(ncol = 4, guides = "collect")
  combined_ext <- (p_miR_ext  + p_Bohlin_ext  + p_Knight_ext  + p_Haftorn_ext)  + plot_layout(ncol = 4, guides = "collect")
  
  combined_base <- combined_base + plot_annotation(title = "Prospective Associations across splits of miRClock-AA: Base Models") & theme(plot.title = element_text(hjust = 0.5,
                                                                                                                                                               size = 22),
                                                                                                                                         text = element_text(family = "Times New Roman"))
  combined_ext <- combined_ext  + plot_annotation(title = "Prospective Associations across splits of miRClock-AA: Extended Models") & theme(plot.title = element_text(hjust = 0.5,
                                                                                                                                                                  size = 22),
                                                                                                                                            text = element_text(family = "Times New Roman"))
  
  plots <- list(
    miR = p_miR_base,
    miR_ext = p_miR_ext,
    Bohlin = p_Bohlin_base,
    Bohlin_ext = p_Bohlin_ext,
    Knight = p_Knight_base,
    Knight_ext = p_Knight_ext,
    Haftorn = p_Haftorn_base,
    Haftorn_ext = p_Haftorn_ext,
    combined_base = combined_base,
    combined_ext = combined_ext,
    data_fig_base = data_fig_base,
    data_fig_ext = data_fig_ext
  )
  
  return(plots)
}


# Aggregate Galwey across seeds
"aggregate_galwey_counts" <- function(phewas_list, 
                                      train_or_test = c("train", "test"),
                                      lambda, 
                                      seeds, 
                                      galwey_cols = NULL, 
                                      outcome_fixed = outcomes_names_fixed,
                                      type = c("output", "output_ext")) {
  
  # Set default Galwey columns inside function
  if (is.null(galwey_cols)) {
    galwey_cols <- c(
    "Galwey_cov", "Galwey_GA",
    "Galwey_miR.raw", "Galwey_miR.res",
    "Galwey_Bohlin.raw", "Galwey_Bohlin.res",
    "Galwey_Knight.raw", "Galwey_Knight.res",
    "Galwey_Haftorn.raw", "Galwey_Haftorn.res"
  )
  }
  
  type <- match.arg(type)
  
  # Extract list of dataframes for the chosen type
  df_list <- lapply(seeds, function(seed) {
    phewas_list[[paste0("phewas.", train_or_test, "_", lambda, "_seed.", seed)]][[type]]
  })
  
  # Select outcome + Galwey columns
  df_list_selected <- lapply(df_list, function(df) df[, c("outcome", galwey_cols)])
  
  # Combine all rows
  combined_df <- do.call(rbind, df_list_selected)
  #combined_df$outcomes_names_fixed <- factor(rep(outcomes_names_fixed, 10))
  
  # Sum Galwey columns by outcome
  aggregate(. ~ outcome, data = combined_df, FUN = function(x) sum(x == "After Galwey correction", na.rm = TRUE)) # FUN used to be sum, when Galwey-variables were 0-1
}
