# ==================================================================================================
# Dependencies & Functions
# ==================================================================================================
source("./Functions.R")

# ==================================================================================================
# Load data
# ==================================================================================================
# path to supplements
path  <- "./results/supplements/"
load("./data/data_pre_imputation_23_11_25.Rdata")
# imputed data
load("./data/parallel_imputed_data_23_11_25_RF.Rdata")
# complete cases post-QC step 1
load("./data/data_step1_post_QC_24_11_25.Rdata")
# results complete cases data
load("./results/step1/step1_results_CC_24_11_25.Rdata")
# results imputed data
load("./results/step1/step1_results_imp_24_11_25.Rdata")
### Descriptives Generation R complete
load("./results/step3/descriptives_supp_09_04_26.Rdata")
### downstream target genes
downstream_targetgenes <- read.xlsx("./results/step1/downstream_targetgenes.xlsx",
                                    colNames = FALSE)
# weights
weights <- read.xlsx("./results/step2/step2_weights_model_A_05_12_25.xlsx") 
#benchmark
benchmark <- read.xlsx("./results/step2/benchmark_19_02_26.xlsx")
# GA meth check table
GA_meth_check <- read.xlsx("./results/step3/GA_meth_check_03_01_26.xlsx")
# Phewas miRClock-AA
load("./results/step3/phewas.allseeds_09_04_26.Rdata")
# Step 1 Gen3G results
load("./results/supplements/Gen3G_for_supps_19_05_26.Rdata")
# ==================================================================================================
# Step 1
# ==================================================================================================
### Descriptives Generation R complete
# fix colnames
desc_total[c(35, 36, 37, 38, 76), 1] <- c("Touwen motor total 3 months", "Touwen tone total 3 months", "Touwen tone hypotone 3 months", "Touwen tone hypertone 3 months", "Academic achievement 12 years")

### glm outcomes
## For complete cases data
list_Step1_CC <- list(
  "Step 1 GLM" = glm_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  "Step 1 GLM int sex main effect" = glm_int_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  "Step 1 GLM int sex int effect" = glm_int_term_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR))


list_Step1_imp <- list(
  "Step 1 GLM" = glm_imp_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_imp_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  "Step 1 GLM int sex main effect" = glm_imp_int_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_imp_int_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  "Step 1 GLM int sex int effect" = glm_imp_int_term_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_imp_int_term_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR))

### downstream target genes
colnames(downstream_targetgenes) <- c("miRNA", "Number of target genes", "Target genes")
# saving supplements Step 1
write.xlsx(list_Step1_CC, 
           file = paste0(path, "Step1_CC.xlsx"),
           col.names = TRUE,
           row.names = FALSE,
           overwrite = TRUE)
write.xlsx(list_Step1_imp, 
           file = paste0(path, "Step1_imp.xlsx"),
           col.names = TRUE,
           row.names = FALSE,
           overwrite = TRUE)
# ==================================================================================================
# Step 1 Gen3G
# ==================================================================================================
Step1_Gen3G <- filter(results_in_both, FDR.GenR <= .05)[, c(1, 12:15)]
Step1_Gen3G$FDR <- p.adjust(Step1_Gen3G$P_values.Gen3G, method = "fdr")

colnames(Step1_Gen3G) <- c("miRNA", "Coefficients", "SE", "P_values", "Z_score", "FDR" )
# ==================================================================================================
# Step 2
# ==================================================================================================
write.xlsx(weights %>% 
             mutate(
               miRNA = gsub(".", "-", 
                            weights$miRNA, 
                            fixed = TRUE)) %>% 
             filter(., Weights_lambda.min != 0 | Weights_lambda.1se != 0), 
           file = paste0(path, "Weights_miRClockGA.xlsx"),
           col.names = TRUE,
           row.names = FALSE,
           overwrite = TRUE)

# benchmark
benchmark$Cohort <- gsub("_", " ", benchmark$Cohort, fixed = TRUE)
colnames(benchmark)[c(5, 9)] <- c("Lambda type", "R\u00B2")
benchmark[c(43, 44), c(1)] <- "Generation R"
# ==================================================================================================
# Step 3
# ==================================================================================================
# GA meth check table
colnames(GA_meth_check)[c(4, 5)] <- c("Lambda type", "GA estimation method")
# Phewas miRClock-AA
View(phewas.allseeds$phewas.test_lambda.min_seed.123$output)
View(phewas.allseeds$phewas.test_lambda.min_seed.123$output_ext)
# ==================================================================================================
# Saving all supplemental results in single file
# ==================================================================================================
list <- list(
  # descriptives
  "Descriptives Generation R" = desc_total,
  # step 1 complete cases
  "Step 1 CC GLM" = glm_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  "Step 1 CC GLM sex main" = glm_int_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  "Step 1 CC GLM sex int" = glm_int_term_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  # step 1 imputed data
  "Step 1 IMP GLM" = glm_imp_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_imp_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  "Step 1 IMP GLM sex main" = glm_imp_int_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_imp_int_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  "Step 1 IMP GLM sex int" = glm_imp_int_term_miRNAs[, c(1, 3:7)] %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   glm_imp_int_term_miRNAs$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  # Step 1 Gen3G
  "Step 1 Gen3G" = Step1_Gen3G %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   Step1_Gen3G$miRNA, 
                   fixed = TRUE)) %>% 
    arrange(., FDR),
  # downstream target genes
  "Target genes" = downstream_targetgenes,
  # Weights miRClock-GA
  "Weights" = weights %>% 
    mutate(
      miRNA = gsub(".", "-", 
                   weights$miRNA, 
                   fixed = TRUE)) %>% 
    filter(., Weights_lambda.min != 0 | Weights_lambda.1se != 0),
  # Benchmark
  "Benchmark" = benchmark,
  # GA estimation method check
  "GA meth check" = GA_meth_check,
  # Phewas base models (A)
  "Phewas base" = phewas.allseeds$phewas.test_lambda.min_seed.123$output,
  # Phewas extended models (A)
  "Phewas ext" = phewas.allseeds$phewas.test_lambda.min_seed.123$output_ext
  )
write.xlsx(list, 
           file = paste0(path, "Finke_miRClockGA_supplement.xlsx"),
           col.names = TRUE,
           row.names = FALSE,
           overwrite = TRUE)
