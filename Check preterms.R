# Check on preterms
library("cowplot")

miRNAs_covariates$preterms <- ifelse(miRNAs_covariates$GESTBIR <= 37, "preterm", "not preterm")

"plot_miRNAs" <- function(data, miRNA, variable, covariate, title, colour_coding = NA) {
  data %>%
    ggplot(., mapping = aes(x = data[, miRNA], y = miRNAs_covariates[, variable], colour = miRNAs_covariates[, covariate])) +
    geom_point(alpha = 0.2) +  
    geom_smooth(method = "lm", formula = "y ~ x",
                se = FALSE, alpha = 0.6) +
    theme_grey() +
    scale_color_manual(name = "Preterm", values = c("preterm" = "blue", "not preterm" = "red")) +
    labs(title = title,
         x = "miRNA Expression",
         y = "Gestational Age") +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5)#,
                                #size = 22),
      #axis.title = element_text(size = 15),
      #legend.title = element_text(size = 15),
      #legend.text = element_text(size = 12)
      )
}

plot_grid(
  plot_miRNAs(miRNAs_logCPM_orig, "miR.150.5p", "GESTBIR", "preterms", "Top miRNA miR-150-5p Expression vs GA, original data"),
  plot_miRNAs(miRNAs_logCPM_winsor, "miR.150.5p", "GESTBIR", "preterms", "Top miRNA miR-150-5p Expression vs GA, winsorized data"),
  plot_miRNAs(miRNAs_logCPM_orig, "let.7a.2.3p", "GESTBIR", "preterms", "Let-7a-2-3p Expression vs GA, original data"),
  plot_miRNAs(miRNAs_logCPM_winsor_95, "let.7a.2.3p", "GESTBIR", "preterms", "Let-7a-2-3p Expression vs GA, winsorized data"),
  plot_miRNAs(miRNAs_logCPM_orig, "let.7a.5p", "GESTBIR", "preterms", "Let-7a-5p Expression vs GA, original data"),
  plot_miRNAs(miRNAs_logCPM_winsor_95, "let.7a.5p", "GESTBIR", "preterms", "Let-7a-5p Expression vs GA, winsorized data"),
  ncol = 3, axis = "b", byrow = FALSE
)

colnames(miRNAs_logCPM_orig)[3]


51 / (1695 * 0.4) * 100
51 / (1695 * 0.6) * 100

plot(miRNAs_logCPM_orig[, 1], miRNAs_logCPM_winsor_95[, 1])
plot(miRNAs_logCPM_orig[, 1], miRNAs_covariates$Plaat)
plot(miRNAs_logCPM_winsor_95[, 1], miRNAs_covariates$Plaat)

plot(miRNAs_logCPM_orig[, 2], miRNAs_logCPM_winsor_95[, 2])
plot(miRNAs_logCPM_orig[, 2], miRNAs_covariates$Plaat)
plot(miRNAs_logCPM_winsor_95[, 2], miRNAs_covariates$Plaat)

plot(miRNAs_logCPM_orig[, 3], miRNAs_logCPM_winsor_95[, 3])
plot(miRNAs_logCPM_orig[, 3], miRNAs_covariates$Plaat)
plot(miRNAs_logCPM_winsor_95[, 3], miRNAs_covariates$Plaat)


# miRNA^2 term toevoegen om te checken tov regression model