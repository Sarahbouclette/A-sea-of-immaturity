pkgs <- c("here", "dplyr", "ggplot2", "slam",
          "pbmcapply", "patchwork", "ggplot2",
          "tibble", "stringr", "hrbrthemes", "randomForest", "ranger", "caret", "ggpubr", "pheatmap", "tidyverse", "plotly")
nip <- pkgs[!(pkgs %in% installed.packages())]
nip <- lapply(nip, install.packages, dependencies = TRUE)
ip   <- unlist(lapply(pkgs, require, character.only = TRUE, quietly = TRUE))

library(ggplot2)
library(dplyr)

###----Selection model nb_mat_indivs full ----

Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Select model full/INLA_model_full_log_depth.rds")
# Model initialement étudié
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Select model full/INLA_model_full_depth.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Select model full/INLA_model_full_GDP_out.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Select model full/INLA_model_full_chlorophylle_out.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Select model full/INLA_model_full_distance_to_coast_out.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Select model full/INLA_model_full_distance_to_coast_and_GDP_out.rds")

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "Initial model" = Model_m0,
  "unlog depth"= Model_m1,
  "GDP out" = Model_m2,
  "chlorophylle out" = Model_m3,
  "distance_to_coast out" = Model_m4,
  "distance_to_coast and GDP out" = Model_m5
)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )


# Extraire les critères de chaque modèle
model_comparison <- imap_dfr(models, ~ tibble(
  Model = .y,
  WAIC = .x$waic$waic,
  DIC = .x$dic$dic,
  p_eff_WAIC = .x$waic$p.eff,
  p_eff_DIC = .x$dic$p.eff
)) %>%
  mutate(
    delta_WAIC = WAIC - min(WAIC),
    delta_DIC = DIC - min(DIC)
  ) %>%
  arrange(WAIC)

# Afficher les résultats
print(model_comparison)

## We chose to pursue with unlog depth, without GDP and distance_to_coast

###----Test de sensibilité modèle full----
##----Compare models done with different data (Nb_mat_indivs)----

Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Select model full/INLA_model_full_distance_to_coast_and_GDP_out.rds")
# Model full we precedently chose
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_RLS.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_BRUVS.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_Benthic_sourceatrnd.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_Pelagic.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_BRUVS_benthic.rds")


library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "FULL model" = Model_m0,
  "RLS only"= Model_m1,
  "BRUVS only" = Model_m2,
  "Benthic only" = Model_m3,
  "Pelagic only" = Model_m4,
  "BRUVS benthic" = Model_m5)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )

# Figure
plot_sensitivity <- ggplot(
  coeffs_all,
  aes(x = Covariable, y = Estimate, color = Effect)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_errorbar(
    aes(ymin = CI_lower, ymax = CI_upper),
    width = 0.2,
    linewidth = 0.6
  ) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ Model,
    ncol = 2
  ) +
  coord_flip() +
  scale_color_manual(
    values = c(
      "Negative" = "blue",
      "Uncertain" = "gray60",
      "Positive" = "red"
    ),
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Estimated effect (95% credible interval)",
    color = "Effect",
    title = "INLA models with interactions - selection",
    subtitle = "Comparison of estimated effects across survey datasets"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.y = element_text(size = 9),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

plot_sensitivity# Afficher les résultats
###----Compare models done with a different response data (Mean_p_mat vs Perc_mat_indivs vs Nb_mat_indivs)----
## -----Response : Perc_mat_indivs----
Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/Model perc mat indiv/Models INLA/INLA_model_full_perc_mat_indiv.rds")
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/Model perc mat indiv/Models INLA/INLA_model_RLS_perc_mat_indiv.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/Model perc mat indiv/Models INLA/INLA_model_BRUVS_perc_mat_indiv.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/Model perc mat indiv/Models INLA/INLA_model_Benthic_perc_mat_indiv.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/Model perc mat indiv/Models INLA/INLA_model_Pelagic_perc_mat_indiv.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/Model perc mat indiv/Models INLA/INLA_model_BRUVS_benthic_perc_mat_indiv.rds")

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "FULL model" = Model_m0,
  "RLS only"= Model_m1,
  "BRUVS only" = Model_m2,
  "Benthic only" = Model_m3,
  "Pelagic only" = Model_m4,
  "BRUVS benthic" = Model_m5)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )

# Figure
plot_perc_mat_indiv <- ggplot(
  coeffs_all,
  aes(x = Covariable, y = Estimate, color = Effect)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_errorbar(
    aes(ymin = CI_lower, ymax = CI_upper),
    width = 0.2,
    linewidth = 0.6
  ) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ Model,
    ncol = 2
  ) +
  coord_flip() +
  scale_color_manual(
    values = c(
      "Negative" = "blue",
      "Uncertain" = "gray60",
      "Positive" = "red"
    ),
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Estimated effect (95% credible interval)",
    color = "Effect",
    title = "INLA models with Percentage of mature indivs as response var",
    subtitle = "Comparison of estimated effects across survey datasets"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.y = element_text(size = 9),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

plot_perc_mat_indiv# Afficher les résultats

## ----Response : Mean_p_mat----
Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Models INLA/INLA_model_full_mean_p_mat.rds")
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Models INLA/INLA_model_RLS_mean_p_mat.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Models INLA/INLA_model_BRUVS_mean_p_mat.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Models INLA/INLA_model_Benthic_mean_p_mat.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Models INLA/INLA_model_BRUVS_pelagic_mean_p_mat.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Models INLA/INLA_model_BRUVS_benthic_mean_p_mat.rds")

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "FULL model" = Model_m0,
  "RLS only"= Model_m1,
  "BRUVS only" = Model_m2,
  "Benthic only" = Model_m3,
  "Pelagic only" = Model_m4,
  "BRUVS benthic" = Model_m5)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )

# Figure
plot_mean_p_mat <- ggplot(
  coeffs_all,
  aes(x = Covariable, y = Estimate, color = Effect)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_errorbar(
    aes(ymin = CI_lower, ymax = CI_upper),
    width = 0.2,
    linewidth = 0.6
  ) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ Model,
    ncol = 2
  ) +
  coord_flip() +
  scale_color_manual(
    values = c(
      "Negative" = "blue",
      "Uncertain" = "gray60",
      "Positive" = "red"
    ),
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Estimated effect (95% credible interval)",
    color = "Effect",
    title = "INLA models with Mean_p_mat as response var",
    subtitle = "Comparison of estimated effects across survey datasets"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.y = element_text(size = 9),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

plot_mean_p_mat# Afficher les résultats
## ----Response ; Nb_mat_indivs ----
Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Select model full/INLA_model_full_distance_to_coast_and_GDP_out.rds")
# Model full we precedently chose
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_RLS.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_BRUVS.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_Benthic_sourceatrnd.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_Pelagic.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/Model nb mat indiv/Models BRUVS or RLS/INLA_model_BRUVS_benthic.rds")


library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "FULL model" = Model_m0,
  "RLS only"= Model_m1,
  "BRUVS only" = Model_m2,
  "Benthic only" = Model_m3,
  "Pelagic only" = Model_m4,
  "BRUVS benthic" = Model_m5)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )

# Figure
plot_nb_mat_indiv <- ggplot(
  coeffs_all,
  aes(x = Covariable, y = Estimate, color = Effect)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_errorbar(
    aes(ymin = CI_lower, ymax = CI_upper),
    width = 0.2,
    linewidth = 0.6
  ) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ Model,
    ncol = 2
  ) +
  coord_flip() +
  scale_color_manual(
    values = c(
      "Negative" = "blue",
      "Uncertain" = "gray60",
      "Positive" = "red"
    ),
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Estimated effect (95% credible interval)",
    color = "Effect",
    title = "INLA models with interactions - selection",
    subtitle = "Comparison of estimated effects across survey datasets"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.y = element_text(size = 9),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

plot_nb_mat_indiv# Afficher les résultats
###----Selection model mean_p_mat Pelagic----
Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_full.rds")
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_sst_3y_out.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_GDP_out.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_chlorophyll_out.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_distance_to_coast_out.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_GDP_distcoast_out.rds")
Model_m6 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_GDP_sst3y_out.rds")
Model_m7 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_dist_to_coast_and_sst3y_out.rds")
Model_m8 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_GDP_distcoast_sst3y_out.rds")
  
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "Full model"= Model_m0,
  "SST av3y out"= Model_m1,
  "GDP out" = Model_m2,
  "chlorophyll out" = Model_m3,
  "distance_to_coast out" = Model_m4,
  "distance_to_coast and GDP out" = Model_m5,
  "GDP and sst3y out" = Model_m6,
  "distance_to_coast and sst3y out" = Model_m7,
  "distance_to_coast and GDP and sst3y out" = Model_m8
)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )


# Extraire les critères de chaque modèle
model_pelagic_comparison <- imap_dfr(models, ~ tibble(
  Model = .y,
  WAIC = .x$waic$waic,
  DIC = .x$dic$dic,
  p_eff_WAIC = .x$waic$p.eff,
  p_eff_DIC = .x$dic$p.eff
)) %>%
  mutate(
    delta_WAIC = WAIC - min(WAIC),
    delta_DIC = DIC - min(DIC)
  ) %>%
  arrange(WAIC)

# Afficher les résultats
print(model_pelagic_comparison)

###----Selection model mean_p_mat Benthic----
Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_full.rds")
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_sst_av_3y_out.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_GDP_out.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_chlorophyll_out.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_distance_to_coast_out.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_GDP_distcoast_out.rds")
Model_m6 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_GDP_sst3y_out.rds")
Model_m7 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_dist_to_coast_and_sst3y_out.rds")
Model_m8 <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_GDP_distcoast_sst3y_out.rds")

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "Full model"= Model_m0,
  "SST av3y out"= Model_m1,
  "GDP out" = Model_m2,
  "chlorophyll out" = Model_m3,
  "distance_to_coast out" = Model_m4,
  "distance_to_coast and GDP out" = Model_m5,
  "GDP and sst3y out" = Model_m6,
  "distance_to_coast and sst3y out" = Model_m7,
  "distance_to_coast and GDP and sst3y out" = Model_m8
)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )


# Extraire les critères de chaque modèle
model_benthic_comparison <- imap_dfr(models, ~ tibble(
  Model = .y,
  WAIC = .x$waic$waic,
  DIC = .x$dic$dic,
  p_eff_WAIC = .x$waic$p.eff,
  p_eff_DIC = .x$dic$p.eff
)) %>%
  mutate(
    delta_WAIC = WAIC - min(WAIC),
    delta_DIC = DIC - min(DIC)
  ) %>%
  arrange(WAIC)

# Afficher les résultats
print(model_benthic_comparison)

###----Selection model shannon Benthic----
Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_full.rds")
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_sst_av_3y_out.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_GDP_out.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_chlorophyll_out.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_distance_to_coast_out.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_distance_to_coast_GDP_out.rds")
Model_m6 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_GDP_sst3y_out.rds")
Model_m7 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_dist_to_coast_and_sst3y_out.rds")
Model_m8 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_distance_to_coast_GDP_sst3y_out.rds")

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "Full model"= Model_m0,
  "SST av3y out"= Model_m1,
  "GDP out" = Model_m2,
  "chlorophyll out" = Model_m3,
  "distance_to_coast out" = Model_m4,
  "distance_to_coast and GDP out" = Model_m5,
  "GDP and sst3y out" = Model_m6,  
  "distance_to_coast and sst3y out" = Model_m7,
  "distance_to_coast and GDP and sst3y out" = Model_m8
)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )


# Extraire les critères de chaque modèle
model_benthic_comparison <- imap_dfr(models, ~ tibble(
  Model = .y,
  WAIC = .x$waic$waic,
  DIC = .x$dic$dic,
  p_eff_WAIC = .x$waic$p.eff,
  p_eff_DIC = .x$dic$p.eff
)) %>%
  mutate(
    delta_WAIC = WAIC - min(WAIC),
    delta_DIC = DIC - min(DIC)
  ) %>%
  arrange(WAIC)

# Afficher les résultats
print(model_benthic_comparison)

###----Selection model shannon Pelagic----
Model_m0 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_full.rds")
Model_m1 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_sst_av_3y_out.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_GDP_out.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_chlorophyll_out.rds")
Model_m4 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_distance_to_coast_out.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_distance_to_coast_GDP_out.rds")
Model_m6 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_GDP_sst3y_out.rds")
Model_m7 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_dist_to_coast_and_sst3y_out.rds")
Model_m8 <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_distance_to_coast_GDP_sst3y_out.rds")

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "Full model"= Model_m0,
  "SST av3y out"= Model_m1,
  "GDP out" = Model_m2,
  "chlorophyll out" = Model_m3,
  "distance_to_coast out" = Model_m4,
  "distance_to_coast and GDP out" = Model_m5,
  "GDP and sst3y out" = Model_m6,  
  "distance_to_coast and sst3y out"= Model_m7,
  "distance_to_coast and GDP and sst3y out" = Model_m8
)

# Extraire les coefficients fixes
extract_coeffs <- function(model, model_name) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    rownames_to_column("Covariable") %>%
    filter(Covariable != "(Intercept)") %>%
    transmute(
      Model = model_name,
      Covariable,
      Estimate = mean,
      CI_lower = `0.025quant`,
      CI_upper = `0.975quant`
    )
}

# Combiner les résultats
coeffs_all <- imap_dfr(models, extract_coeffs)

# Définir l'ordre des modèles
coeffs_all <- coeffs_all %>%
  mutate(
    Model = factor(
      Model,
      levels = names(models)
    )
  )

# Définir le sens des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Effect = case_when(
      CI_upper < 0 ~ "Negative",
      CI_lower > 0 ~ "Positive",
      TRUE ~ "Uncertain"
    ),
    Effect = factor(
      Effect,
      levels = c("Negative", "Uncertain", "Positive")
    )
  )

# Ordre des covariables identique entre les modèles
var_order <- coeffs_all %>%
  filter(Model == "Full") %>%
  arrange(Estimate) %>%
  pull(Covariable)

# Ajouter les variables éventuellement absentes du modèle complet
var_order <- c(
  var_order,
  setdiff(unique(coeffs_all$Covariable), var_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    Covariable = factor(
      Covariable,
      levels = var_order
    )
  )


# Extraire les critères de chaque modèle
model_pelagic_comparison <- imap_dfr(models, ~ tibble(
  Model = .y,
  WAIC = .x$waic$waic,
  DIC = .x$dic$dic,
  p_eff_WAIC = .x$waic$p.eff,
  p_eff_DIC = .x$dic$p.eff
)) %>%
  mutate(
    delta_WAIC = WAIC - min(WAIC),
    delta_DIC = DIC - min(DIC)
  ) %>%
  arrange(WAIC)

# Afficher les résultats
print(model_pelagic_comparison)



###----Code to export table-----
library(dplyr)
library(gt)
library(purrr)

make_gt_model_comparison <- function(model_comparison,
                                     title = "INLA model selection",
                                     subtitle = NULL) {
  
  # 1. Préparer les données
  df <- model_comparison %>%
    mutate(
      Model = as.character(Model),
      
      delta_WAIC = WAIC - min(WAIC, na.rm = TRUE),
      delta_DIC = DIC - min(DIC, na.rm = TRUE)
    ) %>%
    arrange(WAIC)
  
  # 2. Construire le tableau
  table_gt <- df %>%
    gt() %>%
    
    # Titre
    tab_header(
      title = md(paste0("**", title, "**")),
      subtitle = subtitle
    ) %>%
    
    # Groupes de colonnes
    tab_spanner(
      label = "Model fit",
      columns = c(WAIC, DIC)
    ) %>%
    
    tab_spanner(
      label = "Effective parameters",
      columns = c(p_eff_WAIC, p_eff_DIC)
    ) %>%
    
    tab_spanner(
      label = "Model comparison",
      columns = c(delta_WAIC, delta_DIC)
    ) %>%
    
    # Noms des colonnes
    cols_label(
      Model = "Model",
      WAIC = "WAIC",
      DIC = "DIC",
      p_eff_WAIC = "pWAIC",
      p_eff_DIC = "pDIC",
      delta_WAIC = html("&Delta;WAIC"),
      delta_DIC = html("&Delta;DIC")
    ) %>%
    
    # Format des valeurs
    fmt_number(
      columns = c(WAIC, DIC),
      decimals = 2
    ) %>%
    
    fmt_number(
      columns = c(p_eff_WAIC, p_eff_DIC),
      decimals = 1
    ) %>%
    
    fmt_number(
      columns = c(delta_WAIC, delta_DIC),
      decimals = 3
    ) %>%
    
    # Alignement
    cols_align(
      align = "left",
      columns = Model
    ) %>%
    
    cols_align(
      align = "center",
      columns = c(
        WAIC, DIC,
        p_eff_WAIC, p_eff_DIC,
        delta_WAIC, delta_DIC
      )
    ) %>%
    
    # Modèles avec Delta WAIC < 2
    tab_style(
      style = cell_fill(color = "#F2F4F5"),
      locations = cells_body(
        rows = delta_WAIC > 0 & delta_WAIC < 2
      )
    ) %>%
    
    # Meilleur modèle selon le WAIC
    tab_style(
      style = list(
        cell_fill(color = "#E3F2EC"),
        cell_text(weight = "bold")
      ),
      locations = cells_body(
        rows = delta_WAIC < 1e-8
      )
    ) %>%
    
    # Meilleur DIC en gras
    tab_style(
      style = cell_text(weight = "bold"),
      locations = cells_body(
        columns = DIC,
        rows = delta_DIC < 1e-8
      )
    ) %>%
    
    # Style général
    tab_options(
      table.background.color = "white",
      
      heading.background.color = "white",
      
      column_labels.background.color = "#EAEDEF",
      
      table.border.top.color = "#34495E",
      table.border.bottom.color = "#34495E",
      
      table.font.names = c(
        "Arial", "Helvetica", "sans-serif"
      ),
      
      table.font.size = 12,
      
      data_row.padding = px(9)
    ) %>%
    
    # Note explicative
    tab_source_note(
      source_note = md(
        "Models are ranked by increasing WAIC. 
        Green shading identifies the lowest WAIC; 
        light-grey shading indicates models with 0 < ΔWAIC < 2.
        Bold DIC values indicate the lowest DIC."
      )
    )
  
  return(table_gt)
}

table_pelagic <- make_gt_model_comparison(
  model_pelagic_comparison,
  title = "Model on ontogenetic diversity - Pelagic assemblages",
  subtitle = "INLA model selection based on WAIC and DIC"
)

table_pelagic

table_benthic <- make_gt_model_comparison(
  model_benthic_comparison,
  title = "Model on ontogenetic diversity - Demerso-Benthic assemblages",
  subtitle = "INLA model selection based on WAIC and DIC"
)

table_benthic