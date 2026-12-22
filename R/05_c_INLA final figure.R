library(tidyverse)
library(ggplot2)
library(ggtext)

# Chemins pelagic models
#model_mean_p_mat <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Pelagic Model Selection/INLA_model_Pelagic_final_model.rds")
#model_ontogeny <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Pelagic/INLA_model_shanon_Pelagic_final_model_notfull.rds")

# Chemins benthic models
model_mean_p_mat <- readRDS("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Benthic Model Selection/INLA_model_Benthic_final_model.rds")
model_ontogeny <- readRDS("~/Sea_of_immaturity/outputs/Model Shannon/Models Benthic/INLA_model_shanon_Benthic_final_model_notfull.rds")

models <- list(
  "Mean_p_mat" = model_mean_p_mat,
  "Ontogenetic diversity" = model_ontogeny
)

extract_coeffs <- function(model, method) {
  
  coeffs <- model$summary.fixed %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(term != "(Intercept)") %>%
    transmute(
      Method = method,
      term,
      mean = mean,
      lower = `0.025quant`,
      upper = `0.975quant`
    ) %>%
    mutate(
      
      type = case_when(
        grepl("^protection_status", term) ~ "Protection Status",
        grepl("^latitudinal_zone", term) ~ "Latitudinal Contrasts",
        TRUE ~ "Environment"
      ),
      
      var = case_when(
        term == "latitudinal_zoneTemperate" ~
          "Temperate - Subtropical",
        
        term == "latitudinal_zoneTropical" ~
          "Tropical - Subtropical",
        
        grepl("^protection_status", term) ~
          sub("^protection_status", "", term),
        
        term == "depth" ~ "Survey depth",
        term == "sst_av_7d" ~ "SST (av 7 days)",
        term == "chlorophyll_av" ~ "Chlorophyll (av 7 days)",
        term == "distance_to_coast" ~ "Distance to coast",
        term == "distance_to_port" ~ "Distance to port",
        term == "TotalGravity" ~ "Total Gravity",
        term == "mean_vuln_fishing" ~ "Mean vuln to fishing",
        term == "sst_av_3y" ~ "SST (av 3 years)",
        term == "bottom_depth" ~ "Bottom depth",
        
        TRUE ~ term
      )
    )
  
  # Ajouter la catégorie de référence
  if (any(grepl("^protection_status", coeffs$term))) {
    
    ref_row <- tibble(
      Method = method,
      term = "protection_statusout",
      mean = 0,
      lower = NA_real_,
      upper = NA_real_,
      type = "Protection Status",
      var = "out"
    )
    
    coeffs <- bind_rows(coeffs, ref_row)
  }
  
  return(coeffs)
}

# Extraire automatiquement les deux modèles
coeffs_all <- purrr::imap_dfr(
  models,
  extract_coeffs
)

#Contrast entre Temperate et tropical
library(INLA)
library(dplyr)
library(tibble)

extract_Temp_Trop <- function(model, method, n_samples = 2000) {
  
  # Vérifier les coefficients
  terms <- c(
    "latitudinal_zoneTemperate",
    "latitudinal_zoneTropical"
  )
  
  if (!all(terms %in% rownames(model$summary.fixed))) {
    stop(
      paste("Coefficients latitudinaux manquants :", method)
    )
  }
  
  # 1. Utiliser une combinaison linéaire déjà estimée
  lc <- model$summary.lincomb.derived
  
  if (!is.null(lc) &&
      "Temperate_vs_Tropical" %in% rownames(lc)) {
    
    s <- lc["Temperate_vs_Tropical", ]
    
    return(tibble(
      Method = method,
      term = "Temperate_vs_Tropical",
      mean = s[["mean"]],
      lower = s[["0.025quant"]],
      upper = s[["0.975quant"]],
      type = "Latitudinal Contrasts",
      var = "Temperate - Tropical"
    ))
  }
  
  # 2. Sinon, échantillonner la distribution postérieure jointe
  if (is.null(model$misc$configs)) {
    stop(
      paste(
        "Le modèle", method,
        "ne contient ni contraste pré-calculé",
        "ni configurations postérieures (config = TRUE)."
      )
    )
  }
  
  samples <- inla.posterior.sample(
    n = n_samples,
    result = model
  )
  
  diff_samples <- inla.posterior.sample.eval(
    function() {
      latitudinal_zoneTemperate -
        latitudinal_zoneTropical
    },
    samples
  )
  
  diff_samples <- as.numeric(diff_samples)
  
  tibble(
    Method = method,
    term = "Temperate_vs_Tropical",
    mean = mean(diff_samples),
    lower = unname(quantile(diff_samples, 0.025)),
    upper = unname(quantile(diff_samples, 0.975)),
    type = "Latitudinal Contrasts",
    var = "Temperate - Tropical"
  )
}

# Extraire les contrastes
contrasts_Temp_Trop <- purrr::imap_dfr(
  models,
  extract_Temp_Trop
)

# Afficher les résultats
print(contrasts_Temp_Trop)

# Ajouter les contrastes aux coefficients
coeffs_all <- bind_rows(
  coeffs_all,
  contrasts_Temp_Trop
)

# Signification des effets
coeffs_all <- coeffs_all %>%
  mutate(
    Significance = case_when(
      is.na(lower) ~ "Reference",
      upper < 0 ~ "Negative",
      lower > 0 ~ "Positive",
      TRUE ~ "NS"
    ),
    
    var = case_when(
      var == "high" ~ "High",
      var == "medium" ~ "Medium",
      var == "low" ~ "Low",
      var == "out" ~ "Out",
      TRUE ~ var
    ),
    
    Method = factor(
      Method,
      levels = c("Mean_p_mat", "Ontogenetic diversity")
    ),
    
    type = factor(
      type,
      levels = c(
        "Latitudinal Contrasts",
        "Environment",
        "Protection Status"
      )
    )
  )


# Ordre des variables
all_vars_order <- c(
  
  # Latitude
  "Temperate - Subtropical",
  "Temperate - Tropical",
  "Tropical - Subtropical",
  
  # Environnement
  "SST (av 7 days)",
  "SST (av 3 years)",
  "Chlorophyll (av 7 days)",
  "Distance to coast",
  "Distance to port",
  "Total Gravity",
  "GDP",
  "Mean vuln to fishing",
  "Survey depth",
  "Bottom depth",
  
  # Protection
  "High",
  "Medium",
  "Low",
  "Out"
)

# Ajouter les éventuelles variables supplémentaires
all_vars_order <- c(
  all_vars_order,
  setdiff(unique(coeffs_all$var), all_vars_order)
)

coeffs_all <- coeffs_all %>%
  mutate(
    var = factor(
      var,
      levels = rev(all_vars_order)
    )
  )


# Transformation asinh
k <- 0.01

coeffs_all <- coeffs_all %>%
  mutate(
    mean_plot = asinh(mean / k),
    lower_plot = asinh(lower / k),
    upper_plot = asinh(upper / k)
  )


library(ggplot2)

###---- Plot Benthic model----
plot_global_benthic_model <- ggplot(
  coeffs_all,
  aes(x = mean_plot, y = var)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey45",
    linewidth = 0.5
  ) +
  geom_segment(
    aes(x = lower_plot, xend = upper_plot, yend = var),
    linewidth = 0.9,
    colour = "grey20",
    na.rm = TRUE
  ) +
  geom_point(
    aes(shape = type, fill = Significance),
    size = 3.6,
    colour = "black",
    stroke = 0.6
  ) +
  scale_shape_manual(
    name = "Variable type",
    values = c(
      "Environment" = 21,
      "Protection Status" = 22,
      "Latitudinal Contrasts" = 23
    )
  ) +
  scale_fill_manual(
    name = "Posterior effect",
    values = c(
      "Negative" = "#D53E00",
      "Positive" = "#0072B2",
      "NS" = "grey70",
      "Reference" = "white"
    ),
    breaks = c("Negative", "Positive", "NS", "Reference"),
    labels = c("Negative", "Positive", "95% CrI includes zero", "Reference")
  ) +
  scale_x_continuous(
    labels = function(x) {
      format(signif(k * sinh(x), 2), trim = TRUE)
    }
  ) +
  facet_grid(
    rows = vars(type),
    cols = vars(Method),
    scales = "free_y",
    space = "free_y",
    switch = "y",
    labeller = labeller(
      Method = as_labeller(
        c(
          "Mean_p_mat" = "bar(P[plain(mat)])",
          "Ontogenetic diversity" = '"Ontogenetic diversity"'
        ),
        default = label_parsed
      )
    )
  ) +
  labs(
    title = "Global Demerso-Benthic models",
    subtitle = "RLS and BRUVS benthic data",
    x = "Posterior coefficient (95% CrI)",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text.x = element_text(
      size = 14,
      hjust = 0.5,
      margin = margin(t = 6, b = 6)
    ),
    strip.text.y.left = element_text(
      angle = 90,
      face = "bold",
      size = 10
    ),
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey95", colour = NA),
    
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11, colour = "grey40"),
    
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 11),
    
    panel.spacing.x = grid::unit(1.5, "lines"),
    panel.spacing.y = grid::unit(1, "lines"),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10)
  ) +
  guides(
    fill = guide_legend(
      order = 1,
      override.aes = list(
        shape = 21, size = 4, colour = "black", stroke = 0.6
      )
    ),
    shape = guide_legend(
      order = 2,
      override.aes = list(fill = "white", colour = "black", size = 4)
    )
  )

plot_global_benthic_model

###----Plot pelagic model ----

plot_global_pelagic_model <- ggplot(
  coeffs_all,
  aes(x = mean_plot, y = var)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey45",
    linewidth = 0.5
  ) +
  geom_segment(
    aes(x = lower_plot, xend = upper_plot, yend = var),
    linewidth = 0.9,
    colour = "grey20",
    na.rm = TRUE
  ) +
  geom_point(
    aes(shape = type, fill = Significance),
    size = 3.6,
    colour = "black",
    stroke = 0.6
  ) +
  scale_shape_manual(
    name = "Variable type",
    values = c(
      "Environment" = 21,
      "Protection Status" = 22,
      "Latitudinal Contrasts" = 23
    )
  ) +
  scale_fill_manual(
    name = "Posterior effect",
    values = c(
      "Negative" = "#D53E00",
      "Positive" = "#0072B2",
      "NS" = "grey70",
      "Reference" = "white"
    ),
    breaks = c("Negative", "Positive", "NS", "Reference"),
    labels = c("Negative", "Positive", "95% CrI includes zero", "Reference")
  ) +
  scale_x_continuous(
    labels = function(x) {
      format(signif(k * sinh(x), 2), trim = TRUE)
    }
  ) +
  facet_grid(
    rows = vars(type),
    cols = vars(Method),
    scales = "free_y",
    space = "free_y",
    switch = "y",
    labeller = labeller(
      Method = as_labeller(
        c(
          "Mean_p_mat" = "bar(P[plain(mat)])",
          "Ontogenetic diversity" = '"Ontogenetic diversity"'
        ),
        default = label_parsed
      )
    )
  ) +
  labs(
    title = "Pelagic models",
    subtitle = "BRUVS pelagic data",
    x = "Posterior coefficient (95% CrI)",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text.x = element_text(
      size = 14,
      hjust = 0.5,
      margin = margin(t = 6, b = 6)
    ),
    strip.text.y.left = element_text(
      angle = 90,
      face = "bold",
      size = 10
    ),
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey95", colour = NA),
    
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11, colour = "grey40"),
    
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 11),
    
    panel.spacing.x = grid::unit(1.5, "lines"),
    panel.spacing.y = grid::unit(1, "lines"),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10)
  ) +
  guides(
    fill = guide_legend(
      order = 1,
      override.aes = list(
        shape = 21, size = 4, colour = "black", stroke = 0.6
      )
    ),
    shape = guide_legend(
      order = 2,
      override.aes = list(fill = "white", colour = "black", size = 4)
    )
  )

plot_global_pelagic_model

### ---- Supp info ----

## R² global

# Valeurs ajustées
# Vérifier que ces indices correspondent aux observations
get_R2_INLA <- function(model, n_obs) {
  
  # Valeurs ajustées des observations
  mu <- model$summary.fitted.values$mean[
    seq_len(n_obs)
  ]
  
  # Variance ajustée
  var_fitted <- var(mu)
  
  # Variance résiduelle
  precision_marginal <- model$marginals.hyperpar[["Precision for the Gaussian observations"]]
  
  var_residual <- INLA::inla.emarginal(
    function(precision) 1 / precision,
    precision_marginal
  )
  
  # R²
  R2 <- var_fitted /
    (var_fitted + var_residual)
  
  return(tibble::tibble(
    R2 = R2,
    Variance_fitted = var_fitted,
    Variance_residual = var_residual
  ))
}

# Modèle demerso-benthique
get_R2_INLA(
  model_mean_p_mat,
  n_obs = 807
)

# Modèle pélagique
get_R2_INLA(
  model_ontegeny,
  n_obs = 807
)

##Analyse des probabilités postérieures
library(INLA)
library(dplyr)
library(purrr)
library(tibble)

# Fonction pour résumer une distribution marginale
summarize_posterior <- function(marg, term) {
  
  p_neg <- INLA::inla.pmarginal(0, marg)
  
  tibble(
    term = term,
    Estimate = INLA::inla.emarginal(function(x) x, marg),
    CI_lower = INLA::inla.qmarginal(0.025, marg),
    CI_upper = INLA::inla.qmarginal(0.975, marg),
    P_positive = 1 - p_neg,
    P_negative = p_neg
  )
}


# Fonction principale
get_posterior_probs <- function(model, n_samples = 10000) {
  
  # 1. Identifier les coefficients d'intérêt
  terms <- grep(
    "^(protection_status|latitudinal_zone)",
    names(model$marginals.fixed),
    value = TRUE
  )
  
  # 2. Calculer les probabilités postérieures
  results <- map_dfr(terms, function(term) {
    
    summarize_posterior(
      marg = model$marginals.fixed[[term]],
      term = term
    )
    
  })
  
  # 3. Contraste Temperate - Tropical
  lat_terms <- c(
    "latitudinal_zoneTemperate",
    "latitudinal_zoneTropical"
  )
  
  if (all(lat_terms %in% names(model$marginals.fixed))) {
    
    # Vérifier si le contraste est déjà calculé
    lc <- model$marginals.lincomb.derived
    
    if (!is.null(lc) &&
        "Temperate_vs_Tropical" %in% names(lc)) {
      
      contrast <- summarize_posterior(
        lc[["Temperate_vs_Tropical"]],
        "Temperate_vs_Tropical"
      )
      
    } else if (!is.null(model$misc$configs)) {
      
      # Échantillonnage de la distribution jointe
      samples <- INLA::inla.posterior.sample(
        n = n_samples,
        result = model
      )
      
      diff_samples <- INLA::inla.posterior.sample.eval(
        function() {
          latitudinal_zoneTemperate -
            latitudinal_zoneTropical
        },
        samples,
        return.matrix = TRUE
      )
      
      diff_samples <- as.numeric(diff_samples)
      
      contrast <- tibble(
        term = "Temperate_vs_Tropical",
        Estimate = mean(diff_samples),
        CI_lower = unname(quantile(diff_samples, 0.025)),
        CI_upper = unname(quantile(diff_samples, 0.975)),
        P_positive = mean(diff_samples > 0),
        P_negative = mean(diff_samples < 0)
      )
      
    } else {
      
      warning(
        "Temperate - Tropical non calculé : ",
        "configurations postérieures indisponibles."
      )
      
      contrast <- NULL
    }
    
    results <- bind_rows(results, contrast)
  }
  
  # 4. Renommer les contrastes
  results <- results %>%
    mutate(
      
      Category = case_when(
        grepl("^protection_status", term) ~ "Protection",
        TRUE ~ "Latitude"
      ),
      
      Contrast = case_when(
        term == "latitudinal_zoneTemperate" ~
          "Temperate - Subtropical",
        
        term == "latitudinal_zoneTropical" ~
          "Tropical - Subtropical",
        
        term == "Temperate_vs_Tropical" ~
          "Temperate - Tropical",
        
        grepl("^protection_status", term) ~
          paste0(
            sub("^protection_status", "", term),
            " - out"
          ),
        
        TRUE ~ term
      ),
      
      # Direction la plus probable
      Direction = if_else(
        P_positive >= 0.5,
        "Positive",
        "Negative"
      ),
      
      # Probabilité associée à cette direction
      P_direction = pmax(P_positive, P_negative)
      
    ) %>%
    select(
      Category,
      Contrast,
      Estimate,
      CI_lower,
      CI_upper,
      P_positive,
      P_negative,
      Direction,
      P_direction
    )
  
  return(results)
}

posterior_results <- imap_dfr(
  models,
  ~ get_posterior_probs(.x) %>%
    mutate(Habitat = .y, .before = 1)
)

print(posterior_results)

library(gt)

table_posterior <- posterior_results %>%
  select(
    Habitat,
    Contrast,
    Estimate,
    CI_lower,
    CI_upper,
    P_positive,
    P_negative
  ) %>%
  
  gt(groupname_col = "Habitat") %>%
  
  tab_header(
    title = md(
      "**Posterior probabilities for the demerso-benthic models**"
    ),
    subtitle = "RLS and Benthic BRUVS data"
  ) %>%
  
  tab_spanner(
    label = "Posterior estimates",
    columns = c(Estimate, CI_lower, CI_upper)
  ) %>%
  
  tab_spanner(
    label = "Posterior probabilities",
    columns = c(P_positive, P_negative)
  ) %>%
  
  cols_label(
    Contrast = "Contrast",
    Estimate = "Mean",
    CI_lower = "2.5%",
    CI_upper = "97.5%",
    P_positive = html("P(&Delta; > 0)"),
    P_negative = html("P(&Delta; < 0)")
  ) %>%
  
  fmt_number(
    columns = c(
      Estimate,
      CI_lower,
      CI_upper,
      P_positive,
      P_negative
    ),
    decimals = 3
  ) %>%
  
  tab_options(
    table.font.size = 12,
    data_row.padding = px(8),
    column_labels.background.color = "#EAEDEF"
  )

table_posterior