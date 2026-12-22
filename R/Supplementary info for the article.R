pkgs <- c("here", "dplyr", "ggplot2", "slam",
          "pbmcapply", "patchwork", "ggplot2",
          "tibble", "stringr", "hrbrthemes", "randomForest", "ranger", "caret", "ggpubr", "pheatmap", "tidyverse", "plotly")
nip <- pkgs[!(pkgs %in% installed.packages())]
nip <- lapply(nip, install.packages, dependencies = TRUE)
ip   <- unlist(lapply(pkgs, require, character.only = TRUE, quietly = TRUE))

library(ggplot2)
library(dplyr)

load("~/Sea_of_immaturity/data/derived_data/P_mat_w_simpson.Rdata")

### ---- General addings to the paper ----

###---Check the range of predicted Lengthmat vs observed Lengthmat

load("~/Sea_of_immaturity/outputs/final_outputs/LengthMat_predicted.Rdata")
load("~/Sea_of_immaturity/outputs/final_outputs/LengthMat_observed.Rdata")

min(data_rf_known$Lm_min)
max(data_rf_known$Lm_max)

# All predictions are contained in this range. 

# What is the range of predicted values though ?
LengthMat_onlypredicted <- LengthMat_predicted[!(LengthMat_predicted$species_name%in%data_rf_known$species_name),]
min(LengthMat_onlypredicted$Lm_min)
max(LengthMat_onlypredicted$Lm_max)

###---Percentages of families, and species considered in the observed LengthMat

length(data_rf_known$species_name)/length(LengthMat_predicted$species_name)
#10.7 % of species

length(unique(data_rf_known$Family))/length(unique(LengthMat_predicted$Family))
#41.7 % Of families represented

### ----- Work on data sets comparisons ------

## ---- 1. Comparabilité des distributions ----

library(dplyr)
library(ggplot2)

my_colors <- c(
  "bruvs_benthic" = "#1976D2",
  "rls" = "#F57C00",
  "bruvs_pelagic" = "#64B5F6"
)

# Ordre et noms des méthodes
source_labels <- c(
  "rls" = "RLS",
  "bruvs_benthic" = "Benthic BRUVS",
  "bruvs_pelagic" = "Pelagic BRUVS"
)

P_mat <- P_mat %>%
  mutate(
    Source = factor(
      as.character(Source),
      levels = c("rls", "bruvs_benthic", "bruvs_pelagic")
    )
  )

# Résumé statistique
Pmat_data_summary <- P_mat %>%
  group_by(Source) %>%
  summarise(
    n = sum(!is.na(mean_p_maturity)),
    mean = mean(mean_p_maturity, na.rm = TRUE),
    median = median(mean_p_maturity, na.rm = TRUE),
    sd = sd(mean_p_maturity, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    mean_label = paste0("Mean = ", round(mean, 2))
  )

# Distribution
plot_distrib_mean <- ggplot(
  P_mat,
  aes(x = mean_p_maturity, fill = Source)
) +
  
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 30,
    color = "black",
    alpha = 0.6
  ) +
  
  geom_density(
    aes(color = Source),
    linewidth = 1,
    fill = NA,
    na.rm = TRUE
  ) +
  
  # Ligne verticale de la moyenne
  geom_vline(
    data = Pmat_data_summary,
    aes(xintercept = mean),
    color = "red",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  
  # Afficher la moyenne
  geom_text(
    data = Pmat_data_summary,
    aes(
      x = mean,
      y = Inf,
      label = mean_label
    ),
    inherit.aes = FALSE,
    color = "red3",
    fontface = "bold",
    size = 3.8,
    vjust = 1.5,
    hjust = -0.1
  ) +
  
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  
  facet_wrap(
    ~Source,
    nrow = 1,
    labeller = labeller(Source = source_labels)
  ) +
  
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  
  labs(
    title = "Distribution of mean maturity probability among assemblages",
    x = expression(bar(P)[mat]),
    y = "Density"
  ) +
  
  theme_minimal(base_size = 12) +
  
  theme(
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

plot_distrib_mean

# --Test de Wilcoxon-- 
# Test non paramétrique de comparaison 2 a 2

pairwise.wilcox.test(
  x = P_mat$mean_p_maturity,
  g = P_mat$Source,
  p.adjust.method = "holm"
)

# --Test de Kolmogorov-Smirnov--
# Test paramétrique de ressemblance des distributions qui permet d'évaluer une distance entre les distributions

# Préparer les données
rls <- P_mat %>%
  filter(Source == "rls") %>%
  pull(mean_p_maturity) %>%
  na.omit()

bruvs_benthic <- P_mat %>%
  filter(Source == "bruvs_benthic") %>%
  pull(mean_p_maturity) %>%
  na.omit()

bruvs_pelagic <- P_mat %>%
  filter(Source == "bruvs_pelagic") %>%
  pull(mean_p_maturity) %>%
  na.omit()

# Comparaisons
ks_rls_benthic <- ks.test(
  rls,
  bruvs_benthic
)

ks_rls_pelagic <- ks.test(
  rls,
  bruvs_pelagic
)

ks_benthic_pelagic <- ks.test(
  bruvs_benthic,
  bruvs_pelagic
)

# Résultats
ks_rls_benthic
ks_rls_pelagic
ks_benthic_pelagic

# Fonctions de répartition cumulées
plot_ecdf <- ggplot(
  P_mat,
  aes(
    x = mean_p_maturity,
    color = Source
  )
) +
  stat_ecdf(
    linewidth = 1.2
  ) +
  scale_color_manual(values = my_colors) +
  theme_minimal() +
  labs(
    title = "Cumulative distributions of mean maturity probability",
    x = expression(bar(P)[mat]),
    y = "Cumulative probability",
    color = "Sampling method"
  ) +
  theme(
    text = element_text(size = 13),
    legend.position = "bottom"
  )

plot_ecdf

# --Wasserstein_distance--
library(transport)

# Distance de Wasserstein
wasserstein_rls_benthic <- wasserstein1d(
  rls,
  bruvs_benthic
)

wasserstein_rls_pelagic <- wasserstein1d(
  rls,
  bruvs_pelagic
)

wasserstein_benthic_pelagic <- wasserstein1d(
  bruvs_benthic,
  bruvs_pelagic
)

# Résumé
wasserstein_results <- data.frame(
  Comparison = c(
    "RLS vs BRUVS benthic",
    "RLS vs BRUVS pelagic",
    "BRUVS benthic vs BRUVS pelagic"
  ),
  Wasserstein_distance = c(
    wasserstein_rls_benthic,
    wasserstein_rls_pelagic,
    wasserstein_benthic_pelagic
  )
)

wasserstein_results

# -- Boostrap pour intervalle de confiance disstance ce Wasserstein -- 
library(purrr)
library(tidyr)
library(transport)

set.seed(123)

# Préparer les données
Pmat_boot <- P_mat %>%
  select(Province, Source, mean_p_maturity) %>%
  filter(
    !is.na(Province),
    !is.na(Source),
    !is.na(mean_p_maturity)
  )

# Fonction pour calculer les distances
calculate_wasserstein <- function(data) {
  
  rls <- data %>%
    filter(Source == "rls") %>%
    pull(mean_p_maturity)
  
  benthic <- data %>%
    filter(Source == "bruvs_benthic") %>%
    pull(mean_p_maturity)
  
  pelagic <- data %>%
    filter(Source == "bruvs_pelagic") %>%
    pull(mean_p_maturity)
  
  # Vérifier que les trois sources sont présentes
  if (min(length(rls), length(benthic), length(pelagic)) == 0) {
    return(c(
      RLS_Benthic = NA_real_,
      RLS_Pelagic = NA_real_,
      Benthic_Pelagic = NA_real_
    ))
  }
  
  c(
    RLS_Benthic = wasserstein1d(rls, benthic),
    RLS_Pelagic = wasserstein1d(rls, pelagic),
    Benthic_Pelagic = wasserstein1d(benthic, pelagic)
  )
}

# Distances observées
observed_distances <- calculate_wasserstein(Pmat_boot)

# Liste des provinces
provinces <- unique(Pmat_boot$Province)
n_provinces <- length(provinces)

# Bootstrap par province
n_boot <- 2000

bootstrap_results <- map_dfr(seq_len(n_boot), function(i) {
  
  # Tirer des provinces avec remise
  sampled_provinces <- sample(
    provinces,
    size = n_provinces,
    replace = TRUE
  )
  
  # Conserver les assemblages de chaque province tirée
  boot_data <- map_dfr(sampled_provinces, function(p) {
    Pmat_boot %>%
      filter(Province == p)
  })
  
  # Calculer les distances
  distances <- calculate_wasserstein(boot_data)
  
  tibble(
    iteration = i,
    Comparison = names(distances),
    W1 = as.numeric(distances)
  )
})

# Intervalles de confiance
wasserstein_boot_summary <- bootstrap_results %>%
  group_by(Comparison) %>%
  summarise(
    CI_lower = quantile(W1, 0.025, na.rm = TRUE),
    CI_upper = quantile(W1, 0.975, na.rm = TRUE),
    n_valid = sum(!is.na(W1)),
    .groups = "drop"
  ) %>%
  mutate(
    W1_observed = observed_distances[Comparison]
  ) %>%
  select(
    Comparison,
    W1_observed,
    CI_lower,
    CI_upper,
    n_valid
  )

wasserstein_boot_summary

# Tableau récap

library(tibble)

# Résultats des tests KS
ks_results <- tibble(
  Comparison = c(
    "RLS_Benthic",
    "RLS_Pelagic",
    "Benthic_Pelagic"
  ),
  KS_D = c(
    unname(ks_rls_benthic$statistic),
    unname(ks_rls_pelagic$statistic),
    unname(ks_benthic_pelagic$statistic)
  ),
  KS_pvalue = c(
    ks_rls_benthic$p.value,
    ks_rls_pelagic$p.value,
    ks_benthic_pelagic$p.value
  )
)

# Fusion avec les résultats du bootstrap
comparison_table <- wasserstein_boot_summary %>%
  left_join(ks_results, by = "Comparison") %>%
  mutate(
    Comparison = recode(
      Comparison,
      "RLS_Benthic" = "RLS vs BRUVS benthic",
      "RLS_Pelagic" = "RLS vs BRUVS pelagic",
      "Benthic_Pelagic" = "BRUVS benthic vs BRUVS pelagic"
    )
  ) %>%
  select(
    Comparison,
    KS_D,
    KS_pvalue,
    W1_observed,
    CI_lower,
    CI_upper
  )

comparison_table

library(gt)
library(tidyr)
library(dplyr)

table_article <- comparison_table %>%
  mutate(
    KS_pvalue = ifelse(
      KS_pvalue < 0.001,
      "< 0.001",
      sprintf("%.3f", KS_pvalue)
    ),
    Wasserstein = sprintf(
      "%.3f [%.3f–%.3f]",
      W1_observed,
      CI_lower,
      CI_upper
    )
  ) %>%
  dplyr::select(
    Comparison,
    KS_D,
    KS_pvalue,
    Wasserstein
  ) %>%
  gt() %>%
  tab_header(
    title = "Comparison of maturity probability distributions",
    subtitle = "Kolmogorov–Smirnov tests and Wasserstein distances"
  ) %>%
  cols_label(
    Comparison = "Sampling methods",
    KS_D = "KS statistic (D)",
    KS_pvalue = "p-value",
    Wasserstein = "Wasserstein distance (95% CI)"
  ) %>%
  fmt_number(
    columns = KS_D,
    decimals = 3
  ) %>%
  tab_source_note(
    source_note = "95% confidence intervals were estimated using 2,000 province-level bootstrap replicates."
  )

table_article

gtsave(
  table_article,
  "~/Sea_of_immaturity/figures/Supp figures/Table_comparison_sampling_methods.html"
)


## ---- 2. Comparaison des zones géographiques ----

library(dplyr)
library(tidyr)
# --- 2.1 Provinces en commun ----
P_mat %>%
    group_by(Source) %>%
    summarise(
    n_assemblages = n(),
    n_provinces = n_distinct(Province),
    .groups = "drop"
    )

province_overlap <- P_mat %>%
  count(Province, Source) %>%
  pivot_wider(
    names_from = Source,
    values_from = n,
    values_fill = 0
  ) %>%
  mutate(
    RLS_Benthic = rls > 0 & bruvs_benthic > 0,
    RLS_Pelagic = rls > 0 & bruvs_pelagic > 0,
    Benthic_Pelagic = bruvs_benthic > 0 & bruvs_pelagic > 0
  )

province_overlap %>%
  summarise(
    RLS_Benthic = sum(RLS_Benthic),
    RLS_Pelagic = sum(RLS_Pelagic),
    Benthic_Pelagic = sum(Benthic_Pelagic)
  )

# ----2.2 cellules en commun (2°x 2 grid) ----

library(dplyr)
library(tidyr)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)

# Taille des cellules en degrés
grid_size <- 2

# Attribution des cellules
site_data <- P_mat %>%
  filter(
    !is.na(longitude),
    !is.na(latitude),
    !is.na(Source)
  ) %>%
  mutate(
    longitude_grid = floor(
      (longitude + 180) / grid_size
    ) * grid_size - 180,
    latitude_grid = floor(
      (latitude + 90) / grid_size
    ) * grid_size - 90,
    cell_id = paste(
      longitude_grid,
      latitude_grid,
      sep = "_"
    )
  )

# Nombre d'assemblages par cellule et source
cell_source <- site_data %>%
  count(
    cell_id,
    longitude_grid,
    latitude_grid,
    Source,
    name = "n_assemblages"
  )


cell_categories <- cell_source %>%
  group_by(
    cell_id,
    longitude_grid,
    latitude_grid
  ) %>%
  summarise(
    has_rls = any(Source == "rls"),
    has_benthic = any(Source == "bruvs_benthic"),
    has_pelagic = any(Source == "bruvs_pelagic"),
    n_assemblages = sum(n_assemblages),
    .groups = "drop"
  ) %>%
  mutate(
    category = case_when(
      has_rls & has_benthic & has_pelagic ~
        "All three",
      has_rls & has_benthic ~
        "RLS + Benthic",
      has_rls & has_pelagic ~
        "RLS + Pelagic",
      has_benthic & has_pelagic ~
        "Benthic + Pelagic",
      has_rls ~ "RLS only",
      has_benthic ~ "Benthic only",
      has_pelagic ~ "Pelagic only"
    ),
    category = factor(
      category,
      levels = c(
        "RLS only",
        "Benthic only",
        "Pelagic only",
        "RLS + Benthic",
        "RLS + Pelagic",
        "Benthic + Pelagic",
        "All three"
      )
    )
  )

# Map 

world <- ne_countries(
  scale = "medium",
  returnclass = "sf"
)

cell_sf <- cell_categories %>%
  st_as_sf(
    coords = c(
      "longitude_grid",
      "latitude_grid"
    ),
    crs = 4326,
    remove = FALSE
  ) %>%
  st_geometry() # Géométries temporaires

# Création de vrais polygones de grille
cell_polygons <- cell_categories %>%
  rowwise() %>%
  mutate(
    geometry = list(
      st_polygon(list(matrix(
        c(
          longitude_grid, latitude_grid,
          longitude_grid + grid_size, latitude_grid,
          longitude_grid + grid_size, latitude_grid + grid_size,
          longitude_grid, latitude_grid + grid_size,
          longitude_grid, latitude_grid
        ),
        ncol = 2,
        byrow = TRUE
      )))
    )
  ) %>%
  ungroup()

cell_sf <- st_sf(
  cell_polygons %>% select(-geometry),
  geometry = st_sfc(
    cell_polygons$geometry,
    crs = 4326
  )
)

colors_sources <- c(
  "RLS only" = "#E69F00",
  "Benthic only" = "#56B4E9",
  "Pelagic only" = "#0072B2",
  "RLS + Benthic" = "#79B86C",
  "RLS + Pelagic" = "#A77CC7",
  "Benthic + Pelagic" = "#D99064",
  "All three" = "#C85B83"
)

plot_overlap <- ggplot() +
  geom_sf(
    data = world,
    fill = "grey90",
    color = "white",
    linewidth = 0.15
  ) +
  geom_sf(
    data = cell_sf,
    aes(fill = category),
    color = NA
  ) +
  scale_fill_manual(
    values = colors_sources,
    drop = FALSE
  ) +
  coord_sf(
    xlim = c(-180, 180),
    ylim = c(-60, 75),
    expand = FALSE
  ) +
  theme_classic() +
  labs(
    title = "Geographical overlap between survey methods",
    subtitle = paste0(
      "Grid resolution: ",
      grid_size, "° × ", grid_size, "°"
    ),
    x = "Longitude",
    y = "Latitude",
    fill = "Survey sources"
  ) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 9)
  ) +
  guides(
    fill = guide_legend(nrow = 2, byrow = TRUE)
  )

plot_overlap

# Table summary 

# Résumé des sept catégories
overlap_summary <- cell_categories %>%
  count(category, name = "n_cells", .drop = FALSE) %>%
  mutate(
    percentage = round(
      100 * n_cells / sum(n_cells), 2
    )
  )

print(overlap_summary)

# Comparaisons par paire de sources
source_pairs <- tibble(
  comparison = c(
    "RLS vs Benthic",
    "RLS vs Pelagic",
    "Benthic vs Pelagic"
  ),
  source_1 = c(
    "has_rls", "has_rls", "has_benthic"
  ),
  source_2 = c(
    "has_benthic", "has_pelagic", "has_pelagic"
  )
)

pairwise_overlap <- bind_rows(
  lapply(seq_len(nrow(source_pairs)), function(i) {
    
    x <- cell_categories[[source_pairs$source_1[i]]]
    y <- cell_categories[[source_pairs$source_2[i]]]
    
    n1 <- sum(x)
    n2 <- sum(y)
    shared <- sum(x & y)
    union <- sum(x | y)
    
    tibble(
      comparison = source_pairs$comparison[i],
      n_source_1 = n1,
      n_source_2 = n2,
      n_shared = shared,
      pct_source_1 = round(100 * shared / n1, 2),
      pct_source_2 = round(100 * shared / n2, 2),
      jaccard = round(shared / union, 3)
    )
  })
)

print(pairwise_overlap)

library(gt)
library(tidyr)
library(dplyr)

# Table récap pour article
comparison_table2 <- pairwise_overlap %>%
  mutate(
    Province_shared = case_when(
      comparison == "RLS vs Benthic" ~ sum(province_overlap$RLS_Benthic),
      comparison == "RLS vs Pelagic" ~ sum(province_overlap$RLS_Pelagic),
      comparison == "Benthic vs Pelagic" ~ sum(province_overlap$Benthic_Pelagic)
    )
  )

library(gt)

table_article2 <- comparison_table2 %>%
  select(
    comparison,
    n_shared,
    pct_source_1,
    pct_source_2,
    jaccard,
    Province_shared
  ) %>%
  gt() %>%
  cols_label(
    comparison = "Comparison",
    n_shared = "Shared cells",
    pct_source_1 = "% Source 1",
    pct_source_2 = "% Source 2",
    jaccard = "Jaccard index",
    Province_shared = "Shared provinces"
  ) %>%
  fmt_number(
    columns = c(pct_source_1, pct_source_2),
    decimals = 1,
    pattern = "{x}%"
  ) %>%
  fmt_number(
    columns = jaccard,
    decimals = 3
  ) %>%
  tab_header(
    title = md("**Geographical overlap between survey methods**"),
    subtitle = "Spatial overlap at 2° × 2° grid-cell and biogeographical province scales"
  ) %>%    
  table.width = pct(100)
  tab_source_note(
    source_note = md(
      "Percentages represent the proportion of grid cells from each source shared with the other source."
    )
  ) %>%
  opt_row_striping() %>%
  tab_options(
    table.font.size = px(12),
    heading.title.font.size = px(14),
    heading.subtitle.font.size = px(11),
    table.width = pct(100)
  )

gtsave(
  table_article2,
  "~/Sea_of_immaturity/figures/Supp figures/Table_geographical_overlap.html"
)

## 2.3 ----Comparaison des distributions dans les cellules et provinces qui se recoupent----

library(dplyr)
library(tidyr)
library(purrr)
library(gt)

# À adapter au nom exact de ta colonne dans P_mat
maturity_col <- "mean_p_maturity"

# Préparation des données
analysis_data <- site_data %>%
  transmute(
    Source = as.character(Source),
    Province = as.character(Province),
    cell_id = as.character(cell_id),
    P_maturity = as.numeric(.data[[maturity_col]])
  ) %>%
  filter(
    !is.na(P_maturity),
    P_maturity >= 0,
    P_maturity <= 1
  )

# Définir les comparaisons
comparisons <- list(
  "RLS vs Benthic" = c("rls", "bruvs_benthic"),
  "RLS vs Pelagic" = c("rls", "bruvs_pelagic"),
  "Benthic vs Pelagic" = c("bruvs_benthic", "bruvs_pelagic")
)

# Fonction pour extraire les données communes
get_shared_data <- function(data, source1, source2, spatial_unit) {
  
  data_pair <- data %>%
    filter(
      Source %in% c(source1, source2),
      !is.na(.data[[spatial_unit]]),
      .data[[spatial_unit]] != ""
    )
  
  # Identifier les unités géographiques avec les deux sources
  shared_units <- data_pair %>%
    distinct(.data[[spatial_unit]], Source) %>%
    count(.data[[spatial_unit]], name = "n_sources") %>%
    filter(n_sources == 2) %>%
    pull(all_of(spatial_unit))
  
  # Conserver les assemblages de ces unités
  data_pair %>%
    filter(.data[[spatial_unit]] %in% shared_units)
}

# Fonction pour run le test de Kolmogorov_smirnov
run_ks <- function(data, source1, source2) {
  
  x <- data %>%
    filter(Source == source1) %>%
    pull(P_maturity)
  
  y <- data %>%
    filter(Source == source2) %>%
    pull(P_maturity)
  
  if (length(x) < 2 || length(y) < 2) {
    return(tibble(
      KS_D = NA_real_,
      KS_p_value = NA_real_
    ))
  }
  
  test <- suppressWarnings(
    ks.test(x, y, exact = FALSE)
  )
  
  tibble(
    KS_D = unname(test$statistic),
    KS_p_value = test$p.value
  )
}

# Fonction pour run la distance de Wassertein (avec bootstrap)
wasserstein_1d <- function(x, y) {
  
  x <- sort(x[is.finite(x)])
  y <- sort(y[is.finite(y)])
  
  if (length(x) == 0 || length(y) == 0) {
    return(NA_real_)
  }
  
  # Valeurs uniques ordonnées
  z <- sort(unique(c(x, y)))
  
  if (length(z) < 2) {
    return(0)
  }
  
  # Fonctions de répartition empiriques
  Fx <- findInterval(z[-length(z)], x) / length(x)
  Fy <- findInterval(z[-length(z)], y) / length(y)
  
  # Intégrale de la différence absolue
  sum(diff(z) * abs(Fx - Fy))
}

wasserstein_spatial_boot <- function(
    data,
    source1,
    source2,
    spatial_unit,
    n_boot = 2000
) {
  
  # Données des deux méthodes
  x <- data %>%
    filter(Source == source1) %>%
    pull(P_maturity)
  
  y <- data %>%
    filter(Source == source2) %>%
    pull(P_maturity)
  
  # Distance observée
  W_observed <- wasserstein_1d(x, y)
  
  # Séparer les données par unité spatiale
  spatial_groups <- split(
    data,
    data[[spatial_unit]]
  )
  
  n_units <- length(spatial_groups)
  
  # Bootstrap
  W_boot <- replicate(n_boot, {
    
    # Tirage des unités géographiques avec remise
    sampled_units <- sample(
      seq_len(n_units),
      size = n_units,
      replace = TRUE
    )
    
    # Assemblages des unités tirées
    boot_data <- bind_rows(
      spatial_groups[sampled_units]
    )
    
    x_boot <- boot_data %>%
      filter(Source == source1) %>%
      pull(P_maturity)
    
    y_boot <- boot_data %>%
      filter(Source == source2) %>%
      pull(P_maturity)
    
    wasserstein_1d(x_boot, y_boot)
  })
  
  # Intervalle de confiance percentile
  CI <- quantile(
    W_boot,
    probs = c(0.025, 0.975),
    na.rm = TRUE,
    names = FALSE
  )
  
  tibble(
    W1_observed = W_observed,
    CI_lower = CI[1],
    CI_upper = CI[2],
    n_valid = sum(is.finite(W_boot))
  )
}

# Run des analyses 
set.seed(123)

spatial_comparison_results <- imap_dfr(
  comparisons,
  function(sources, comparison_name) {
    
    map_dfr(
      c("Province", "cell_id"),
      function(unit) {
        
        # Extraction des zones communes
        dat <- get_shared_data(
          analysis_data,
          sources[1],
          sources[2],
          unit
        )
        
        # KS
        ks_result <- run_ks(
          dat,
          sources[1],
          sources[2]
        )
        
        # Wasserstein + bootstrap spatial
        w_result <- wasserstein_spatial_boot(
          dat,
          sources[1],
          sources[2],
          spatial_unit = unit,
          n_boot = 2000
        )
        
        bind_cols(
          tibble(
            Comparison = comparison_name,
            Spatial_scale = ifelse(
              unit == "Province",
              "Shared provinces",
              "Shared cells"
            ),
            n_units = n_distinct(dat[[unit]]),
            n_source1 = sum(dat$Source == sources[1]),
            n_source2 = sum(dat$Source == sources[2])
          ),
          ks_result,
          w_result
        )
      }
    )
  }
)

print(spatial_comparison_results)

spatial_results_gt <- spatial_comparison_results %>%
  mutate(
    Wasserstein_CI = sprintf(
      "%.3f [%.3f–%.3f]",
      W1_observed,
      CI_lower,
      CI_upper
    )
  ) %>%
  select(
    Comparison,
    Spatial_scale,
    n_units,
    n_source1,
    n_source2,
    KS_D,
    KS_p_value,
    Wasserstein_CI
  ) %>%
  gt() %>%
  cols_label(
    Comparison = "Comparison",
    Spatial_scale = "Spatial scale",
    n_units = "Shared units",
    n_source1 = "N Source 1",
    n_source2 = "N Source 2",
    KS_D = "KS (D)",
    KS_p_value = "KS (p-value)",
    Wasserstein_CI = "Wasserstein W₁ [95% CI]"
  ) %>%
  fmt_number(
    columns = KS_D,
    decimals = 3
  ) %>%
  fmt_number(
    columns = KS_p_value,
    decimals = 3
  ) %>%
  tab_header(
    title = md("**Maturity probability distributions across shared geographical areas**"),
    subtitle = "Kolmogorov–Smirnov tests and Wasserstein distances"
  ) %>%
  tab_source_note(
    source_note = md(
      "Wasserstein 95% confidence intervals were estimated using 2,000 spatial bootstrap replicates. KS p-values are asymptotic and do not account for spatial dependence."
    )
  ) %>%
  opt_row_striping() %>%
  tab_options(
    table.font.size = px(12),
    heading.title.font.size = px(14),
    table.width = pct(100)
  )

spatial_results_gt

## ---- 3. Différence dans les données brutes ----
# Which depth are explored ?

my_colors <- c("bruvs_benthic" = "#1976D2",
               "rls" = "#F57C00",  
               "bruvs_pelagic" = "#64B5F6"  
)

P_mat$depth <- 10^P_mat$log_depth - 1
P_mat <- P_mat[P_mat$depth<400,]

# Résumé statistique
Pmat_depth_summary <- P_mat %>%
  group_by(Source) %>%
  summarise(
    n = sum(!is.na(depth)),
    mean = mean(depth, na.rm = TRUE),
    median = median(depth, na.rm = TRUE),
    sd = sd(depth, na.rm = TRUE),
    .groups = "drop"
  )

# Distribution
plot_depth <- ggplot(
  P_mat,
  aes(x = depth, fill = Source)
) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 30,
    color = "black",
    alpha = 0.6
  ) +
  geom_density(
    aes(color = Source),
    linewidth = 1,
    fill = NA
  ) +
  geom_vline(
    data = Pmat_depth_summary,
    aes(xintercept = mean),
    color = "red",
    linetype = "dashed"
  ) +
  geom_text(
    data = Pmat_depth_summary,
    aes(x = mean, y = Inf, label = paste0("Mean = ", round(mean, 1), " m")),
    color = "red",
    vjust = 1.5,
    hjust = -0.1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  facet_wrap(~Source,scales = "free") +
  theme_minimal() +
  labs(
    title = "Distribution of depth among assemblages by source",
    x = "Depth",
    y = "Density"
  )

plot_depth

# Which sizes are detected ?

load("~/Sea_of_immaturity/data/derived_data/Measurment_data_clustered.Rdata")

Measurment_lengths_summary <- Measurment_data_clustered %>%
  group_by(Source) %>%
  summarise(
    n = sum(!is.na(Length)),
    mean = mean(Length, na.rm = TRUE),
    median = median(Length, na.rm = TRUE),
    sd = sd(Length, na.rm = TRUE),
    .groups = "drop"
  )

# Distribution
plot_measurment_lengths <- ggplot(
  Measurment_data_clustered,
  aes(x = Length, fill = Source)
) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 30,
    color = "black",
    alpha = 0.6
  ) +
  geom_density(
    aes(color = Source),
    linewidth = 1,
    fill = NA
  ) +
  geom_vline(
    data = Measurment_lengths_summary,
    aes(xintercept = mean),
    color = "red",
    linetype = "dashed"
  ) +
  geom_text(
    data = Measurment_lengths_summary,
    aes(x = mean, y = Inf, label = paste0("Mean = ", round(mean, 1), " cm")),
    color = "red",
    vjust = 1.5,
    hjust = -0.1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  facet_wrap(~Source,scales = "free_x") +
  theme_minimal() +
  labs(
    title = "Distribution of indivduals'length measurments by source",
    x = "Length(cm)",
    y = "Density"
  )

plot_measurment_lengths

Measurment_nbindivmat_summary <- P_mat %>%
  group_by(Source) %>%
  summarise(
    n = sum(!is.na(Nb_mat_indiv)),
    mean = mean(Nb_mat_indiv, na.rm = TRUE),
    median = median(Nb_mat_indiv, na.rm = TRUE),
    sd = sd(Nb_mat_indiv, na.rm = TRUE),
    .groups = "drop"
  )

plot_nb_mature_individuals <- ggplot(
  P_mat,
  aes(x = Nb_mat_indiv, fill = Source)
) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 30,
    color = "black",
    alpha = 0.6
  ) +
  geom_density(
    aes(color = Source),
    linewidth = 1,
    fill = NA
  ) +
  geom_vline(
    data = Measurment_nbindivmat_summary,
    aes(xintercept = mean),
    color = "red",
    linetype = "dashed"
  ) +
  geom_text(
    data = Measurment_nbindivmat_summary,
    aes(x = mean, y = Inf, label = paste0("Mean = ", round(mean, 1))),
    color = "red",
    vjust = 1.5,
    hjust = -0.1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  facet_wrap(~Source,scales = "free_x") +
  theme_minimal() +
  labs(
    title = "Distribution of number of individuals by source",
    x = "Nb mat indivs",
    y = "Density"
  )

plot_nb_mature_individuals

## ---- 4. Analyse de sensitivity des modèles ----

# ---- 4.1. Toutes provinces confondues ----
Model_m0 <- readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/1 Sensitivity analysis (all provinces)/INLA_model_nindivmat_w_mean_vuln_fishing2.rds")
Model_m1 <-readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/1 Sensitivity analysis (all provinces)/INLA_model_nindivmat_rls_only.rds")
Model_m2 <-readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/1 Sensitivity analysis (all provinces)/INLA_model_nindivmat_bruvs_only.rds")
Model_m3 <-readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/1 Sensitivity analysis (all provinces)/INLA_model_nindivmat_bruvs_benthic_only.rds")
Model_m4 <-readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/1 Sensitivity analysis (all provinces)/INLA_model_nindivmat_bruvs_only_under40.rds")
Model_m5 <-readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/1 Sensitivity analysis (all provinces)/INLA_model_nindivmat_bruvs_benthic_only_under40.rds")

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "Full" = Model_m0,
  "RLS" = Model_m1,
  "BRUVS" = Model_m2,
  "BRUVS benthic" = Model_m3,
  "BRUVS upper 40m" = Model_m4,
  "BRUVS benthic upper 40m" = Model_m5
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
      levels = c("Full", "RLS", "BRUVS", "BRUVS benthic", "BRUVS upper 40m", "BRUVS benthic upper 40m")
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
    title = "Sensitivity analysis of INLA models",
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

plot_sensitivity

# ----4.2 Provinces en commun ----

# Provinces communes aux trois méthodes
provinces_3_methods <- province_overlap %>%
  filter(
    rls > 0,
    bruvs_benthic > 0,
    bruvs_pelagic > 0
  ) %>%
  select(
    Province,
    rls,
    bruvs_benthic,
    bruvs_pelagic
  ) %>%
  arrange(Province)

# Afficher le tableau
View(provinces_3_methods)

# Exporter en CSV
# write.csv(
#   provinces_3_methods,
#   "~/Sea_of_immaturity/figures/Supp figures/Supp data/provinces_3_methods.csv",
#   row.names = FALSE
# )

Model_m0 <- readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/2 Sensitivity analysis with the same provinces/INLA_model_nindivmat_full_sameprovinces.rds")
Model_m1 <-readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/2 Sensitivity analysis with the same provinces/INLA_model_nindivmat_rls_sameprovinces.rds")
Model_m2 <-readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/2 Sensitivity analysis with the same provinces/INLA_model_nindivmat_bruvs_samesprovinces.rds")
Model_m3 <-readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/2 Sensitivity analysis with the same provinces/INLA_model_nindivmat_bruvs_benthic_sameprovinces.rds")


library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "Full" = Model_m0,
  "RLS" = Model_m1,
  "BRUVS" = Model_m2,
  "BRUVS benthic" = Model_m3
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
      levels = c("Full", "RLS", "BRUVS", "BRUVS benthic")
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
    title = "Sensitivity analysis of INLA models",
    subtitle = "Comparison of estimated effects across survey datasets in the same provinces"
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

plot_sensitivity






### ---- Work on models with source interactions ----

Model_m0 <- readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/1 Sensitivity analysis (all provinces)/INLA_model_nindivmat_w_mean_vuln_fishing2.rds")
# Model without interactions
Model_m4 <- readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/3 Model selection/INLA_model_full_with_interactions.rds")
Model_m2 <- readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/3 Model selection/INLA_model_full_sourcexprotection.rds")
Model_m1 <- readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/3 Model selection/INLA_model_full_source_fixed.rds")
Model_m3 <- readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/3 Model selection/INLA_model_full_source_depth.rds")
Model_m5 <- readRDS("~/Sea_of_immaturity/figures/Supp figures/Supp data/3 Model selection/INLA_model_full_source_depth_under40.rds")

  
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# Regrouper les modèles
models <- list(
  "No interactions" = Model_m0,
  "Source fixed"= Model_m1,
  "Source * Protection" = Model_m2,
  "Source * Depth" = Model_m3,
  "Source* (depth + Protection)" = Model_m4,
  "Source * Depth under 40" = Model_m5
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
      levels = c("No interactions", "Source fixed","Source * Protection", "Source * Depth","Source* (depth + Protection)","Source * Depth under 40")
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



### ---- Analyse de sensibilité entre RLS et BRUVS_benthic-------
library(dplyr)

common_provinces <- intersect(
  P_mat$Province[P_mat$Source == "rls"],
  P_mat$Province[P_mat$Source == "bruvs_benthic"]
)

# Retirer les NA
common_provinces <- na.omit(common_provinces)

# Liste des provinces communes
common_provinces

# Nombre de provinces communes
length(common_provinces)

P_mat_common <- P_mat %>%
  filter(
    Province %in% common_provinces,
    Source %in% c("rls", "bruvs_benthic")
  )

library(tidyr)

P_mat_common %>%
  count(Province, Source) %>%
  pivot_wider(
    names_from = Source,
    values_from = n,
    values_fill = 0
  ) %>%
  mutate(
    n_total = rls + bruvs_benthic,
    prop_rls = rls / n_total,
    prop_bruvs = bruvs_benthic / n_total
  ) %>%
  arrange(desc(n_total)) %>%
  print(n = Inf)

P_mat %>%
  filter(Source %in% c("rls", "bruvs_benthic")) %>%
  group_by(Source) %>%
  summarise(
    n_global = n(),
    n_common = sum(Province %in% common_provinces),
    retention_pct = 100 * n_common / n_global,
    .groups = "drop"
  )

