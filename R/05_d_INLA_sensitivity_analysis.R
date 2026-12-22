# Supplementary figure and tables for M2 (mean maturity probability)
library(dplyr)
library(tidyr)
library(ggplot2)

x <- read.csv("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Sensibility analysis/fixed_effects_sensibility_analysis.csv")

# Optional: add M1 and M0 (direct reference, 100% of RLS retained).
# Change path if needed; only add if fitted with the same model specification.

m0_path <- ("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Sensibility analysis/M0_Benthic_all_provinces.rds")
if (file.exists(m0_path)) {
  m0 <- readRDS(m0_path)
  b <- as.data.frame(m0$summary.fixed)
  b$term <- rownames(b)
  names(b) <- make.names(names(b))
  b$prop_rls <- 1
  b$rep <- 1L
  b$id <- 'M0'
  x <- bind_rows(x, b)
}

m1_path <- ("~/Sea_of_immaturity/outputs/INLA_model_mean_p_mat/Sensibility analysis/M1_Benthic_common_provinces.rds")
if (file.exists(m1_path)) {
  m1 <- readRDS(m1_path)
  b <- as.data.frame(m1$summary.fixed)
  b$term <- rownames(b)
  names(b) <- make.names(names(b))
  b$prop_rls <- 1
  b$rep <- 1L
  b$id <- 'M1'
  x <- bind_rows(x, b)
}

labels <- c(
  protection_statushigh = 'High protection',
  protection_statusmedium = 'Medium protection',
  protection_statuslow = 'Low protection',
  latitudinal_zoneTemperate = 'Temperate',
  latitudinal_zoneTropical = 'Tropical',
  distance_to_port = 'Distance to port',
  TotalGravity = 'Human gravity',
  sst_av_7d = 'Sea surface temperature (7 d)',
  chlorophyll_av = 'Chlorophyll-a',
  mean_vuln_fishing = 'Intrinsic vulnerability to fishing',
  depth = 'Survey depth'
)

p_levels <- c(1, .8, .6, .4, .274, .2, 0)
p_labels <- c('100', '80', '60', '40', '27.4', '20', '0')
stopifnot(all(x$prop_rls %in% p_levels),
          all(x$term %in% c('(Intercept)', names(labels))),
          !anyDuplicated(x[c('id', 'term')]))

results <- x %>%
  filter(term != '(Intercept)') %>%
  mutate(effect = factor(unname(labels[term]), levels = unname(labels)),
         retention = factor(prop_rls, levels = p_levels, labels = p_labels),
         positive = X0.025quant > 0,
         negative = X0.975quant < 0)

results <- results %>%
  mutate(
    model_type = case_when(
      id == "M0" ~ "Global model",
      id == "M1" ~ "Common provinces model",
      TRUE       ~ "RLS subsampling gradient"
    ),
    model_type = factor(
      model_type,
      levels = c(
        "Global model",
        "Common provinces model",
        "RLS subsampling gradient"
      )
    ),
    scenario = case_when(
      id == "M0" ~ "M0",
      id == "M1" ~ "M1",
      TRUE ~ as.character(retention)
    ),
    scenario = factor(
      scenario,
      levels = c("M0", "M1", "80", "60", "40", "27.4", "20", "0")
    )
  )

# Separate variation across resamples from posterior uncertainty within fits.
summary_m2 <- results %>%
  group_by(effect, scenario, model_type) %>%
  summarise(
    n = n_distinct(id),
    median = median(mean),
    minimum = min(mean),
    maximum = max(mean),
    cri_lower = median(X0.025quant),
    cri_upper = median(X0.975quant),
    n_positive = sum(positive),
    n_negative = sum(negative),
    n_overlap = n - n_positive - n_negative,
    n_sign_positive = sum(mean > 0),
    n_sign_negative = sum(mean < 0),
    .groups = "drop"
  )

#write.csv(summary_m2, file.path(out_dir, 'M2_supplementary_summary.csv'), row.names = FALSE)

# Compact table: signed number of fits with a 95% CrI excluding zero.
robustness_table <- summary_m2 %>%
  mutate(cell = case_when(
    n_positive > 0 & n_negative > 0 ~ paste0('+', n_positive, '/', n, ' / -', n_negative, '/', n),
    n_positive > 0 ~ paste0('+', n_positive, '/', n),
    n_negative > 0 ~ paste0('-', n_negative, '/', n),
    TRUE ~ paste0('0/', n)
  )) %>%
  select(effect, retention, cell) %>%
  pivot_wider(names_from = retention, values_from = cell, names_sort = TRUE,
              names_glue = '{retention}% RLS retained')

#write.csv(robustness_table, file.path(out_dir, 'M2_robustness_table.csv'), row.names = FALSE)

# Categorical x-axis: ordered scenarios, not a continuous numeric gradient.
# At 0% and 100% only one fit: the thin bar is that fit's actual 95% CrI.
my_colors <- c(
  "Global model" = "#333333",
  "Common provinces model" = "#D55E00",
  "RLS subsampling gradient" = "#0072B2"
)

p <- ggplot(
  summary_m2,
  aes(scenario, median, color = model_type)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    alpha = .5,
    linewidth = .35
  ) +
  geom_vline(
    xintercept = 2.5,
    color = "grey70",
    linetype = "dotted",
    linewidth = .5
  ) +
  geom_linerange(
    aes(ymin = cri_lower, ymax = cri_upper),
    linewidth = .45,
    alpha = .7
  ) +
  geom_linerange(
    aes(ymin = minimum, ymax = maximum),
    linewidth = 1.6
  ) +
  geom_point(
    data = results %>% filter(model_type == "RLS subsampling gradient", 
                              retention != "0"),
    aes(scenario, mean, color = model_type),
    inherit.aes = FALSE,
    position = position_jitter(
      width = .12,
      height = 0,
      seed = 123
    ),
    size = 1.5,
    alpha = .45,
    show.legend = FALSE
  ) +
  geom_point(
    aes(shape = model_type),
    size = 2.8
  ) +
  scale_color_manual(values = my_colors) +
  scale_shape_manual(values = c(15, 17, 18)) +
  facet_wrap(
    ~effect,
    scales = "free_y",
    ncol = 3
  ) +
  labs(
    x = "Reference models for mean maturity probability and RLS surveys retained (%)",
    y = "Posterior mean coefficient",
    color = NULL,
    shape = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(size = 9),
    axis.text.x = element_text(size = 8),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 10)
  )

p <- p +
  scale_color_manual(
    values = my_colors,
    labels = c(
      "M0 – Global model",
      "M1 – Common provinces model",
      "M2 – RLS subsampling gradient"
    )
  ) +
  scale_shape_manual(
    values = c(15, 17, 18),
    labels = c(
      "M0 – Global model",
      "M1 – Common provinces model",
      "M2 – RLS subsampling gradient"
    )
  )

print(p)

print(p)

ggsave(file.path(out_dir, 'M2_sensitivity_figure.png'), p,
       width = 11.5, height = 10, dpi = 300)
ggsave(file.path(out_dir, 'M2_sensitivity_figure.pdf'), p,
       width = 11.5, height = 10)
