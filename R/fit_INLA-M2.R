# M2 : sensibilité à la contribution RLS (mean maturity probability)
library(INLA)
library(dplyr)

load(here::here("P_mat_w_simpson.Rdata"))
common_provinces <- read.csv(here::here("Benthic_common_provinces.csv"))
stopifnot("Provinces" %in% names(common_provinces))

P_mat$depth <- 10^P_mat$log_depth - 1
P_mat <- P_mat %>%
  dplyr::filter(Province %in% common_provinces$Provinces,
                Source %in% c("rls", "bruvs_benthic"),
                !is.na(depth), depth < 200) %>%
  droplevels()
P_mat$protection_status <- relevel(factor(P_mat$protection_status), ref = "out")
P_mat$Latitudinal_zone <- relevel(factor(P_mat$Latitudinal_zone), ref = "Subtropical")
P_mat$oceanic_zone <- factor(P_mat$oceanic_zone)
P_mat$Source <- factor(P_mat$Source)
P_mat$survey_date <- factor(P_mat$survey_date)

# Utiliser les fichiers mesh et spde de M1 (adapter les chemins si besoin).
# Ne pas utiliser ceux de M0 si M1 possède son propre maillage.
load(here::here("mesh.Rdata"))
load(here::here("spde.Rdata"))
stopifnot(spde$n.spde == mesh$n)
A_full <- inla.spde.make.A(mesh = mesh, loc = as.matrix(P_mat[, c("longitude", "latitude")]))
spatial_index <- inla.spde.make.index("spatial.field", n.spde = spde$n.spde)

out_dir <- here::here("Sensibility analysis", "M2_maturity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
props <- c(0.8, 0.6, 0.4, 0.274, 0.2)
n_rep <- 10L
rls_ids <- which(P_mat$Source == "rls")
bruvs_ids <- which(P_mat$Source == "bruvs_benthic")
stopifnot(length(rls_ids) > 0, length(bruvs_ids) > 0)
rls_groups <- split(rls_ids, P_mat$Province[rls_ids], drop = TRUE)

# Un ordre aléatoire par province et répétition ; préfixes emboîtés.
make_order <- function(rep) {
  set.seed(1000L + rep)
  lapply(rls_groups, function(ids) ids[sample.int(length(ids))])
}
make_ids <- function(order, p) {
  if (p == 0) return(bruvs_ids)
  kept <- unlist(lapply(order, function(ids) {
    head(ids, max(1L, round(length(ids) * p)))
  }), use.names = FALSE)
  sort(c(kept, bruvs_ids))
}

fit_one <- function(ids, p) {
  d <- P_mat[ids, , drop = FALSE]
  # Conserver les niveaux de facteurs du jeu M1 ; contrôler les niveaux absents.
  for (v in c("protection_status", "Latitudinal_zone")) {
    if (any(table(d[[v]]) == 0L)) warning("Niveau absent : ", v)
  }
  stack <- inla.stack(
    data = list(y = d$mean_p_maturity),
    A = list(1, A_full[ids, , drop = FALSE]),
    effects = list(data.frame(
      protection_status = d$protection_status,
      distance_to_coast = d$log_distance.to.coast,
      GDP = d$log_gdp,
      TotalGravity = d$log_TotalGravity,
      distance_to_port = d$log_distance_to_port,
      depth = d$depth,
      sst_av_7d = d$sst_av_7d,
      sst_av_3y = d$sst_av_3y,
      chlorophyll_av = d$log_chlorophyll_av,
      Source = d$Source,
      survey_date = d$survey_date,
      latitudinal_zone = d$Latitudinal_zone,
      Habitat = d$oceanic_zone,
      mean_vuln_fishing = d$mean_vuln_fishing
    ), spatial = spatial_index), tag = "est")
  formula <- y ~ 1 + protection_status + distance_to_port +
    TotalGravity + sst_av_7d + latitudinal_zone + chlorophyll_av +
    mean_vuln_fishing + depth + GDP + distance_to_coast + f(Source, model = "iid") +
    f(survey_date, model = "iid") + f(spatial.field, model = spde)
  # Source constante dans le scénario BRUVS-only : retirer son effet.
  if (p == 0) formula <- update(formula, . ~ . - f(Source, model = "iid"))
  inla(formula, data = inla.stack.data(stack),
       control.predictor = list(A = inla.stack.A(stack), compute = TRUE),
       family = "gaussian",
       control.compute = list(dic = TRUE, waic = TRUE, config = TRUE))
}

# Plan et indices enregistrés : reproductibilité et reprise des calculs.
plan <- expand.grid(prop_rls = props, rep = seq_len(n_rep))
plan <- rbind(plan, data.frame(prop_rls = 0, rep = 1L))
plan$id <- sprintf("RLS_%03d_rep_%02d", round(plan$prop_rls * 1000), plan$rep)
orders <- lapply(seq_len(n_rep), make_order)
indices <- setNames(lapply(seq_len(nrow(plan)), function(i) {
  make_ids(orders[[plan$rep[i]]], plan$prop_rls[i])
}), plan$id)
plan$n_rls <- vapply(indices, function(i) sum(P_mat$Source[i] == "rls"), integer(1))
plan$n_bruvs <- vapply(indices, function(i) sum(P_mat$Source[i] == "bruvs_benthic"), integer(1))
plan$n_total <- plan$n_rls + plan$n_bruvs
plan$actual_prop_rls <- plan$n_rls / plan$n_total
plan$n_provinces <- vapply(indices, function(i) length(unique(P_mat$Province[i])), integer(1))
# Vérifie aussi les données et le plan lors d'une reprise pour éviter les mélanges.
design_file <- file.path(out_dir, "design.rds")
design <- list(plan = plan, indices = indices, data = P_mat, mesh = mesh, spde = spde)
if (file.exists(design_file)) {
  stopifnot(identical(readRDS(design_file), design))
} else saveRDS(design, design_file)
write.csv(plan, file.path(out_dir, "sampling_plan.csv"), row.names = FALSE)
print(plan)

# Un RDS par modèle ; ne relance pas les modèles déjà sauvegardés.
for (i in seq_len(nrow(plan))) {
  id <- plan$id[i]
  path <- file.path(out_dir, paste0(id, ".rds"))
  if (file.exists(path)) next
  message("Fitting ", id, " (", i, "/", nrow(plan), ")")
  tryCatch({
    model <- fit_one(indices[[id]], plan$prop_rls[i])
    saveRDS(model, paste0(path, ".tmp"))
    stopifnot(file.rename(paste0(path, ".tmp"), path))
    rm(model)
    gc()
  }, error = function(e) {
    message("FAILED: ", id, " : ", conditionMessage(e))
    cat(id, conditionMessage(e), "\n", file = file.path(out_dir, "errors.log"), append = TRUE)
  })
}

# Extraction des effets fixes et probabilités postérieures.
results <- lapply(seq_len(nrow(plan)), function(i) {
  path <- file.path(out_dir, paste0(plan$id[i], ".rds"))
  if (!file.exists(path)) return(NULL)
  m <- readRDS(path)
  s <- m$summary.fixed
  s$term <- rownames(s)
  s$p_positive <- vapply(s$term, function(term) {
    marginal <- m$marginals.fixed[[term]]
    if (is.null(marginal)) return(NA_real_)
    1 - inla.pmarginal(0, marginal)
  }, numeric(1))
  s$p_negative <- 1 - s$p_positive
  data.frame(plan[rep(i, nrow(s)), , drop = FALSE], s, row.names = NULL)
})
coefficients <- bind_rows(results)
write.csv(coefficients, file.path(out_dir, "fixed_effects.csv"), row.names = FALSE)
message("Models saved: ", sum(file.exists(file.path(out_dir, paste0(plan$id, ".rds")))), "/", nrow(plan))
