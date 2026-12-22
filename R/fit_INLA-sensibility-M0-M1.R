# Charger les données
load(here::here("P_mat_w_simpson.Rdata"))
common_provinces <- read.csv("Benthic_common_provinces.csv")

library(INLA)
library(sf)
library(sp)
library(ggplot2)
library(readr)
library(dplyr)

## 1. Créer un maillage spatial

P_mat$depth <- 10^P_mat$log_depth - 1

#Choose dataset

P_mat <- P_mat %>%
  dplyr::filter(
#    Province %in% common_provinces$Provinces,
    Source %in% c("rls", "bruvs_benthic"),
    !is.na(depth),
    depth < 200
  ) %>%
  droplevels()

# Créer un SpatialPointsDataFrame
coordinates(P_mat) <- ~ longitude + latitude
P_mat$protection_status <- relevel(factor(P_mat$protection_status), ref = "out")

P_mat$Latitudinal_zone <- factor(P_mat$Latitudinal_zone)
P_mat$oceanic_zone <- factor(P_mat$oceanic_zone)

P_mat$Latitudinal_zone <- relevel(factor(P_mat$Latitudinal_zone), ref = "Subtropical")
#P_mat$oceanic_zone <- relevel(factor(P_mat$oceanic_zone), ref = "Benthic")

# Créer le maillage triangulé (meshing de l'espace)
mesh <- inla.mesh.2d(
  loc = coordinates(P_mat),
  max.edge = c(5, 30),
  cutoff = 5          # pour éviter les points trop proches
)
plot(mesh)

save(mesh, file = here::here("mesh.Rdata"))

## 2. Construire le modèle spde
spde <- inla.spde2.pcmatern(
  mesh = mesh,
  alpha = 2,
  prior.range = c(1, 0.5),   # P(rangecorr > 1) = 0.5
  prior.sigma = c(1, 0.01)   # P(sigma > 1) = 0.01
)

save(spde, file = here::here("spde.Rdata"))

## 3. Indexer les effets spatiaux
# Créer l'index spatial pour le GMRF
A <- inla.spde.make.A(mesh = mesh, loc = coordinates(P_mat))
spatial_index <- inla.spde.make.index(name = "spatial.field", n.spde = spde$n.spde)

## 4. Stack des données
stack <- inla.stack(
  data = list(y = P_mat$mean_p_maturity),
  A = list(1, A),
  effects = list(
    data.frame(
      protection_status = P_mat$protection_status,
    distance_to_coast= P_mat$log_distance.to.coast,
        GDP = P_mat$log_gdp,
      TotalGravity = P_mat$log_TotalGravity,
      distance_to_port = P_mat$log_distance_to_port,
      depth = P_mat$depth,
      sst_av_7d = P_mat$sst_av_7d,
        sst_av_3y = P_mat$sst_av_3y,
      chlorophyll_av = P_mat$log_chlorophyll_av,
      Source = P_mat$Source,
      survey_date = P_mat$survey_date,
    latitudinal_zone = P_mat$Latitudinal_zone,
        Habitat = P_mat$oceanic_zone, 
        mean_vuln_fishing = P_mat$mean_vuln_fishing
    ),
    spatial = spatial_index
  ),
  tag = "est"
)


## 5. Modélisation

formula <- y ~ 1 +
  protection_status +
distance_to_port +
  TotalGravity +
  sst_av_7d +
  latitudinal_zone +
    chlorophyll_av +
  mean_vuln_fishing +
 depth +
f(Source, model="iid") +
  f(survey_date, model = "iid") +
  f(spatial.field, model = spde)


model <- inla(
  formula,
  data = inla.stack.data(stack),
  control.predictor = list(A = inla.stack.A(stack), compute = TRUE),
  family = "gaussian", 
  control.compute = list(dic = TRUE, waic = TRUE, config=TRUE),
)

## 6. Sauvegarde du modèle
saveRDS(model, file = here::here("Sensibility analysis/M0_Benthic_all_provinces.rds"))
