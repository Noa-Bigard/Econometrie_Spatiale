############################################################
# 0) CLEAN + PACKAGES
############################################################

rm(list=ls())  # Vide l'environnement : supprime tous les objets existants pour repartir “propre”

# Liste des packages nécessaires pour :
# - sf : manipulation de données spatiales (shapefiles, geometries, etc.)
# - dplyr / tidyr : manipulation de dataframes
# - spdep / spatialreg / sphet : économétrie spatiale (W, SAR/SDM, tests, impacts, 2SLS...)
# - GGally : ggpairs (scatterplot matrix)
pkgs <- c("sf","dplyr","tidyr","spdep","spatialreg","sphet","GGally")

# Détecte les packages non installés
to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]

# Installe uniquement ceux manquants
if(length(to_install)>0) install.packages(to_install)

# Charge les packages dans la session
library(sf)
library(dplyr)
library(tidyr)
library(spdep)
library(spatialreg)
library(sphet)
library(GGally)

############################################################
# 1) CHARGER BASE (dat) + FOND DE CARTE (commune.shp)
############################################################

setwd("C:/Users/Belar/OneDrive/Bureau/Documents/econo spatia/Support cours/Evaluation")

# Charge la base de données économétrique (RData)
load("dat.RData")

# le shapefile national des communes françaises
com_fr <- st_read("commune.shp")  

# --- Sélection Grand Est ---
# dat : filtre région
datGE <- subset(dat, dat$REG %in% c("21","41"))

# com_fr : filtre géographique du shapefile
# ensemble des départements listés dans le Grand Est
deps_GE <- c("08","10","51","52","54","55","57","67","68","88")
comGE <- subset(com_fr, com_fr$CODE_DEP %in% deps_GE)


comGE <- merge(comGE, datGE, by.x="INSEE_COM", by.y="CODGEO")

# Nettoyage : on supprime les objets inutiles
rm(dat, com_fr, datGE)

############################################################
# 2) EXPORT SHAPEFILE PROPRE (AVEC .DBF !) DANS /travail
############################################################

setwd("C:/Users/Belar/OneDrive/Bureau/Documents/econo spatia/Support cours/Evaluation/travail")

st_write(comGE, "GrandEst_communes.shp", delete_dsn = TRUE)

# Vérifie que les fichiers ont bien été créés (dont .dbf)
print(list.files(pattern="GrandEst_communes"))

############################################################
# 3) RE-LIRE POUR VERIFIER QUE LES CHAMPS SONT BIEN LA
############################################################

com_sf <- st_read("GrandEst_communes.shp")

# Retire la géométrie pour ne garder que la table attributaire "classique"
com <- st_drop_geometry(com_sf)

# Vérification taille (n observations, n variables)
cat("nrow(com) =", nrow(com), " / ncol(com) =", ncol(com), "\n")

# Affiche quelques noms de colonnes
cat("Exemples de colonnes :\n")
print(head(names(com), 25))

############################################################
# 4) SCATTERPLOT MATRIX (DESCRIPTIF MULTIVARIE) 
############################################################

# Fonction utilitaire :
# On donne une liste de noms possibles,
# elle renvoie le premier qui existe réellement dans le dataframe.
pick_first_existing <- function(candidates, nm){
  hit <- candidates[candidates %in% nm]
  if(length(hit)==0) return(NA_character_)
  hit[1]
}

# Liste des noms disponibles dans la table attributaire
nm <- names(com)

# Sélection des variables :
# y_fonc = variable dépendante "dépenses de fonctionnement" (log)
# y_inv  = variable dépendante "dépenses d'investissement" (log)
# x_pop  = log population
# x_emp  = log emploi
# x_sup  = log superficie
# x_cho  = taux de chômage
y_fonc <- pick_first_existing(c("lCFT_CO","lCFT_COM","ICFT_CO","ICFT_COM"), nm)
y_inv  <- pick_first_existing(c("lDIT_CO","lDIT_COM","IDIT_CO","IDIT_COM"), nm)
x_pop  <- pick_first_existing(c("lPMUN","IPMUN","PMUN"), nm)
x_emp  <- pick_first_existing(c("lEMPLT","IEMPLT","EMPLT"), nm)
x_sup  <- pick_first_existing(c("lSUPERF","ISUPERF","SUPERF"), nm)
x_cho  <- pick_first_existing(c("TXX_CHO","TXX_CHOM1564","CHO"), nm)

# Liste finale des variables retenues
vars <- c(y_fonc, y_inv, x_pop, x_emp, x_sup, x_cho)

# Stop si au moins une variable n’a pas été trouvée
if(any(is.na(vars))){
  stop("Au moins une variable n'a pas été trouvée dans le shapefile. Variables manquantes : ",
       paste(vars[is.na(vars)], collapse=", "), "\nVérifie names(com).")
}

# Prépare un sous-dataframe pour l’analyse descriptive
data_plot <- com %>%
  select(all_of(vars)) %>% # on garde uniquement les variables
  drop_na() # on supprime les lignes avec NA (sinon cor/ggpairs posent problème)

# Matrice de nuages de points (scatterplot matrix) + densités + corrélations
ggpairs(
  data_plot,
  lower = list(continuous = wrap("points", alpha = 0.25, size = 0.6)),
  diag  = list(continuous = "densityDiag"),
  upper = list(continuous = wrap("cor", size = 4))
)

# Matrice de corrélation (tableau numérique)
cor_mat <- cor(data_plot, use="pairwise.complete.obs")
print(round(cor_mat, 3))

############################################################
# 5) PIPELINE : SAR + DURBIN (SDM partiel) - ML + 2SLS
############################################################

# Vérifier les champs indispensables pour la suite
# id_insee : identifiant unique commune (pour aligner les objets de voisinage)
# dep_var  : variable département (effets fixes via factor(DEP))
id_insee <- pick_first_existing(c("INSEE_C","INSEE_COM","CODGEO"), nm)
dep_var  <- pick_first_existing(c("DEP","CODE_DEP"), nm)

# Stop si on ne trouve pas les identifiants attendus
if(is.na(id_insee) || is.na(dep_var)){
  stop("Impossible de trouver INSEE / DEP. Cherche dans names(com).")
}

library(spdep)
library(sf)

# Coordonnées des centroïdes (x,y) de chaque commune
# Utilisé pour construire kNN et bandes de distance
coords <- st_coordinates(st_centroid(com_sf))

# ===== 1) Contiguïté Queen (depuis GeoDa) =====
# read.gal : lit le fichier .gal (voisinage contiguïté)
# region.id = com[[id_insee]] : associe chaque polygone à son identifiant
nb_queen <- read.gal("GrandEst_communes_Queen.gal", region.id = com[[id_insee]])

# Transforme l'objet nb (liste de voisins) en listw (poids spatiaux)
# style="W" : normalisation en lignes (somme des poids = 1 pour chaque i)
# zero.policy=TRUE : autorise les unités sans voisins (rare, mais important pour éviter crash)
lw_queen <- nb2listw(nb_queen, style = "W", zero.policy = TRUE)

# ===== 2) k plus proches voisins (k = 5) =====
# knearneigh : calcule les k voisins les plus proches à partir des coordonnées
knn5 <- knearneigh(coords, k = 5)

# Convertit l’objet kNN en nb (liste de voisins)
nb_knn5 <- knn2nb(knn5)

# Convertit en listw (poids normalisés)
lw_knn5 <- nb2listw(nb_knn5, style = "W", zero.policy = TRUE)

# ===== 3) Bande de distance 15 km =====
# dnearneigh : tous les voisins dans [d1, d2]
# d2=15000 : 15 km
nb_band <- dnearneigh(coords, d1 = 0, d2 = 15000)
lw_band <- nb2listw(nb_band, style = "W", zero.policy = TRUE)

# Liste finale des matrices W (3 variantes)
Ws <- list(
  queen  = lw_queen,
  knn5   = lw_knn5,
  band15 = lw_band
)

# Check rapide : distribution du nombre de voisins par unité
# card() : nombre de voisins
# summary() : min/median/mean/max
lapply(Ws, function(lw) summary(card(lw$neighbours)))


lw_queen <- nb2listw(nb_queen, style="W", zero.policy=TRUE)
lw_knn5  <- nb2listw(nb_knn5,  style="W", zero.policy=TRUE)
lw_band  <- nb2listw(nb_band,  style="W", zero.policy=TRUE)

Ws <- list(queen=lw_queen, knn5=lw_knn5, band15=lw_band)

# --- Y et X retenus (on utilise les noms trouvés) ---
# ys : deux variables dépendantes (fonctionnement + investissement)
ys <- c(y_fonc, y_inv)

# x_base : variables explicatives “de base”
x_base <- c(x_pop, x_emp, x_sup, x_cho)

# fe_terms : effets fixes départementaux (capturent hétérogénéité non observée par DEP)
fe_terms <- paste0("factor(", dep_var, ")")

# Helper stsls robuste :
# - tente stsls(..., robust=TRUE)
safe_stsls <- function(fml, data, listw){
  out <- try(stsls(fml, data=data, listw=listw, zero.policy=TRUE, robust=TRUE), silent=TRUE)
  if(inherits(out, "try-error")){
    out <- stsls(fml, data=data, listw=listw, zero.policy=TRUE)
  }
  out
}

# Extraction de rho (paramètre d'autocorrélation spatiale) selon le type d’objet modèle
extract_rho <- function(model){
  r <- NA_real_
  if(!is.null(model$rho)) r <- unname(model$rho)
  if(is.na(r)){
    cf <- try(coef(model), silent=TRUE)
    if(!inherits(cf,"try-error") && "rho" %in% names(cf)) r <- unname(cf["rho"])
  }
  r
}

# --- SAR (Spatial Autoregressive Lag Model) ---
# Objectif :
# - estimer SAR en ML
# - estimer SAR en 2SLS (stsls) pour comparaison
# - calculer les impacts (direct/indirect/total)
fit_SAR_ML   <- list()
fit_SAR_2SLS <- list()
imp_SAR      <- list()

for(y in ys){
  cat("\n====================\nY =", y, "\n====================\n")
  
  # Formule : y ~ X + effets fixes DEP
  fml <- as.formula(paste(y, "~", paste(x_base, collapse=" + "), "+", fe_terms))
  cat("Formule :", deparse(fml), "\n")
  
  # Stockage (par y)
  fit_SAR_ML[[y]] <- list()
  fit_SAR_2SLS[[y]] <- list()
  imp_SAR[[y]] <- list()
  
  # Boucle sur les 3 matrices W
  for(wname in names(Ws)){
    cat("\n--> W =", wname, ": ML (lagsarlm) ...\n")
    lw <- Ws[[wname]]
    
    # method_used :
    # - "Matrix" : plus efficace/stable sur certains cas (souvent contiguïté)
    # - "eigen" : souvent plus général (mais peut être plus lent)
    method_used <- if (wname == "queen") "Matrix" else "eigen"
    cat("   method =", method_used, "\n")
    
    # Estimation ML SAR :
    # type="lag" => modèle SAR (Wy dans la partie droite)
    fit_SAR_ML[[y]][[wname]] <- lagsarlm(
      fml, data=com, listw=lw,
      type="lag",
      method=method_used,
      zero.policy=TRUE
    )
    
    # Affiche rho estimé (intensité de la dépendance spatiale)
    cat("   rho =", fit_SAR_ML[[y]][[wname]]$rho, "\n")
    
    # Estimation alternative 2SLS (instrumentation spatiale)
    cat("--> W =", wname, ": 2SLS (stsls) ...\n")
    fit_SAR_2SLS[[y]][[wname]] <- safe_stsls(fml, data=com, listw=lw)
    
    # Impacts :
    # - Direct : effet moyen “chez soi”
    # - Indirect : spillovers via W
    # - Total : somme des deux
    # R=50 : simulation Monte Carlo pour l'incertitude
    cat("--> W =", wname, ": impacts (R=50 test) ...\n")
    imp_SAR[[y]][[wname]] <- impacts(
      fit_SAR_ML[[y]][[wname]], listw=lw,
      R=50, zero.policy=TRUE
    )
    cat("   Impacts OK.\n")
  }
}
cat("\n SAR terminé.\n")

# --- DURBIN partiel : SDM partiel (WX sur certaines variables seulement) ---
# Ici, on ajoute uniquement W*POP et W*EMP (spillovers sur pop/emploi), pas sur toutes les X
fit_DURBIN_ML <- list()
imp_DURBIN <- list()

for (y in ys) {
  cat("\n====================\nDURBIN ML - Y =", y, "\n====================\n")
  
  # Même formule de base
  fml <- as.formula(paste(y, "~", paste(x_base, collapse=" + "), "+", fe_terms))
  
  fit_DURBIN_ML[[y]] <- list()
  imp_DURBIN[[y]] <- list()
  
  for (wname in names(Ws)) {
    cat("--> W =", wname, ": lagsarlm Durbin partiel ...\n")
    lw <- Ws[[wname]]
    
    # lagsarlm avec Durbin= :
    # - type="lag" : SAR
    # - Durbin = ~ x_pop + x_emp : ajoute lag.lPMUN et lag.lEMPLT (WX)
    # Donc c'est un modèle "mixed" (SAR + quelques WX)
    fit_DURBIN_ML[[y]][[wname]] <- lagsarlm(
      fml, data = com, listw = lw,
      type = "lag",
      Durbin = as.formula(paste("~", x_pop, "+", x_emp)),
      method = "eigen",      # OK même si non symétrique
      zero.policy = TRUE
    )
    
    cat("   rho =", fit_DURBIN_ML[[y]][[wname]]$rho, "\n")
    
    # Impacts associés au modèle mixed
    cat("--> W =", wname, ": impacts (R=50 test) ...\n")
    # IMPORTANT: on passe lw, PAS m$listw (tu fais bien)
    imp_DURBIN[[y]][[wname]] <- impacts(
      fit_DURBIN_ML[[y]][[wname]],
      listw = lw,
      R = 50,
      zero.policy = TRUE
    )
    
    cat("   Impacts OK.\n")
  }
}
cat("\ndublin partiel terminé.\n")

# --- 2SLS Durbin partiel ---
# Idée : on "crée à la main" les variables WX (W*POP et W*EMP) puis on les met dans la formule
fit_DURBIN_2SLS <- list()

# Créer WX pop/emploi pour chaque matrice W
# lag.listw : calcule W * x (moyenne pondérée des voisins)
for (wname in names(Ws)) {
  lw <- Ws[[wname]]
  com[[paste0("W_POP_", wname)]] <- lag.listw(lw, com[[x_pop]], zero.policy = TRUE)
  com[[paste0("W_EMP_", wname)]] <- lag.listw(lw, com[[x_emp]], zero.policy = TRUE)
}

# Estimation 2SLS sur la formule augmentée
for (y in ys) {
  fit_DURBIN_2SLS[[y]] <- list()
  
  for (wname in names(Ws)) {
    lw <- Ws[[wname]]
    
    # Formule avec :
    # - X “niveau” : pop, emp, sup, cho
    # - + WX : W_POP_wname, W_EMP_wname
    # - + FE département
    fml_d <- as.formula(paste(
      y, "~", x_pop, "+", x_emp, "+", x_sup, "+", x_cho, "+",
      paste0("W_POP_", wname), "+", paste0("W_EMP_", wname), "+",
      fe_terms
    ))
    
    fit_DURBIN_2SLS[[y]][[wname]] <- safe_stsls(fml_d, data = com, listw = lw)
  }
}
cat("\n sl dublin partiel terminé.\n")



############################################################
# 6) OUTPUTS : rho + summaries + impacts + heterogeneite
############################################################

# Objectif de cette section :
# - Imprimer les rho estimés (SAR vs DURBIN, pour chaque W et Y)
# - Imprimer les summaries des modèles (ML et 2SLS)
# - Imprimer les impacts (SAR et DURBIN)

# Helper : récupérer un modèle dans une liste de listes [Y][W]
# (utile si la structure est nommée ou non nommée)
get_model <- function(obj, y, wname){
  if(is.null(obj[[y]])) return(NULL)
  # si nommé
  if(!is.null(names(obj[[y]])) && wname %in% names(obj[[y]])) return(obj[[y]][[wname]])
  # si non nommé : on suppose ordre = names(Ws)
  idx <- match(wname, names(Ws))
  if(!is.na(idx) && length(obj[[y]]) >= idx) return(obj[[y]][[idx]])
  NULL
}

# Helper : même idée mais pour les objets "impacts"
get_imp <- function(obj, y, wname){
  if(is.null(obj[[y]])) return(NULL)
  if(!is.null(names(obj[[y]])) && wname %in% names(obj[[y]])) return(obj[[y]][[wname]])
  idx <- match(wname, names(Ws))
  if(!is.na(idx) && length(obj[[y]]) >= idx) return(obj[[y]][[idx]])
  NULL
}

cat("\n==================== RHO (ML) ====================\n")

# Construit un tableau rho_tab avec :
# - rho_SAR_ML : rho du modèle SAR ML
# - rho_DURBIN_ML : rho du modèle Durbin ML
# pour chaque Y et chaque W
rho_tab <- do.call(rbind, lapply(ys, function(y){
  do.call(rbind, lapply(names(Ws), function(wname){
    sar_m <- get_model(fit_SAR_ML, y, wname)
    dur_m <- get_model(fit_DURBIN_ML, y, wname)
    
    data.frame(
      Y = y, W = wname,
      rho_SAR_ML    = if(!is.null(sar_m)) extract_rho(sar_m) else NA_real_,
      rho_DURBIN_ML = if(!is.null(dur_m)) extract_rho(dur_m) else NA_real_
    )
  }))
}))

print(rho_tab)

# Summaries SAR ML : coefficient estimates + tests + AIC + rho + diagnostics
cat("\n==================== SAR ML summaries ====================\n")
for(y in ys){
  cat("\n--- Y =", y, "---\n")
  for(wname in names(Ws)){
    m <- get_model(fit_SAR_ML, y, wname)
    cat("\nW =", wname, "\n")
    if(is.null(m)) { cat("Model missing (NA)\n"); next }
    print(summary(m))
  }
}

# Summaries Durbin ML : même chose, mais modèle mixed (SAR + WX partiel)
cat("\n==================== DURBIN ML summaries ====================\n")
for(y in ys){
  cat("\n--- Y =", y, "---\n")
  for(wname in names(Ws)){
    m <- get_model(fit_DURBIN_ML, y, wname)
    cat("\nW =", wname, "\n")
    if(is.null(m)) { cat("Model missing (NA)\n"); next }
    print(summary(m))
  }
}

# Summaries SAR 2SLS : estimation alternative non-ML (instruments spatiaux)
cat("\n==================== SAR 2SLS summaries ====================\n")
for(y in ys){
  cat("\n--- Y =", y, "---\n")
  for(wname in names(Ws)){
    m <- get_model(fit_SAR_2SLS, y, wname)
    cat("\nW =", wname, "\n")
    if(is.null(m)) { cat("Model missing (NA)\n"); next }
    print(summary(m))
  }
}

# Summaries Durbin 2SLS : formule avec WX explicitement inclus
cat("\n==================== DURBIN 2SLS summaries ====================\n")
for(y in ys){
  cat("\n--- Y =", y, "---\n")
  for(wname in names(Ws)){
    m <- get_model(fit_DURBIN_2SLS, y, wname)
    cat("\nW =", wname, "\n")
    if(is.null(m)) { cat("Model missing (NA)\n"); next }
    print(summary(m))
  }
}

# Impacts SAR : Direct / Indirect / Total
cat("\n==================== IMPACTS (SAR) ====================\n")
for(y in ys){
  cat("\n--- Y =", y, "---\n")
  for(wname in names(Ws)){
    im <- get_imp(imp_SAR, y, wname)
    cat("\nW =", wname, "\n")
    if(is.null(im)) { cat("Impacts missing (NA)\n"); next }
    print(summary(im))
  }
}

# Impacts Durbin : Direct / Indirect / Total pour le mixed model
cat("\n==================== IMPACTS (DURBIN) ====================\n")
for(y in ys){
  cat("\n--- Y =", y, "---\n")
  for(wname in names(Ws)){
    im <- get_imp(imp_DURBIN, y, wname)
    cat("\nW =", wname, "\n")
    if(is.null(im)) { cat("Impacts missing (NA)\n"); next }
    print(summary(im))
  }
}
