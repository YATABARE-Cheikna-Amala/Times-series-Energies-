# =============================================================================
# 04_tbats_catboost.R : TBATS et CatBoost, avec correction SARMA des erreurs
# -----------------------------------------------------------------------------
# Même protocole que le SARIMAX (modele_sarimax_final.Rmd, à exécuter avant) :
#   apprentissage 2017-2024 (TBATS) ou 2012-2024 (CatBoost), test 01/01/2025 -> 19/11/2026.
# Pour chaque modèle :
#   1. erreurs hors échantillon e_t = C_t - C^_t ;
#   2. modélisation de e_t par un SARMA(p,q)(P,Q)_7 : ordres admissibles si Box-Pierce
#      p > 0,05 aux retards 7, 14, 21, 28, puis BIC minimal ;
#   3. prévision corrigée C^_t + e^_{t|t-1}, et nouvelle vérification sur le test.
# Sorties : outputs/tbats/resultats.rds, outputs/catboost/resultats.rds
# =============================================================================
suppressPackageStartupMessages({ library(forecast); library(dplyr); library(lubridate); library(catboost) })
R <- readRDS("outputs/sarimax/resultats.rds"); list2env(R, environment())
y <- d$consommation
dir.create("outputs/tbats", showWarnings = FALSE); dir.create("outputs/catboost", showWarnings = FALSE)

bp   <- function(r, k) sapply(c(7, 14, 21, 28), function(m) Box.test(r, lag = m, type = "Box-Pierce", fitdf = k)$p.value)
mape <- function(p) round(100 * mean(abs(p - obs) / obs), 2)

# --- choix des ordres SARMA des erreurs -------------------------------------
candidats <- list(c(1,0,0,1,0,0), c(1,0,1,0,0,0), c(1,0,1,1,0,1), c(2,0,1,1,0,1), c(1,0,2,1,0,1),
                  c(2,0,2,1,0,1), c(1,0,1,2,0,1), c(1,0,1,1,0,2), c(3,0,1,1,0,1), c(1,0,1,0,0,1))
choisir_sarma <- function(e, xreg = NULL, cand = candidats) {
  e <- ts(as.numeric(e), frequency = 7)
  res <- lapply(cand, function(o) {
    ajuster <- function(meth) tryCatch(Arima(e, order = o[1:3], seasonal = o[4:6], xreg = xreg,
                                             include.mean = FALSE, method = meth), error = function(err) NULL)
    f <- ajuster("CSS-ML"); if (is.null(f)) f <- ajuster("ML")      # repli si CSS-ML ne converge pas
    if (is.null(f)) return(NULL)
    k <- o[1] + o[3] + o[4] + o[6]
    list(f = f, k = k, ordre = sprintf("(%d,0,%d)(%d,0,%d)7", o[1], o[3], o[4], o[6]),
         bic = f$bic, p = bp(residuals(f), k))
  })
  res <- Filter(Negate(is.null), res)
  tab <- data.frame(ordre = sapply(res, `[[`, "ordre"), k = sapply(res, `[[`, "k"),
                    BIC = round(sapply(res, `[[`, "bic")), t(sapply(res, function(r) signif(r$p, 2))))
  names(tab)[4:7] <- paste0("p BP", c(7, 14, 21, 28))
  tab$admissible <- apply(tab[, 4:7], 1, min) > 0.05
  i <- if (any(tab$admissible)) which(tab$admissible)[which.min(tab$BIC[tab$admissible])] else
         which.max(apply(tab[, 4:7], 1, min))
  list(fit = res[[i]]$f, k = res[[i]]$k, ordre = res[[i]]$ordre, tab = tab)
}
# filtre le SARMA estimé sur une série d'erreurs plus longue : e^_{t|t-1}
filtrer <- function(s, e, xreg = NULL)
  as.numeric(fitted(Arima(ts(as.numeric(e), frequency = 7), xreg = xreg, model = s$fit)))

# étapes à exécuter : Rscript R/04_tbats_catboost.R [tbats] [catboost] (toutes par défaut)
etapes <- commandArgs(trailingOnly = TRUE)
faire  <- function(x) !length(etapes) || x %in% etapes

# =============================================================================
# TBATS, puis correction des erreurs : régression (calendrier, météo) à erreurs SARMA
# =============================================================================
if (faire("tbats")) {
tout <- d$date >= debut
tb <- tbats(msts(y[fen], seasonal.periods = c(7, 365.25)), use.box.cox = FALSE,
            use.parallel = TRUE, num.cores = 4)
tb_all  <- tbats(msts(y[tout], seasonal.periods = c(7, 365.25)), model = tb)      # sans réestimation
k_tb    <- length(tb$ar.coefficients) + length(tb$ma.coefficients)
e_tb    <- as.numeric(residuals(tb))                       # erreurs à un pas sur 2017-2024
bp_tb_brut <- bp(e_tb, k_tb)
# TBATS ignore la météo et les fériés : ses erreurs en gardent la trace
doy  <- pmin(yday(d$date), 365)
norm_tr <- function(v) { mo <- tapply(v[tr], doy[tr], mean); v - as.numeric(mo[as.character(doy)]) }   # normales 2012-2024, sans le test
anom_temp <- norm_tr(d$temp_moy)
cor_temp  <- cor(e_tb, anom_temp[fen])
cal  <- c("an1", "mai1", "mai8", "juil14", "aout15", "nov1", "nov11", "noel25", "paques", "ascension",
          "pentecote", "veille_ferie", "vendredi_ascension", "pont", "noel", "lendemain_fete")
met  <- c("hdd", "hdd_l", "cdd", "hddl_we", "hddl_sob")
Z <- X[, intersect(c(cal, met, ao), colnames(X))]
for (v in met) Z[, v] <- norm_tr(X[, v])                  # écarts à la normale (TBATS a déjà la saison)
Z <- Z[, colSums(Z[fen, ] != 0) > 0]
cand_tb <- list(c(1,0,0,2,0,1), c(0,0,1,2,0,1), c(2,0,0,2,0,1), c(1,0,1,2,0,1), c(1,0,0,2,0,2), c(1,0,0,1,0,2),
                c(1,0,1,1,0,1), c(1,0,1,1,0,2), c(2,0,1,1,0,2), c(1,0,2,1,0,2), c(2,0,2,1,0,2),
                c(1,0,1,2,0,2), c(3,0,1,1,0,2), c(1,0,1,0,0,2), c(2,0,1,2,0,2), c(3,0,2,1,0,2))
s_tb    <- choisir_sarma(e_tb, xreg = Z[fen, ], cand = cand_tb)
e_all   <- as.numeric(residuals(tb_all))                   # erreurs à un pas 2017 -> 2026
corr    <- filtrer(s_tb, e_all, xreg = Z[tout, ])
j1_tb_brut <- as.numeric(fitted(tb_all))[te[tout]]
j1_tb   <- j1_tb_brut + corr[te[tout]]
lg_tb   <- forecast(tb, h = sum(te), level = 95)
lg_tb_m <- as.numeric(lg_tb$mean) + as.numeric(forecast(s_tb$fit, xreg = Z[te, ], h = sum(te))$mean)
e_te_tb <- obs - j1_tb
sig_tb  <- sqrt(s_tb$fit$sigma2)
saveRDS(list(tb = tb, k_tb = k_tb, bp_brut = bp_tb_brut, sarma = s_tb[c("ordre", "k", "tab")],
             correction = "calendrier + météo", cor_temp = cor_temp, n_xreg = ncol(Z),
             bp_final = bp(residuals(s_tb$fit), s_tb$k), bp_test = bp(e_te_tb, 0),
             j1_brut = j1_tb_brut, j1 = j1_tb, long = lg_tb_m,
             long_lo = as.numeric(lg_tb$lower), long_hi = as.numeric(lg_tb$upper),
             biais_p = t.test(e_te_tb)$p.value, couverture95 = mean(abs(e_te_tb) < 1.96 * sig_tb),
             residus = as.numeric(residuals(s_tb$fit)), lambda = tb$lambda,
             composantes = tbats.components(tb)), "outputs/tbats/resultats.rds")
cat("TBATS :", as.character(tb), "| cor temp", round(cor_temp, 2), "| SARMA", s_tb$ordre,
    "| BP", signif(bp(residuals(s_tb$fit), s_tb$k), 2),
    "| MAPE J+1", mape(j1_tb), "(brut", mape(j1_tb_brut), ") long", mape(lg_tb_m), "\n")
print(s_tb$tab)
}

# =============================================================================
# CatBoost : cible Delta_7 (J+1) et niveau (long horizon)
# =============================================================================
if (faire("catboost")) {
alpha <- alpha_opt; s0 <- s_opt
tl <- d$temp_moy; for (i in 2:nrow(d)) tl[i] <- alpha * tl[i - 1] + (1 - alpha) * d$temp_moy[i]
m <- month(d$date); j <- day(d$date); fer <- d$ferie; md <- format(d$date, "%m-%d")
feat <- data.frame(
  jour_semaine = factor(d$dow), mois = factor(m), jour_annee = yday(d$date),
  ferie = as.numeric(fer),
  pont = as.numeric(!fer & ((d$dow == 5 & lag(fer, 1, FALSE)) | (d$dow == 1 & lead(fer, 1, FALSE)))),
  noel = as.numeric((m == 12 & j >= 24) | (m == 1 & j <= 2)),
  lendemain_fete = as.numeric(md %in% c("12-26", "01-02")),
  temp_moy = d$temp_moy, temp_min = d$temp_min, temp_max = d$temp_max, temp_lisse = tl,
  covid1 = as.numeric(d$date >= as.Date("2020-03-17") & d$date <= as.Date("2020-05-10")),
  covid2 = as.numeric(d$date > as.Date("2020-05-10") & d$date <= as.Date("2020-06-30")),
  sobriete = as.numeric(d$date >= as.Date("2022-10-01")))
l7 <- function(v) dplyr::lag(v, 7)
feat_d7 <- feat |> mutate(
  conso_j1 = dplyr::lag(y, 1), conso_j7 = dplyr::lag(y, 7), temp_j1 = dplyr::lag(d$temp_moy, 1),
  d7_temp_moy = temp_moy - l7(temp_moy), d7_temp_lisse = temp_lisse - l7(temp_lisse),
  d7_temp_min = temp_min - l7(temp_min), d7_temp_max = temp_max - l7(temp_max),
  d7_ferie = ferie - l7(ferie), d7_pont = pont - l7(pont), d7_noel = noel - l7(noel),
  d7_lendemain = lendemain_fete - l7(lendemain_fete),
  z_j1 = dplyr::lag(y, 1) - dplyr::lag(y, 8))
z   <- y - dplyr::lag(y, 7)
ok7 <- complete.cases(feat_d7) & !is.na(z)
dtr <- d$date <= as.Date("2023-12-31"); dva <- year(d$date) == 2024

base <- list(loss_function = "RMSE", eval_metric = "RMSE", learning_rate = 0.03, depth = 6,
             l2_leaf_reg = 3, random_seed = 2026, verbose = 0, allow_writing_files = FALSE)
pl <- function(F, lab, idx) catboost.load_pool(F[idx, ], label = if (is.null(lab)) NULL else lab[idx])
entraine <- function(F, lab, idx, M) catboost.train(pl(F, lab, idx), NULL, modifyList(base, list(iterations = M)))
arret <- function(F, lab, masque) catboost.train(pl(F, lab, dtr & masque), pl(F, lab, dva & masque),
  modifyList(base, list(iterations = 6000, od_type = "Iter", od_wait = 300, use_best_model = TRUE)))$tree_count
facteur <- sum(tr) / sum(dtr)

# J+1 (cible Delta_7)
M_z   <- arret(feat_d7, z, ok7)
cb_23 <- entraine(feat_d7, z, dtr & ok7, M_z)                       # pour les erreurs 2024 (calibration)
cb_24 <- entraine(feat_d7, z, tr & ok7, round(M_z * facteur))       # modèle final
p_va  <- y[which(dva) - 7] + catboost.predict(cb_23, pl(feat_d7, NULL, dva))
p_te  <- y[which(te) - 7]  + catboost.predict(cb_24, pl(feat_d7, NULL, te))
e_va  <- y[dva] - p_va; e_te <- obs - p_te
bp_cb_brut <- bp(e_va, 0)
s_cb  <- choisir_sarma(e_va)                                        # SARMA des erreurs, estimé sur 2024
corr_cb <- filtrer(s_cb, c(e_va, e_te))[-(seq_along(e_va))]         # e^_{t|t-1} sur le test
j1_cb <- p_te + corr_cb
e_te_c <- obs - j1_cb
# intervalles conformes par saison, calibrés sur les résidus SARMA de 2024
r_va  <- as.numeric(residuals(s_cb$fit))
hiv_va <- month(d$date[dva]) %in% c(11, 12, 1, 2, 3); hiv_te <- month(d$date[te]) %in% c(11, 12, 1, 2, 3)
qconf <- function(s) sort(abs(s))[ceiling((length(s) + 1) * 0.95)]
demi  <- ifelse(hiv_te, qconf(r_va[hiv_va]), qconf(r_va[!hiv_va]))
imp   <- catboost.get_feature_importance(cb_24, pl(feat_d7, z, tr & ok7))

# Long horizon (niveau, variables exogènes seulement)
M_l   <- arret(feat, y, TRUE)
cb_l  <- entraine(feat, y, tr, round(M_l * facteur))
lg_cb <- catboost.predict(cb_l, pl(feat, NULL, te))
sh    <- catboost.get_feature_importance(cb_l, pl(feat, y, tr), type = "ShapValues")

saveRDS(list(M_z = M_z, M_l = M_l, bp_brut = bp_cb_brut, sarma = s_cb[c("ordre", "k", "tab")],
             bp_final = bp(r_va, s_cb$k), bp_test = bp(e_te_c, 0),
             j1_brut = p_te, j1 = j1_cb, long = lg_cb, demi = demi,
             couverture95 = mean(abs(e_te_c) <= demi),
             couverture_hiv = mean((abs(e_te_c) <= demi)[hiv_te]),
             couverture_ete = mean((abs(e_te_c) <= demi)[!hiv_te]),
             biais = mean(e_te_c), biais_p = t.test(e_te_c)$p.value,
             mape_appr = round(100 * mean(abs(y[tr & ok7] - (y[which(tr & ok7) - 7] +
               catboost.predict(cb_24, pl(feat_d7, NULL, tr & ok7)))) / y[tr & ok7]), 2),
             mape_val = round(100 * mean(abs(e_va) / y[dva]), 2),
             importance = data.frame(variable = rownames(imp), importance = imp[, 1]),
             shap_temp = data.frame(temp = tl[tr], shap = sh[, which(names(feat) == "temp_lisse")]),
             hors_domaine = round(100 * mean(d$temp_moy[te] < min(d$temp_moy[tr]) | d$temp_moy[te] > max(d$temp_moy[tr])), 2)),
        "outputs/catboost/resultats.rds")
cat("CatBoost : SARMA", s_cb$ordre, "| BP 2024", signif(bp(r_va, s_cb$k), 2), "| BP test", signif(bp(e_te_c, 0), 2),
    "| MAPE J+1", mape(j1_cb), "(brut", mape(p_te), ") long", mape(lg_cb),
    "| couverture", round(100 * mean(abs(e_te_c) <= demi), 1), "| biais p", signif(t.test(e_te_c)$p.value, 2), "\n")
}
