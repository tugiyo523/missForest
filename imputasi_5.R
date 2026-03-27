# =========================
# 1. LIBRARY
# =========================
library(dplyr)
library(lubridate)
library(randomForest)
library(MASS)
library(Metrics)
library(zoo)

# =========================
# 2. LOAD DATA
# =========================
load("D:/akurasi imputasi/mask_idx_miss10_Stasiun Klimatologi Malang.RData")

file_path1 <- "D:/Data BMKG-1/Data BMKG Seluruh Indonesia/bmkg_csv-1991-2020/Stasiun Klimatologi Malang.csv"
df_asli <- read.csv(file_path1, sep = "\t", stringsAsFactors = FALSE)

file_path <- "D:/akurasi imputasi/miss10_Stasiun Klimatologi Malang.csv"
df_miss <- read.csv(file_path, sep = "\t", stringsAsFactors = FALSE)

# =========================
# 3. PREPROCESSING
# =========================
df_proc <- df_miss %>%
 dplyr:: select(-vmean, -lat, -lon, -sts, -elev, -id)

df_proc$Tanggal <- as.Date(df_proc$Tanggal)
df_proc <- df_proc %>% arrange(Tanggal)

cols_num <- c("Tmin","Tmax","Tmean","RH","Pr","Sun")
df_proc[cols_num] <- lapply(df_proc[cols_num], as.numeric)

# =========================
# 4. FEATURE ENGINEERING
# =========================
df_proc <- df_proc %>%
  mutate(
    Month = month(Tanggal),
    DOY   = yday(Tanggal),
    monsun = ifelse(Month %in% c(11,12,1,2,3), 1, 0),
    RainOccur = ifelse(Pr > 0, 1, 0)
  )

# =========================
# 5. MODEL KEJADIAN HUJAN
# =========================
vars_occ <- c("RainOccur","Tmin","Tmax","Tmean","RH","Sun","Month","DOY","monsun")

train_occ <- df_proc %>%
  dplyr:: select(all_of(vars_occ)) %>%
  na.omit()

model_occ <- randomForest(
  as.factor(RainOccur) ~ Tmin + Tmax + Tmean + RH + Sun + Month + DOY + monsun,
  data = train_occ,
  ntree = 300
)

# =========================
# 6. MODEL INTENSITAS
# =========================
vars_int <- c("Pr","Tmin","Tmax","Tmean","RH","Sun","Month","DOY","monsun")

train_int <- df_proc %>%
  filter(Pr > 0) %>%
  dplyr:: select(all_of(vars_int)) %>%
  na.omit()

model_int_rf <- randomForest(
  Pr ~ Tmin + Tmax + Tmean + RH + Sun + Month + DOY + monsun,
  data = train_int,
  ntree = 300
)

# =========================
# 7. FIT GAMMA
# =========================
fit_gamma <- fitdistr(train_int$Pr, "gamma")
shape <- fit_gamma$estimate["shape"]
rate  <- fit_gamma$estimate["rate"]

# =========================
# 8. IMPUTASI TWO-STEP
# =========================
df_impute <- df_proc

idx_na <- which(is.na(df_proc$Pr))
data_pred <- df_proc[idx_na, ]

# isi NA prediktor
for(col in c("Tmin","Tmax","Tmean","RH","Sun")){
  med <- median(df_proc[[col]], na.rm=TRUE)
  data_pred[[col]][is.na(data_pred[[col]])] <- med
}

# STEP-1
prob_rain <- predict(model_occ, data_pred, type="prob")[,2]
prob_rain[is.na(prob_rain)] <- mean(prob_rain, na.rm=TRUE)

set.seed(123)
rain_flag <- rbinom(length(prob_rain), 1, prob_rain)
rain_flag[is.na(rain_flag)] <- 0

# STEP-2
pred_rf <- predict(model_int_rf, data_pred)
pred_rf[is.na(pred_rf)] <- median(train_int$Pr, na.rm=TRUE)

gamma_noise <- rgamma(length(pred_rf), shape=shape, rate=rate)
rain_value <- pred_rf + gamma_noise * 0.2

# assign
df_impute$Pr[idx_na] <- 0
idx_rain <- idx_na[rain_flag == 1]
df_impute$Pr[idx_rain] <- rain_value[rain_flag == 1]

# final clean
df_impute$Pr[is.na(df_impute$Pr)] <- 0

# =========================
# 9. FINAL DATA
# =========================
df_final <- df_impute

cat("Sisa NA:", sum(is.na(df_final$Pr)), "\n")

# =========================
# 10. EVALUASI HUJAN
# =========================
idx <- mask_idx[["Pr"]]

obs_pr <- df_asli$Pr[idx]
imp_pr <- df_final$Pr[idx]

valid <- complete.cases(obs_pr, imp_pr)

rmse_val <- rmse(obs_pr[valid], imp_pr[valid])
mae_val  <- mae(obs_pr[valid], imp_pr[valid])

cat("RMSE:", rmse_val, "\n")
cat("MAE :", mae_val, "\n")

# =========================
# 11. INDEKS HUJAN
# =========================
rain_index <- function(pr){
  data.frame(
    WetDays = sum(pr >= 1, na.rm=TRUE),
    R10mm   = sum(pr >= 10, na.rm=TRUE),
    RX1day  = max(pr, na.rm=TRUE),
    CDD     = {
      dry <- pr < 1
      if(any(dry)) max(rle(dry)$lengths[rle(dry)$values]) else 0
    }
  )
}

idx_obs <- rain_index(obs_pr)
idx_imp <- rain_index(imp_pr)

print(data.frame(
  Indeks = names(idx_obs),
  OBS = as.numeric(idx_obs),
  IMP = as.numeric(idx_imp)
))

# =========================
# 12. GAMMA CHECK
# =========================
pr_obs <- obs_pr[obs_pr > 0]
pr_imp <- imp_pr[imp_pr > 0]

fit_obs <- fitdistr(pr_obs, "gamma")
fit_imp <- fitdistr(pr_imp, "gamma")

print(data.frame(
  Parameter = c("Shape","Rate"),
  OBS = fit_obs$estimate,
  IMP = fit_imp$estimate
))


# =========================
# 13. EVALUASI NON-HUJAN
# =========================
var_non_hujan <- c("Tmin","Tmax","Tmean","RH","Pr" ,"Sun")

safe_rmse <- function(obs, imp){
  idx <- complete.cases(obs, imp)
  rmse(obs[idx], imp[idx])
}

safe_mae <- function(obs, imp){
  idx <- complete.cases(obs, imp)
  mae(obs[idx], imp[idx])
}

tbl_non <- lapply(var_non_hujan, function(v){
  idx <- mask_idx[[v]]
  
  obs <- df_asli[[v]][idx]
  imp <- df_final[[v]][idx]
  
  data.frame(
    Variabel = v,
    RMSE = safe_rmse(obs, imp),
    MAE  = safe_mae(obs, imp)
  )
})

tbl_non <- do.call(rbind, tbl_non)
print(tbl_non)

# =========================
# 14. EVALUASI HUJAN DASAR
# =========================
idx <- mask_idx[["Pr"]]

obs_pr <- df_asli$Pr[idx]
imp_pr <- df_final$Pr[idx]

valid <- complete.cases(obs_pr, imp_pr)

rmse_pr <- rmse(obs_pr[valid], imp_pr[valid])
mae_pr  <- mae(obs_pr[valid], imp_pr[valid])

eval_pr <- data.frame(RMSE = rmse_pr, MAE = mae_pr)
print(eval_pr)

# =========================
# 15. INDEKS HUJAN
# =========================
rain_index <- function(pr){
  data.frame(
    WetDays = sum(pr >= 1, na.rm=TRUE),
    MeanWet = mean(pr[pr >= 1], na.rm=TRUE),
    R10mm   = sum(pr >= 10, na.rm=TRUE),
    R20mm   = sum(pr >= 20, na.rm=TRUE),
    RX1day  = max(pr, na.rm=TRUE),
    RX5day  = max(zoo::rollapply(pr, 5, sum, fill=NA, align="right"), na.rm=TRUE),
    CDD     = {
      dry <- pr < 1
      if(any(dry)) max(rle(dry)$lengths[rle(dry)$values]) else 0
    }
  )
}

idx_obs <- rain_index(obs_pr)
idx_imp <- rain_index(imp_pr)

tbl_pr <- data.frame(
  Indeks = names(idx_obs),
  OBS    = as.numeric(idx_obs),
  IMP    = as.numeric(idx_imp)
)

tbl_pr$BiasRelatif <- (tbl_pr$IMP - tbl_pr$OBS) / tbl_pr$OBS * 100

tbl_pr$Kesimpulan <- ifelse(
  abs(tbl_pr$BiasRelatif) <= 10, "Baik",
  ifelse(abs(tbl_pr$BiasRelatif) <= 25, "Sedang", "Buruk")
)

print(tbl_pr)

# =========================
# 16. UJI DISTRIBUSI GAMMA
# =========================
pr_obs <- obs_pr[obs_pr > 0]
pr_imp <- imp_pr[imp_pr > 0]

fit_obs <- fitdistr(pr_obs, "gamma")
fit_imp <- fitdistr(pr_imp, "gamma")

gamma_tbl <- data.frame(
  Parameter = c("Shape","Rate"),
  OBS = fit_obs$estimate,
  IMP = fit_imp$estimate
)

gamma_tbl$RelBias <- abs(gamma_tbl$IMP - gamma_tbl$OBS) / gamma_tbl$OBS

gamma_tbl$Kesimpulan <- ifelse(
  gamma_tbl$RelBias <= 0.1, "Baik",
  ifelse(gamma_tbl$RelBias <= 0.3, "Sedang", "Buruk")
)

print(gamma_tbl)

# =========================
# 17. SKOR KOMPREHENSIF
# =========================
score_indeks <- ifelse(tbl_pr$Kesimpulan == "Baik", 3,
                       ifelse(tbl_pr$Kesimpulan == "Sedang", 2, 1))

score_gamma <- ifelse(gamma_tbl$Kesimpulan == "Baik", 3,
                      ifelse(gamma_tbl$Kesimpulan == "Sedang", 2, 1))

mean_indeks <- mean(score_indeks)
mean_gamma  <- mean(score_gamma)

score_total <- mean(c(mean_indeks, mean_gamma))

kesimpulan_hujan <- ifelse(score_total >= 2.5, "Baik",
                           ifelse(score_total >= 1.75, "Sedang", "Buruk"))

summary_hujan <- data.frame(
  Mean_Skor_Indeks = mean_indeks,
  Mean_Skor_Gamma  = mean_gamma,
  Skor_Total       = score_total,
  Kesimpulan_Akhir = kesimpulan_hujan
)

print(summary_hujan)

# =========================
# 18. INTERPRETASI OTOMATIS
# =========================
interpretasi <- if(kesimpulan_hujan == "Baik"){
  "Imputasi hujan sangat baik: mampu mempertahankan frekuensi kejadian, distribusi Gamma, dan ekstrem hujan."
} else if(kesimpulan_hujan == "Sedang"){
  "Imputasi hujan cukup baik: pola umum hujan tertangkap, namun masih terdapat deviasi pada intensitas ekstrem."
} else {
  "Imputasi hujan kurang baik: distribusi dan karakteristik hujan belum terwakili dengan baik."
}

cat("\nKESIMPULAN AKHIR:\n")
cat(interpretasi, "\n")

library(patchwork)

plots <- lapply(cols_num, function(v){
  
  idx <- mask_idx[[v]]
  
  df_plot <- data.frame(
    Tanggal = df_final$Tanggal[idx],
    Asli = df_asli[[v]][idx],
    Imputasi = df_final[[v]][idx]
  )
  
  df_long <- reshape2::melt(df_plot, id.vars = "Tanggal")
  
  ggplot(df_long, aes(x = Tanggal, y = value, color = variable)) +
    geom_line() +
    labs(title = v) +
    theme_minimal()
})

wrap_plots(plots)