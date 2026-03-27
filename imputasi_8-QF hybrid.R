# =========================
# 1. LIBRARY
# =========================
library(dplyr)
library(lubridate)
library(forecast)
library(imputeTS)
library(quantregForest)
library(Metrics)
library(zoo)
library(MASS)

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
    Pr_lag1 = lag(Pr,1),
    Pr_lag2 = lag(Pr,2),
    Pr_lag3 = lag(Pr,3)
  )

# =========================
# 5. STEP-1: ARIMA + KALMAN
# =========================
ts_pr <- ts(df_proc$Pr, frequency = 12) # 12 ringan

#ts_kalman <- na_kalman(ts_pr, model = "StructTS")
ts_kalman <- na_kalman(ts_pr, model = "auto.arima") #ringan

df_kalman <- df_proc
df_kalman$Pr_filled <- as.numeric(ts_kalman)

cat("Sisa NA setelah Kalman:", sum(is.na(df_kalman$Pr_filled)), "\n")

# =========================
# 6. STEP-2: QRF TRAINING
# =========================
vars_model <- c("Pr_filled","Tmin","Tmax","Tmean","RH","Sun",
                "Month","DOY","monsun","Pr_lag1","Pr_lag2","Pr_lag3")

train_data <- df_kalman %>%
  dplyr:: select(all_of(vars_model)) %>%
  na.omit()

model_qrf <- quantregForest(
  x = train_data[, -1],
  y = train_data$Pr_filled,
  ntree = 500
)

# =========================
# 7. PREDIKSI QRF (REFINEMENT)
# =========================
df_pred <- df_kalman

vars_pred <- c("Tmin","Tmax","Tmean","RH","Sun",
               "Month","DOY","monsun",
               "Pr_lag1","Pr_lag2","Pr_lag3")

# isi NA prediktor
for(col in vars_pred){
  med <- median(df_kalman[[col]], na.rm=TRUE)
  df_pred[[col]][is.na(df_pred[[col]])] <- med
}

# lag -> 0
df_pred$Pr_lag1[is.na(df_pred$Pr_lag1)] <- 0
df_pred$Pr_lag2[is.na(df_pred$Pr_lag2)] <- 0
df_pred$Pr_lag3[is.na(df_pred$Pr_lag3)] <- 0

# prediksi QRF
pred_qrf <- predict(
  model_qrf,
  newdata = df_pred[, vars_pred],
  what = 0.5
)

pred_qrf[is.na(pred_qrf)] <- median(train_data$Pr_filled, na.rm=TRUE)

# =========================
# 8. HYBRID FINAL
# =========================
df_final <- df_kalman

# kombinasi: Kalman + koreksi QRF
df_final$Pr <- 0.5 * df_kalman$Pr_filled + 0.5 * pred_qrf

# pastikan non-negatif
df_final$Pr[df_final$Pr < 0] <- 0

cat("Sisa NA final:", sum(is.na(df_final$Pr)), "\n")

# =========================
# 9. EVALUASI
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
# 10. INDEKS HUJAN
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
# 11. DISTRIBUSI GAMMA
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