# =========================
# 1. LIBRARY
# =========================
library(dplyr)
library(lubridate)
library(forecast)
library(Metrics)
library(zoo)

load("D:/akurasi imputasi/mask_idx_miss10_Stasiun Klimatologi Malang.RData")

#lakukan tanpa transformasi, dengan, dengan monsun ....dengan lag
# saat variasi metode itu ..menggunakan fitur missing 10% yg sama 

# =========================
# 2. Baca data
# =========================

file_path1 <- "D:/Data BMKG-1/Data BMKG Seluruh Indonesia/bmkg_csv-1991-2020/Stasiun Klimatologi Malang.csv"

df_asli <- read.csv(file_path1, sep = "\t", stringsAsFactors = FALSE)


file_path <- "D:/akurasi imputasi/miss10_Stasiun Klimatologi Malang.csv"

df_miss <- read.csv(file_path, sep = "\t", stringsAsFactors = FALSE)


# =========================
# 6. Preprocessing
# =========================
df_proc <- df_miss %>%
  dplyr::select(-vmean, -lat, -lon, -sts, -elev, -id)

df_proc$Tanggal <- as.Date(df_proc$Tanggal)
df_proc <- df_proc %>% arrange(Tanggal)

cols_num <- c("Tmin","Tmax","Tmean","RH","Pr","Sun")
df_proc[cols_num] <- lapply(df_proc[cols_num], as.numeric)



# =========================
# 2. PREPROCESSING
# =========================
df_proc <- df_proc %>%
  arrange(Tanggal)

# =========================
# 3. SIAPKAN TIME SERIES
# =========================
ts_pr <- ts(df_proc$Pr, frequency = 365)

# variabel eksternal
xreg <- df_proc %>%
  dplyr:: select(Tmin, Tmax, Tmean, RH, Sun) %>%
  as.matrix()

# =========================
# 4. MODEL ARIMAX (AUTO)
# =========================
model_arimax <- auto.arima(
  ts_pr,
  xreg = xreg,
  seasonal = TRUE,
  stepwise = FALSE,
  approximation = FALSE
)

summary(model_arimax)

# =========================
# 5. IMPUTASI MISSING
# =========================
# gunakan Kalman smoothing

install.packages("imputeTS")
library(imputeTS)
ts_impute <- na_kalman(ts_pr, model = "auto.arima")

df_impute <- df_proc
df_impute$Pr <- as.numeric(ts_impute)

df_final <- df_impute

cat("Sisa NA:", sum(is.na(df_final$Pr)), "\n")

# =========================
# 6. EVALUASI
# =========================
idx <- mask_idx[["Pr"]]

obs_pr <- df_asli$Pr[idx]
imp_pr <- df_final$Pr[idx]

valid <- complete.cases(obs_pr, imp_pr)

rmse_val <- rmse(obs_pr[valid], imp_pr[valid])
mae_val  <- mae(obs_pr[valid], imp_pr[valid])

cor_v  <- cor(obs_pr[valid], imp_pr[valid], use = "complete.obs")
cor_v
cat("RMSE:", rmse_val, "\n")
cat("MAE :", mae_val, "\n")

# =========================
# 7. VISUAL CHECK
# =========================
plot(df_asli$Pr, type="l", col="black", main="OBS vs IMP")
lines(df_final$Pr, col="red")
legend("topright", legend=c("OBS","IMP"), col=c("black","red"), lty=1)

