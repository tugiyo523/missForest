# =========================
# 1. LIBRARY
# =========================
library(dplyr)
library(lubridate)
library(quantregForest)
library(Metrics)
library(zoo)
library(MASS)

# =========================
# 2. LOAD DATA
# =========================
load("D:/akurasi imputasi/mask_idx_miss10_Stasiun Klimatologi Malang.RData")

df_asli <- read.csv("D:/Data BMKG-1/Data BMKG Seluruh Indonesia/bmkg_csv-1991-2020/Stasiun Klimatologi Malang.csv", sep="\t")
df_miss <- read.csv("D:/akurasi imputasi/miss10_Stasiun Klimatologi Malang.csv", sep="\t")

# =========================
# 3. PREPROCESSING
# =========================
df_proc <- df_miss %>%
  select(-vmean,-lat,-lon,-sts,-elev,-id)

df_proc$Tanggal <- as.Date(df_proc$Tanggal)
df_proc <- df_proc %>% arrange(Tanggal)

cols_num <- c("Tmin","Tmax","Tmean","RH","Pr","Sun")
df_proc[cols_num] <- lapply(df_proc[cols_num], as.numeric)

# =========================
# 4. FEATURE ENGINEERING (UPGRADE)
# =========================
df_proc <- df_proc %>%
  mutate(
    Month = month(Tanggal),
    DOY   = yday(Tanggal),
    monsun = ifelse(Month %in% c(11,12,1,2,3),1,0),
    
    # Lag panjang
    Pr_lag1 = lag(Pr,1),
    Pr_lag2 = lag(Pr,2),
    Pr_lag3 = lag(Pr,3),
    Pr_lag5 = lag(Pr,5),
    Pr_lag7 = lag(Pr,7),
    
    # Rolling
    Pr_roll3 = zoo::rollapply(Pr,3,sum,fill=NA,align="right"),
    Pr_roll5 = zoo::rollapply(Pr,5,sum,fill=NA,align="right"),
    
    # Season split
    season = ifelse(Month %in% c(11,12,1,2,3),"rainy","dry")
  )

# =========================
# 5. DATA TRAINING
# =========================
vars_model <- c("Pr","Tmin","Tmax","Tmean","RH","Sun",
                "Month","DOY","monsun",
                "Pr_lag1","Pr_lag2","Pr_lag3","Pr_lag5","Pr_lag7",
                "Pr_roll3","Pr_roll5")

train_data <- df_proc %>%
  select(all_of(vars_model)) %>%
  na.omit()

# 🔥 LOG TRANSFORM
train_data$Pr_log <- log1p(train_data$Pr)

# =========================
# 6. MODEL QRF
# =========================
model_qrf <- quantregForest(
  x = train_data[, -c(1, ncol(train_data))],
  y = train_data$Pr_log,
  ntree = 500
)

# =========================
# 7. IMPUTASI
# =========================
df_impute <- df_proc

idx_na <- which(is.na(df_proc$Pr))
data_pred <- df_proc[idx_na, ]

vars_pred <- c("Tmin","Tmax","Tmean","RH","Sun",
               "Month","DOY","monsun",
               "Pr_lag1","Pr_lag2","Pr_lag3","Pr_lag5","Pr_lag7",
               "Pr_roll3","Pr_roll5")

# isi NA prediktor
for(col in vars_pred){
  med <- median(df_proc[[col]], na.rm=TRUE)
  data_pred[[col]][is.na(data_pred[[col]])] <- med
}

# lag khusus → nol
lag_cols <- c("Pr_lag1","Pr_lag2","Pr_lag3","Pr_lag5","Pr_lag7")
for(col in lag_cols){
  data_pred[[col]][is.na(data_pred[[col]])] <- 0
}

# rolling juga
roll_cols <- c("Pr_roll3","Pr_roll5")
for(col in roll_cols){
  data_pred[[col]][is.na(data_pred[[col]])] <- 0
}

# cek NA
if(sum(is.na(data_pred[, vars_pred])) > 0){
  stop("Masih ada NA di prediktor!")
}

# 🔥 PREDIKSI LOG
pred_log <- predict(model_qrf, data_pred[, vars_pred], what=0.5)

# balik ke mm
pred_pr <- expm1(pred_log)

# isi imputasi
df_impute$Pr[idx_na] <- pred_pr
df_impute$Pr[is.na(df_impute$Pr)] <- 0

df_final <- df_impute

cat("Sisa NA:", sum(is.na(df_final$Pr)), "\n")

# =========================
# 8. EVALUASI
# =========================
idx <- mask_idx[["Pr"]]

obs_pr <- df_asli$Pr[idx]
imp_pr <- df_final$Pr[idx]

valid <- complete.cases(obs_pr, imp_pr)

rmse_val <- rmse(obs_pr[valid], imp_pr[valid])
mae_val  <- mae(obs_pr[valid], imp_pr[valid])

cat("RMSE:", rmse_val,"\n")
cat("MAE :", mae_val,"\n")

# =========================
# 9. INDEKS HUJAN
# =========================
rain_index <- function(pr){
  data.frame(
    WetDays = sum(pr>=1, na.rm=TRUE),
    R10mm   = sum(pr>=10, na.rm=TRUE),
    RX1day  = max(pr, na.rm=TRUE),
    CDD     = {
      dry <- pr<1
      if(any(dry)) max(rle(dry)$lengths[rle(dry)$values]) else 0
    }
  )
}

idx_obs <- rain_index(obs_pr)
idx_imp <- rain_index(imp_pr)

tbl_pr <- data.frame(
  Indeks = names(idx_obs),
  OBS = as.numeric(idx_obs),
  IMP = as.numeric(idx_imp)
)

tbl_pr$Bias <- (tbl_pr$IMP - tbl_pr$OBS)/tbl_pr$OBS*100
print(tbl_pr)

# =========================
# 10. KESIMPULAN
# =========================
score <- mean(abs(tbl_pr$Bias))

kesimpulan <- ifelse(score <= 10,"Baik",
                     ifelse(score <=25,"Sedang","Buruk"))

cat("\nKESIMPULAN:",kesimpulan,"\n")