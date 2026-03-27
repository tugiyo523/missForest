# =========================
# 1. Load package
# =========================
library(ggplot2)
library(reshape2)
library(naniar)
library(dplyr)
library(lubridate)
library(missForest)

#lakukan tanpa transformasi, dengan, dengan monsun ....dengan lag
# saat variasi metode itu ..menggunakan fitur missing 10% yg sama 

# =========================
# 2. Baca data
# =========================
file_path <- "D:/Data BMKG-1/Data BMKG Seluruh Indonesia/bmkg_csv-1991-2020/Stasiun Klimatologi Malang.csv"

df <- read.csv(file_path, sep = "\t", stringsAsFactors = FALSE)

# =========================
# 3. Tentukan kolom target missing
# =========================
cols_target <- c("Tmin","Tmax","Tmean","RH","Pr","Sun")

# =========================
# 4. Simpan data asli (untuk evaluasi)
# =========================
df_asli <- df

# =========================
# 5. Buat missing 10% (hanya data valid)
# =========================
set.seed(123)

df_miss <- df
mask_idx <- list()

for(col in cols_target){
  idx_valid <- which(!is.na(df_miss[[col]]))
  idx_miss  <- sample(idx_valid, size = round(0.10 * length(idx_valid)))
  
  df_miss[idx_miss, col] <- NA
  mask_idx[[col]] <- idx_miss
}

# =========================
# 6. Preprocessing
# =========================
df_proc <- df_miss %>%
  dplyr::select(-vmean, -lat, -lon, -sts, -elev)

df_proc$Tanggal <- as.Date(df_proc$Tanggal)
df_proc <- df_proc %>% arrange(Tanggal)

cols_num <- c("Tmin","Tmax","Tmean","RH","Pr","Sun")
df_proc[cols_num] <- lapply(df_proc[cols_num], as.numeric)

# =========================
# 7. Transformasi
# =========================
df_proc$Pr    <- log1p(df_proc$Pr)
df_proc$Sun   <- log1p(df_proc$Sun)


# =========================
# 8. Feature Engineering (TANPA LAG)
# =========================
df_proc <- df_proc %>%
  mutate(
    Bulan = month(Tanggal),
    sin_bulan = sin(2*pi*Bulan/12),
    cos_bulan = cos(2*pi*Bulan/12)
  )

# =========================
# 9. Siapkan data imputasi
# =========================
tanggal <- df_proc$Tanggal

df_imp <- df_proc %>%
  dplyr::select(-Tanggal)

# =========================
# 10. Imputasi missForest
# =========================
set.seed(123)

hasil <- missForest(
  df_imp,
  ntree = 300,
  maxiter = 10,
  mtry = floor(sqrt(ncol(df_imp))),
  verbose = TRUE
)

df_imputed <- hasil$ximp

# =========================
# 11. Kembalikan skala asli
# =========================
df_imputed$Pr    <- expm1(df_imputed$Pr)
df_imputed$Sun   <- expm1(df_imputed$Sun)


# =========================
# 12. Gabungkan kembali tanggal
# =========================
df_final <- cbind(Tanggal = tanggal, df_imputed)

# =========================
# 13. Simpan hasil imputasi
# =========================
write.table(df_final,
            file = "D:/akurasi imputasi/hasil_imputasi_no_lag.csv",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)


#Evaluasi
library(Metrics)

var_non_hujan <- c("Tmin","Tmax","Tmean","RH","Sun")

eval_non <- lapply(var_non_hujan, function(v){
  
  idx <- mask_idx[[v]]
  
  obs <- df_asli[[v]][idx]
  imp <- df_final[[v]][idx]
  
  rmse_v <- rmse(obs, imp)
  mae_v  <- mae(obs, imp)
  cor_v  <- cor(obs, imp, use = "complete.obs")
  
  # kriteria
  kelas <- ifelse(cor_v >= 0.9 & rmse_v <= sd(df_asli[[v]], na.rm=TRUE)*0.3, "Baik",
                  ifelse(cor_v >= 0.7, "Sedang", "Buruk"))
  
  data.frame(
    Variabel = v,
    RMSE = rmse_v,
    MAE  = mae_v,
    COR  = cor_v,
    Kesimpulan = kelas
  )
})

tbl_non_hujan <- do.call(rbind, eval_non)

print(tbl_non_hujan)

#hujan
idx <- mask_idx[["Pr"]]

obs_pr <- df_asli$Pr[idx]
imp_pr <- df_final$Pr[idx]

eval_pr_basic <- data.frame(
  RMSE = rmse(obs_pr, imp_pr),
  MAE  = mae(obs_pr, imp_pr),
  COR  = cor(obs_pr, imp_pr, use="complete.obs")
)

print(eval_pr_basic)


library(zoo)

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
      max(rle(dry)$lengths[rle(dry)$values], na.rm=TRUE)
    }
  )
}

idx_obs <- rain_index(df_asli$Pr)
idx_imp <- rain_index(df_final$Pr)

tbl_pr <- data.frame(
  Indeks = names(idx_obs),
  OBS    = as.numeric(idx_obs),
  IMP    = as.numeric(idx_imp)
)

tbl_pr$BiasRelatif <- (tbl_pr$IMP - tbl_pr$OBS) / tbl_pr$OBS * 100

# klasifikasi
tbl_pr$Kesimpulan <- ifelse(
  abs(tbl_pr$BiasRelatif) <= 10, "Baik",
  ifelse(abs(tbl_pr$BiasRelatif) <= 25, "Sedang", "Buruk")
)

print(tbl_pr)

library(MASS)

pr_obs <- df_asli$Pr[df_asli$Pr > 0 & !is.na(df_asli$Pr)]
pr_imp <- df_final$Pr[df_final$Pr > 0 & !is.na(df_final$Pr)]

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


# Hitung skor dari indeks hujan
score_indeks <- ifelse(tbl_pr$Kesimpulan == "Baik", 3,
                       ifelse(tbl_pr$Kesimpulan == "Sedang", 2, 1))

# Hitung skor gamma
score_gamma <- ifelse(gamma_tbl$Kesimpulan == "Baik", 3,
                      ifelse(gamma_tbl$Kesimpulan == "Sedang", 2, 1))

# Rata-rata skor
mean_indeks <- mean(score_indeks)
mean_gamma  <- mean(score_gamma)

# Gabungkan skor
score_total <- mean(c(mean_indeks, mean_gamma))

# Klasifikasi akhir
kesimpulan_hujan <- ifelse(score_total >= 2.5, "Baik",
                           ifelse(score_total >= 1.75, "Sedang", "Buruk"))

# Tabel ringkasan
summary_hujan <- data.frame(
  Mean_Skor_Indeks = mean_indeks,
  Mean_Skor_Gamma  = mean_gamma,
  Skor_Total       = score_total,
  Kesimpulan_Akhir = kesimpulan_hujan
)

print(summary_hujan)


# Hitung skor dari indeks hujan
score_indeks <- ifelse(tbl_pr$Kesimpulan == "Baik", 3,
                       ifelse(tbl_pr$Kesimpulan == "Sedang", 2, 1))

# Hitung skor gamma
score_gamma <- ifelse(gamma_tbl$Kesimpulan == "Baik", 3,
                      ifelse(gamma_tbl$Kesimpulan == "Sedang", 2, 1))

# Rata-rata skor
mean_indeks <- mean(score_indeks)
mean_gamma  <- mean(score_gamma)

# Gabungkan skor
score_total <- mean(c(mean_indeks, mean_gamma))

# Klasifikasi akhir
kesimpulan_hujan <- ifelse(score_total >= 2.5, "Baik",
                           ifelse(score_total >= 1.75, "Sedang", "Buruk"))

# Tabel ringkasan
summary_hujan <- data.frame(
  Mean_Skor_Indeks = mean_indeks,
  Mean_Skor_Gamma  = mean_gamma,
  Skor_Total       = score_total,
  Kesimpulan_Akhir = kesimpulan_hujan
)

print(summary_hujan)

interpretasi <- if(kesimpulan_hujan == "Baik"){
  "Imputasi hujan sangat baik: mampu mempertahankan pola, frekuensi, dan distribusi ekstrem."
} else if(kesimpulan_hujan == "Sedang"){
  "Imputasi hujan cukup baik: pola umum tertangkap namun masih ada deviasi pada ekstrem atau distribusi."
} else {
  "Imputasi hujan kurang baik: distribusi dan karakteristik hujan tidak terjaga dengan baik."
}

interpretasi

library(openxlsx)

# Buat workbook
wb <- createWorkbook()

# Sheet 1: Non-hujan
addWorksheet(wb, "Non_Hujan")
writeData(wb, "Non_Hujan", tbl_non_hujan)

# Sheet 2: Indeks Hujan
addWorksheet(wb, "Indeks_Hujan")
writeData(wb, "Indeks_Hujan", tbl_pr)

# Sheet 3: Gamma
addWorksheet(wb, "Gamma")
writeData(wb, "Gamma", gamma_tbl)

# Sheet 4: Ringkasan Hujan
addWorksheet(wb, "Summary_Hujan")
writeData(wb, "Summary_Hujan", summary_hujan)

# Sheet 5: Interpretasi
addWorksheet(wb, "Interpretasi")
writeData(wb, "Interpretasi", data.frame(Keterangan = interpretasi))

# Simpan file
saveWorkbook(wb, "D:/akurasi imputasi/hasil_evaluasi_imputasi.xlsx", overwrite = TRUE)