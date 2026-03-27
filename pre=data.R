# =========================
# 1. Penyiapan data imputasi
# =========================

library(dplyr)
library(lubridate)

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
# 5. Simpan file hasil miss10
# =========================

save(mask_idx, file = "D:/akurasi imputasi/mask_idx_miss10_Stasiun Klimatologi Malang.RData")

output_path <- "D:/akurasi imputasi/miss10_Stasiun Klimatologi Malang.csv"

write.table(df_miss, file = output_path,
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)