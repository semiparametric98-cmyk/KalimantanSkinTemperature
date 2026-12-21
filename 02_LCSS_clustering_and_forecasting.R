library(cluster)
library(splines)
library(car)
library(carData)
library(sandwich)
library(effects)
library(spatstat)
library(dtw)

data<-read.csv2(file.choose(),header=TRUE) #memanggil data

# Memeriksa struktur data
dim(data)
head(data[, 1:6])

# Mengambil nama kabupaten/kota
nama <- trimws(data[[1]])

# Mengambil data runtun waktu
X <- as.matrix(data[, -1])

# Memastikan data numerik
storage.mode(X) <- "numeric"

# Memeriksa dimensi
dim(X)

########################################################
# 1. NORMALISASI DATA
########################################################

scaled.dat <- scale(X)

scaled.dat <- as.matrix(scaled.dat)
storage.mode(scaled.dat) <- "numeric"

# Memastikan setiap kabupaten/kota memiliki label
if (is.null(rownames(scaled.dat))) {
  rownames(scaled.dat) <- paste0(
    "Kabupaten_Kota_", seq_len(nrow(scaled.dat))
  )
}

# Memastikan dimensi data
dim(scaled.dat)

########################################################
# 2. FUNGSI JARAK LCSS
########################################################

lcss_distance <- function(x, y, epsilon = 0.5, sigma = 12) {
  
  n <- length(x)
  m <- length(y)
  
  L <- matrix(0, nrow = n + 1, ncol = m + 1)
  
  for (i in seq_len(n)) {
    for (j in seq_len(m)) {
      
      if (abs(i - j) <= sigma &&
          abs(x[i] - y[j]) <= epsilon) {
        
        L[i + 1, j + 1] <- L[i, j] + 1
        
      } else {
        
        L[i + 1, j + 1] <- max(
          L[i, j + 1],
          L[i + 1, j]
        )
      }
    }
  }
  
  # Jarak LCSS ternormalisasi
  1 - L[n + 1, m + 1] / min(n, m)
}


########################################################
# 3. MEMBENTUK MATRIKS JARAK LCSS
########################################################

hitung_lcss <- function(data, epsilon = 0.5, sigma = 12) {
  
  n <- nrow(data)
  
  jarak <- matrix(
    0,
    nrow = n,
    ncol = n,
    dimnames = list(rownames(data), rownames(data))
  )
  
  for (i in seq_len(n - 1)) {
    
    cat("Menghitung LCSS:", i, "dari", n - 1, "\n")
    
    for (j in seq.int(i + 1, n)) {
      
      d <- lcss_distance(
        x = as.numeric(data[i, ]),
        y = as.numeric(data[j, ]),
        epsilon = epsilon,
        sigma = sigma
      )
      
      jarak[i, j] <- d
      jarak[j, i] <- d
    }
  }
  
  as.dist(jarak)
}


########################################################
# 4. MENGHITUNG JARAK LCSS
########################################################

# Parameter awal
epsilon_lcss <- 0.5
sigma_lcss <- 12

dist_lcss <- hitung_lcss(
  data = scaled.dat,
  epsilon = epsilon_lcss,
  sigma = sigma_lcss
)

# Memeriksa hasil
print(dist_lcss)
dim(as.matrix(dist_lcss))

########################################################
# 5. MENENTUKAN METODE DAN JUMLAH CLUSTER
########################################################

library(cluster)

methods <- c(
  "ward.D",
  "ward.D2",
  "single",
  "complete",
  "average",
  "mcquitty",
  "median",
  "centroid"
)

k_range <- 2:20 

hasil_detail <- data.frame()
hasil_optimal <- data.frame()


########################################################
# 6. EVALUASI SILHOUETTE
########################################################

for (m in methods) {
  
  cat("\nMenjalankan metode:", m, "\n")
  
  # Hierarchical clustering
  hc <- hclust(
    dist_lcss,
    method = m
  )
  
  # Evaluasi setiap jumlah cluster
  sc_values <- sapply(k_range, function(k) {
    
    cluster_k <- cutree(
      hc,
      k = k
    )
    
    sil <- silhouette(
      cluster_k,
      dist_lcss
    )
    
    mean(sil[, "sil_width"])
  })
  
  # Hasil detail setiap k
  detail <- data.frame(
    Metode = m,
    Jumlah_Cluster = k_range,
    SC = as.numeric(sc_values)
  )
  
  hasil_detail <- rbind(
    hasil_detail,
    detail
  )
  
  # Hasil optimal setiap metode
  idx_opt <- which.max(sc_values)
  
  hasil_optimal <- rbind(
    hasil_optimal,
    data.frame(
      Metode = m,
      K_Optimal = k_range[idx_opt],
      SC_Maksimum = sc_values[idx_opt]
    )
  )
}


########################################################
# 7. HASIL OPTIMAL SETIAP METODE
########################################################

hasil_optimal <- hasil_optimal[
  order(-hasil_optimal$SC_Maksimum),
]

rownames(hasil_optimal) <- NULL

cat("\n============================================\n")
cat("HASIL OPTIMAL SETIAP METODE LCSS\n")
cat("============================================\n")

print(
  hasil_optimal,
  row.names = FALSE,
  digits = 5
)


########################################################
# 8. MENENTUKAN METODE DAN JUMLAH CLUSTER TERBAIK
########################################################

idx_global <- which.max(hasil_detail$SC)

metode_terbaik <- hasil_detail$Metode[idx_global]
k_terbaik <- hasil_detail$Jumlah_Cluster[idx_global]
SC_terbaik <- hasil_detail$SC[idx_global]

cat("\n============================================\n")
cat("METODE DAN JUMLAH CLUSTER TERBAIK\n")
cat("============================================\n")

cat("Metode terbaik :", metode_terbaik, "\n")
cat("Jumlah cluster :", k_terbaik, "\n")
cat("SC maksimum    :", round(SC_terbaik, 5), "\n")


########################################################
# 9. TABEL LENGKAP NILAI SC
########################################################

cat("\n============================================\n")
cat("TABEL LENGKAP NILAI SC UNTUK SETIAP k\n")
cat("============================================\n")

print(
  hasil_detail,
  row.names = FALSE,
  digits = 5
)

########################################################
# 10. VISUALISASI PERBANDINGAN SC
########################################################

SC_matrix <- sapply(methods, function(m) {
  
  hasil_detail$SC[
    hasil_detail$Metode == m
  ]
})

# Memeriksa dimensi
print(dim(SC_matrix))
# Seharusnya 19 x 8

matplot(
  x = k_range,
  y = SC_matrix,
  type = "b",
  pch = 1:8,
  lty = 1:8,
  xaxt = "n",
  xlab = "Jumlah Cluster",
  ylab = "Average Silhouette Coefficient",
  main = "Comparison of Hierarchical Clustering Methods (LCSS)",
  col = 1:8
)

axis(
  1,
  at = k_range
)

legend(
  "bottomleft",
  legend = methods,
  col = 1:8,
  pch = 1:8,
  lty = 1:8,
  cex = 0.8,
  ncol = 2
)

########################################################
# 11. MEMBENTUK 7 CLUSTER TERBAIK LCSS
########################################################

# Menggunakan metode dan jumlah cluster optimal
hc_lcss <- hclust(
  dist_lcss,
  method = metode_terbaik
)

# Menentukan jumlah cluster
k_lcss <- 7

cluster_lcss <- cutree(
  hc_lcss,
  k = k_lcss
)

# Tabel keanggotaan cluster
hasil_cluster <- data.frame(
  Kabupaten_Kota = nama,
  Cluster = factor(cluster_lcss)
)

cat("\n============================================\n")
cat("KEANGGOTAAN CLUSTER LCSS\n")
cat("============================================\n")

print(hasil_cluster)

# Jumlah kabupaten/kota pada setiap cluster
cat("\nJumlah anggota setiap cluster:\n")
print(table(hasil_cluster$Cluster))

########################################################
# 12. MENGHITUNG RATA-RATA TIME SERIES
########################################################

# Rata-rata setiap kabupaten/kota selama 300 periode
rata_rata_ts <- rowMeans(
  scaled.dat,
  na.rm = TRUE
)

data_uji <- data.frame(
  Kabupaten_Kota = nama,
  Cluster = factor(cluster_lcss),
  Rata_Rata_TS = rata_rata_ts
)

# Melihat ringkasan setiap cluster
aggregate(
  Rata_Rata_TS ~ Cluster,
  data = data_uji,
  FUN = function(x) {
    c(
      Jumlah = length(x),
      Median = median(x),
      Minimum = min(x),
      Maksimum = max(x)
    )
  }
)

########################################################
# 13. UJI KRUSKAL-WALLIS
########################################################

uji_kw <- kruskal.test(
  Rata_Rata_TS ~ Cluster,
  data = data_uji
)

cat("\n============================================\n")
cat("HASIL UJI KRUSKAL-WALLIS\n")
cat("============================================\n")

print(uji_kw)

# Keputusan pengujian
alpha <- 0.05

if (uji_kw$p.value < alpha) {
  cat(
    "\nKeputusan: Tolak H0.\n",
    "Terdapat bukti perbedaan distribusi rata-rata time series\n",
    "pada setidaknya dua kelompok cluster.\n"
  )
} else {
  cat(
    "\nKeputusan: Gagal menolak H0.\n",
    "Belum terdapat bukti yang cukup bahwa distribusi rata-rata\n",
    "time series berbeda antarkelompok cluster.\n"
  )
}

########################################################
# 14. UJI LANJUT DUNN
########################################################

# Instalasi hanya jika paket belum tersedia
if (!requireNamespace("FSA", quietly = TRUE)) {
  install.packages("FSA")
}

library(FSA)

hasil_dunn <- FSA::dunnTest(
  Rata_Rata_TS ~ Cluster,
  data = data_uji,
  method = "holm"
)

cat("\n============================================\n")
cat("HASIL UJI LANJUT DUNN - KOREKSI HOLM\n")
cat("============================================\n")

print(hasil_dunn$res)

########################################################
# 15. VISUALISASI HASIL POST HOC DUNN
########################################################

library(ggplot2)

# Mengambil hasil uji Dunn
dunn <- hasil_dunn$res

# Memisahkan pasangan klaster
pasangan <- strsplit(
  as.character(dunn$Comparison),
  " - "
)

dunn$Cluster1 <- sapply(pasangan, `[`, 1)
dunn$Cluster2 <- sapply(pasangan, `[`, 2)

# Menentukan signifikansi berdasarkan P.adj
dunn$Signifikansi <- ifelse(
  dunn$P.adj < 0.05, "*", "ns"
)

# Label nilai p yang disesuaikan
dunn$Label <- ifelse(
  dunn$P.adj < 0.001,
  paste0("***\n", formatC(dunn$P.adj,
                          format = "e", digits = 2)),
  paste0(
    dunn$Signifikansi, "\n",
    sprintf("%.3f", dunn$P.adj)
  )
)

# Membentuk matriks simetris untuk heatmap
k <- 7

mat_p <- matrix(
  NA_real_,
  nrow = k,
  ncol = k,
  dimnames = list(1:k, 1:k)
)

for (i in seq_len(nrow(dunn))) {
  a <- as.integer(dunn$Cluster1[i])
  b <- as.integer(dunn$Cluster2[i])
  
  mat_p[a, b] <- dunn$P.adj[i]
  mat_p[b, a] <- dunn$P.adj[i]
}

diag(mat_p) <- NA_real_

# Mengubah matriks menjadi format panjang
heatmap_data <- as.data.frame(
  as.table(mat_p)
)

names(heatmap_data) <- c(
  "Cluster1", "Cluster2", "P_adj"
)

heatmap_data$Cluster1 <- factor(
  heatmap_data$Cluster1,
  levels = as.character(1:k)
)

heatmap_data$Cluster2 <- factor(
  heatmap_data$Cluster2,
  levels = rev(as.character(1:k))
)

# Menambahkan label signifikansi
heatmap_data$Label <- ifelse(
  is.na(heatmap_data$P_adj),
  "",
  ifelse(
    heatmap_data$P_adj < 0.001,
    paste0(
      "***\n",
      formatC(heatmap_data$P_adj,
              format = "e", digits = 1)
    ),
    paste0(
      ifelse(heatmap_data$P_adj < 0.05,
             "*", "ns"),
      "\n",
      sprintf("%.3f", heatmap_data$P_adj)
    )
  )
)

# Visualisasi
ggplot(
  heatmap_data,
  aes(x = Cluster1, y = Cluster2, fill = P_adj)
) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(
    aes(label = Label),
    size = 3
  ) +
  scale_fill_gradient(
    low = "tomato",
    high = "white",
    na.value = "grey90",
    trans = "reverse",
    name = "Adjusted p-value",
    limits = c(0, 1)
  ) +
  labs(
    title = "Pairwise Dunn Test Across Seven LCSS Clusters",
    subtitle = "Holm-adjusted p-values",
    x = "Cluster",
    y = "Cluster",
    caption = "* p-adj < 0.05; ns = not significant"
  ) +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    axis.text = element_text(
      color = "black"
    ),
    panel.grid = element_blank()
  )

#######################Profilisasi dan Ambil Obyek Prototype#########################
library(dplyr)
library(tidyr)
library(ggplot2)

# Jumlah cluster optimal
k_lcss <- 7

# Menggunakan hasil clustering LCSS sebelumnya
# cluster_lcss harus sudah terbentuk dari hasil cutree()

# Jika belum terbentuk, gunakan:
hc_lcss <- hclust(
  dist_lcss,
  method = metode_terbaik
)

cluster_lcss <- cutree(
  hc_lcss,
  k = k_lcss
)

############################################################
# 15A. TABEL KEANGGOTAAN CLUSTER
############################################################

hasil_cluster <- data.frame(
  Kabupaten_Kota = nama,
  Cluster = factor(
    cluster_lcss,
    levels = 1:k_lcss,
    labels = paste0("Cluster_", 1:k_lcss)
  )
)

cat("\n============================================\n")
cat("KEANGGOTAAN TUJUH CLUSTER LCSS\n")
cat("============================================\n")

print(hasil_cluster)

cat("\nJumlah anggota setiap cluster:\n")
print(table(hasil_cluster$Cluster))


############################################################
# 15B. PROFILISASI BERDASARKAN DATA ASLI
############################################################

# Statistik setiap kabupaten/kota dari data asli
profil_data <- data.frame(
  Kabupaten_Kota = nama,
  Cluster = factor(
    cluster_lcss,
    levels = 1:k_lcss,
    labels = paste0("Cluster_", 1:k_lcss)
  ),
  Rata_rata = rowMeans(X, na.rm = TRUE),
  Median = apply(X, 1, median, na.rm = TRUE),
  SD = apply(X, 1, sd, na.rm = TRUE),
  Minimum = apply(X, 1, min, na.rm = TRUE),
  Maksimum = apply(X, 1, max, na.rm = TRUE)
)

# Ringkasan karakteristik setiap cluster
profil_cluster <- profil_data %>%
  group_by(Cluster) %>%
  summarise(
    Jumlah_Anggota = n(),
    Rata_rata = mean(Rata_rata, na.rm = TRUE),
    Median = median(Rata_rata, na.rm = TRUE),
    Rata_rata_SD = mean(SD, na.rm = TRUE),
    Minimum = min(Minimum, na.rm = TRUE),
    Maksimum = max(Maksimum, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n============================================\n")
cat("PROFILISASI TUJUH CLUSTER LCSS\n")
cat("============================================\n")

print(profil_cluster)


############################################################
# 15C. MENGHITUNG OBJEK PROTOTYPE DARI DATA ASLI
############################################################

# Prototype = rata-rata nilai asli setiap periode
# dari seluruh anggota cluster

prototype <- matrix(
  NA_real_,
  nrow = k_lcss,
  ncol = ncol(X)
)

rownames(prototype) <- paste0(
  "Cluster_", 1:k_lcss
)

colnames(prototype) <- colnames(X)

for (k in 1:k_lcss) {
  
  anggota <- which(cluster_lcss == k)
  
  prototype[k, ] <- colMeans(
    X[anggota, , drop = FALSE],
    na.rm = TRUE
  )
}

cat("\n============================================\n")
cat("DIMENSI MATRIKS PROTOTYPE\n")
cat("============================================\n")

print(dim(prototype))

# ============================================================
# 16. VISUALISASI TIME SERIES ASLI DAN PROTOTYPE
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# ------------------------------------------------------------
# A. Menyiapkan data time series ASLI
# ------------------------------------------------------------

data_plot <- as.data.frame(X)
data_plot$Kabupaten_Kota <- nama
data_plot$Cluster <- factor(
  cluster_lcss,
  levels = 1:7,
  labels = paste0("Cluster_", 1:7)
)

data_long <- data_plot %>%
  pivot_longer(
    cols = all_of(colnames(X)),
    names_to = "Periode",
    values_to = "Nilai"
  )

data_long$Waktu <- rep(seq_len(ncol(X)), times = nrow(X))


# ------------------------------------------------------------
# B. Menyiapkan data PROTOTYPE setiap klaster
#    Prototype dihitung dari DATA ASLI (X), bukan scaled.dat
# ------------------------------------------------------------

prototype_df <- as.data.frame(prototype)
prototype_df$Cluster <- factor(
  rownames(prototype),
  levels = paste0("Cluster_", 1:7)
)

prototype_long <- prototype_df %>%
  pivot_longer(
    cols = -Cluster,
    names_to = "Periode",
    values_to = "Prototype"
  )

prototype_long$Waktu <- rep(
  seq_len(ncol(X)),
  times = nrow(prototype)
)


# ------------------------------------------------------------
# C. Visualisasi
#    Garis berwarna = deret waktu asli tiap anggota
#    Garis merah    = prototype rata-rata klaster
# ------------------------------------------------------------

ggplot() +
  
  # Deret waktu asli masing-masing anggota klaster
  geom_line(
    data = data_long,
    aes(
      x = Waktu,
      y = Nilai,
      group = Kabupaten_Kota,
      color = Kabupaten_Kota
    ),
    linewidth = 0.5,
    alpha = 0.8
  ) +
  
  # Prototype klaster: garis merah tebal
  geom_line(
    data = prototype_long,
    aes(
      x = Waktu,
      y = Prototype,
      group = Cluster
    ),
    color = "red",
    linewidth = 1.2
  ) +
  
  # Satu panel untuk setiap klaster
  facet_wrap(
    ~ Cluster,
    ncol = 2,
    scales = "free_y"
  ) +
  
 labs(
  title = "Original Time Series and Prototypes across Seven LCSS Clusters",
  subtitle = paste(
    "Colored lines represent the original time series of each member;",
    "the red line represents the cluster mean prototype."
  ),
  x = "Period",
  y = "Original Value",
  color = "Regency/City"
) +
  
  theme_minimal(base_size = 12) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(size = 10),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.title = element_text(face = "bold"),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )


###Nah idenya selanjutnya adalah melakukan pemodelan pada obyek prototype###

#FOURIER#
library(ggplot2)
library(dplyr)

Fourier_Rolling_MultiStep <- function(
    data,
    window_size = 264,
    k_min = 1,
    k_max = 3,
    horizon = 12,
    step = 12
) {
  
  Y <- as.numeric(data)
  n <- length(Y)
  
  if (any(!is.finite(Y))) {
    stop("Data mengandung NA, NaN, atau Inf.")
  }
  
  if (window_size >= n) {
    stop("window_size harus lebih kecil daripada panjang data.")
  }
  
  if (horizon < 1 || step < 1) {
    stop("horizon dan step harus positif.")
  }
  
  if (2 * k_max + 1 >= window_size) {
    stop("k_max terlalu besar untuk ukuran window.")
  }
  
  # Basis Fourier
  basis_fourier <- function(t, k, periode) {
    
    Z <- matrix(
      NA_real_,
      nrow = length(t),
      ncol = 2 * k
    )
    
    for (j in seq_len(k)) {
      Z[, 2 * j - 1] <- cos(2 * pi * j * t / periode)
      Z[, 2 * j]     <- sin(2 * pi * j * t / periode)
    }
    
    Z
  }
  
  hasil_prediksi <- list()
  hasil_iterasi <- list()
  
  iterasi <- 1
  
  origin_awal <- window_size
  origin_akhir <- n - horizon
  
  if (origin_awal > origin_akhir) {
    stop("Data tidak cukup untuk window dan horizon yang dipilih.")
  }
  
  # Rolling window
  for (origin in seq(
    from = origin_awal,
    to = origin_akhir,
    by = step
  )) {
    
    # Data training
    indeks_train <- (origin - window_size + 1):origin
    Y_train <- Y[indeks_train]
    
    t_train <- 0:(window_size - 1)
    
    # Pemilihan jumlah osilasi berdasarkan GCV
    hasil_k <- data.frame(
      k = integer(),
      GCV = numeric()
    )
    
    model_k <- list()
    
    for (k in k_min:k_max) {
      
      Z <- basis_fourier(
        t = t_train,
        k = k,
        periode = window_size
      )
      
      X_train <- cbind(
        Intercept = 1,
        Z
      )
      
      fit <- lm.fit(
        x = X_train,
        y = Y_train
      )
      
      pred_train_k <- as.vector(
        X_train %*% fit$coefficients
      )
      
      error_train_k <- Y_train - pred_train_k
      
      MSE_k <- mean(error_train_k^2)
      
      df_effective <- 2 * k + 1
      
      GCV_k <- MSE_k /
        (1 - df_effective / window_size)^2
      
      hasil_k <- rbind(
        hasil_k,
        data.frame(
          k = k,
          GCV = GCV_k
        )
      )
      
      model_k[[as.character(k)]] <- fit
    }
    
    # Jumlah osilasi optimal
    k_opt <- hasil_k$k[which.min(hasil_k$GCV)]
    
    fit_opt <- model_k[[as.character(k_opt)]]
    
    # Prediksi training
    Z_train_opt <- basis_fourier(
      t = t_train,
      k = k_opt,
      periode = window_size
    )
    
    X_train_opt <- cbind(
      Intercept = 1,
      Z_train_opt
    )
    
    pred_train <- as.vector(
      X_train_opt %*% fit_opt$coefficients
    )
    
    error_train <- Y_train - pred_train
    
    MSE_train <- mean(error_train^2)
    RMSE_train <- sqrt(MSE_train)
    MAE_train <- mean(abs(error_train))
    
    MAPE_train <- if (any(Y_train == 0)) {
      NA_real_
    } else {
      mean(abs(error_train / Y_train)) * 100
    }
    
    R2_train <- if (
      sum((Y_train - mean(Y_train))^2) == 0
    ) {
      NA_real_
    } else {
      1 - sum(error_train^2) /
        sum((Y_train - mean(Y_train))^2)
    }
    
    # Prediksi 12 periode ke depan
    t_future <- window_size:
      (window_size + horizon - 1)
    
    Z_future <- basis_fourier(
      t = t_future,
      k = k_opt,
      periode = window_size
    )
    
    X_future <- cbind(
      Intercept = 1,
      Z_future
    )
    
    pred_future <- as.vector(
      X_future %*% fit_opt$coefficients
    )
    
    # Data testing
    indeks_test <- (origin + 1):(origin + horizon)
    Y_test <- Y[indeks_test]
    
    error_test <- Y_test - pred_future
    
    MSE_test <- mean(error_test^2)
    RMSE_test <- sqrt(MSE_test)
    MAE_test <- mean(abs(error_test))
    
    MAPE_test <- if (any(Y_test == 0)) {
      NA_real_
    } else {
      mean(abs(error_test / Y_test)) * 100
    }
    
    R2_test <- if (
      sum((Y_test - mean(Y_test))^2) == 0
    ) {
      NA_real_
    } else {
      1 - sum(error_test^2) /
        sum((Y_test - mean(Y_test))^2)
    }
    
    # Simpan hasil prediksi
    hasil_prediksi[[iterasi]] <- data.frame(
      Iterasi = iterasi,
      Origin = origin,
      Periode = indeks_test,
      Aktual = Y_test,
      Prediksi = pred_future,
      k_optimal = k_opt,
      GCV = min(hasil_k$GCV)
    )
    
    # Simpan evaluasi setiap iterasi
    hasil_iterasi[[iterasi]] <- data.frame(
      Iterasi = iterasi,
      
      Training_Awal = min(indeks_train),
      Training_Akhir = max(indeks_train),
      
      Testing_Awal = min(indeks_test),
      Testing_Akhir = max(indeks_test),
      
      k_optimal = k_opt,
      GCV = min(hasil_k$GCV),
      
      MSE_train = MSE_train,
      RMSE_train = RMSE_train,
      MAE_train = MAE_train,
      MAPE_train = MAPE_train,
      R2_train = R2_train,
      
      MSE_test = MSE_test,
      RMSE_test = RMSE_test,
      MAE_test = MAE_test,
      MAPE_test = MAPE_test,
      R2_test = R2_test
    )
    
    iterasi <- iterasi + 1
  }
  
  # Gabungkan hasil seluruh iterasi
  hasil_prediksi <- do.call(
    rbind,
    hasil_prediksi
  )
  
  hasil_evaluasi_iterasi <- do.call(
    rbind,
    hasil_iterasi
  )
  
  # Evaluasi keseluruhan testing
  error <- hasil_prediksi$Aktual -
    hasil_prediksi$Prediksi
  
  evaluasi <- data.frame(
    MSE = mean(error^2),
    RMSE = sqrt(mean(error^2)),
    MAE = mean(abs(error)),
    
    MAPE = if (
      any(hasil_prediksi$Aktual == 0)
    ) {
      NA_real_
    } else {
      mean(
        abs(
          error / hasil_prediksi$Aktual
        )
      ) * 100
    }
  )
  
  # Plot aktual dan prediksi
  p <- ggplot(
    hasil_prediksi,
    aes(x = Periode)
  ) +
    geom_line(
      aes(y = Aktual, color = "Aktual"),
      linewidth = 0.8
    ) +
    geom_line(
      aes(y = Prediksi, color = "Prediksi Fourier"),
      linewidth = 0.8,
      linetype = "dashed"
    ) +
    scale_color_manual(
      values = c(
        "Aktual" = "black",
        "Prediksi Fourier" = "red"
      )
    ) +
    labs(
      title = "Fourier Rolling Window: Forecast 12 Periode",
      x = "Periode",
      y = "Nilai",
      color = NULL
    ) +
    theme_minimal()
  
  print(p)
  
  cat("\nEvaluasi keseluruhan testing:\n")
  print(evaluasi)
  
  cat("\nEvaluasi setiap iterasi:\n")
  print(hasil_evaluasi_iterasi)
  
  cat("\nFrekuensi pemilihan jumlah osilasi:\n")
  print(table(hasil_evaluasi_iterasi$k_optimal))
  
  # Kembalikan seluruh hasil
  return(
    list(
      hasil_prediksi = hasil_prediksi,
      hasil_evaluasi_iterasi = hasil_evaluasi_iterasi,
      evaluasi = evaluasi,
      plot = p
    )
  )
}

hasil_fourier <- list()

for (i in 1:7) {
  
  nama_cluster <- paste0("Cluster_", i)
  
  cat("\n================================\n")
  cat("FOURIER:", nama_cluster, "\n")
  cat("================================\n")
  
  hasil_fourier[[nama_cluster]] <-
    Fourier_Rolling_MultiStep(
      data = prototype[nama_cluster, ],
      window_size = 264,
      k_min = 1,
      k_max = 5,
      horizon = 12,
      step = 12
    )
}

rekap_fourier <- do.call(
  rbind,
  lapply(names(hasil_fourier), function(nama_cluster) {
    
    data.frame(
      Cluster = nama_cluster,
      hasil_fourier[[nama_cluster]]$evaluasi
    )
    
  })
)

rownames(rekap_fourier) <- NULL

print(rekap_fourier)

rekap_detail <- do.call(
  rbind,
  lapply(names(hasil_fourier), function(nama_cluster) {
    
    df <- hasil_fourier[[nama_cluster]]$hasil_evaluasi_iterasi
    
    data.frame(
      Cluster = nama_cluster,
      Jumlah_Iterasi = nrow(df),
      
      Rata_rata_Osilasi = mean(df$k_optimal),
      
      Osilasi_Terbanyak = as.integer(
        names(which.max(table(df$k_optimal)))
      ),
      
      MSE_train = mean(df$MSE_train),
      RMSE_train = mean(df$RMSE_train),
      MAE_train = mean(df$MAE_train),
      MAPE_train = mean(df$MAPE_train, na.rm = TRUE),
      
      MSE_test = mean(df$MSE_test),
      RMSE_test = mean(df$RMSE_test),
      MAE_test = mean(df$MAE_test),
      MAPE_test = mean(df$MAPE_test, na.rm = TRUE)
    )
    
  })
)

rownames(rekap_detail) <- NULL

print(rekap_detail)


for (nama_cluster in names(hasil_fourier)) {
  
  cat("\n================================\n")
  cat(nama_cluster, "\n")
  cat("================================\n")
  
  print(
    hasil_fourier[[nama_cluster]]$hasil_evaluasi_iterasi[
      ,
      c(
        "Iterasi",
        "Training_Awal",
        "Training_Akhir",
        "Testing_Awal",
        "Testing_Akhir",
        "k_optimal",
        "GCV"
      )
    ]
  )
}

##############################################################################
#Gradient Boosting#
#Perlu identifikasi ACF dan PACF

#GBM-1	Lag-1
#GBM-2	Lag-1, Lag-2
#GBM-3	Lag-1, Lag-2, Lag-3
#GBM-4	Lag-1, Lag-2, Lag-3, Lag-6, Lag-12

# ==========================================
# GRADIENT BOOSTING ROLLING MULTI-STEP
# ==========================================

library(gbm)
library(ggplot2)

Rolling_MultiStep_GBM <- function(
    data,
    window_size = 264,
    horizon = 12,
    step = 12,
    n_trees_grid = c(50, 100, 200),
    interaction_depth_grid = c(1, 2, 3),
    shrinkage_grid = c(0.01, 0.05, 0.1),
    n_minobsinnode = 5,
    model_input = 1
) {
  
  Y <- as.numeric(data)
  n <- length(Y)
  
  if (any(!is.finite(Y))) {
    stop("Data mengandung NA, NaN, atau Inf.")
  }
  
  if (window_size >= n) {
    stop("window_size harus lebih kecil daripada panjang data.")
  }
  
  if (horizon < 1 || step < 1) {
    stop("horizon dan step harus positif.")
  }
  
  # ------------------------------------------
  # Menentukan konfigurasi input
  # ------------------------------------------
  
  daftar_lag <- list(
    "GBM-1" = c(1),
    "GBM-2" = c(1, 2),
    "GBM-3" = c(1, 2, 3),
    "GBM-4" = c(1, 2, 3, 6, 12)
  )
  
  if (model_input < 1 || model_input > 4) {
    stop("model_input harus bernilai 1, 2, 3, atau 4.")
  }
  
  lag_input <- daftar_lag[[model_input]]
  nama_model <- names(daftar_lag)[model_input]
  
  if (window_size <= max(lag_input) + 10) {
    stop("Ukuran window terlalu kecil untuk lag yang dipilih.")
  }
  
  # ------------------------------------------
  # Membentuk data supervised
  # ------------------------------------------
  
  buat_data_lag <- function(y, lag_input) {
    
    t <- (max(lag_input) + 1):length(y)
    
    X <- data.frame(
      lapply(lag_input, function(L) y[t - L])
    )
    
    names(X) <- paste0("Lag_", lag_input)
    
    X$Target <- y[t]
    
    X
  }
  
  # ------------------------------------------
  # Penyimpanan hasil
  # ------------------------------------------
  
  hasil_prediksi <- list()
  hasil_iterasi <- list()
  
  iterasi <- 1
  
  origin_awal <- window_size
  origin_akhir <- n - horizon
  
  if (origin_awal > origin_akhir) {
    stop("Data tidak cukup untuk window dan horizon.")
  }
  
  # ------------------------------------------
  # Rolling window
  # ------------------------------------------
  
  for (origin in seq(
    from = origin_awal,
    to = origin_akhir,
    by = step
  )) {
    
    cat(
      "\nModel:", nama_model,
      "| Iterasi:", iterasi,
      "| Origin:", origin,
      "\n"
    )
    
    # Data training
    indeks_train <- (origin - window_size + 1):origin
    Y_train <- Y[indeks_train]
    
    data_train <- buat_data_lag(
      Y_train,
      lag_input
    )
    
    # ----------------------------------------
    # Validasi temporal untuk tuning
    # ----------------------------------------
    
    n_supervised <- nrow(data_train)
    
    n_val <- max(
      12,
      floor(0.2 * n_supervised)
    )
    
    if (n_supervised - n_val < 20) {
      stop("Data training tidak cukup untuk validasi temporal.")
    }
    
    id_fit <- 1:(n_supervised - n_val)
    id_val <- (n_supervised - n_val + 1):n_supervised
    
    X_fit <- data_train[id_fit, , drop = FALSE]
    X_val <- data_train[id_val, , drop = FALSE]
    
    # Simpan hasil tuning
    hasil_tuning <- list()
    indeks_tuning <- 1
    
    # ----------------------------------------
    # Grid search parameter GBM
    # ----------------------------------------
    
    for (nt in n_trees_grid) {
      for (depth in interaction_depth_grid) {
        for (shrink in shrinkage_grid) {
          
          fit_tuning <- gbm(
            formula = Target ~ .,
            data = X_fit,
            distribution = "gaussian",
            n.trees = nt,
            interaction.depth = depth,
            shrinkage = shrink,
            n.minobsinnode = n_minobsinnode,
            bag.fraction = 0.8,
            train.fraction = 1,
            verbose = FALSE
          )
          
          pred_val <- predict(
            fit_tuning,
            newdata = X_val[, setdiff(names(X_val), "Target"), drop = FALSE],
            n.trees = nt
          )
          
          mse_val <- mean(
            (X_val$Target - pred_val)^2
          )
          
          hasil_tuning[[indeks_tuning]] <- data.frame(
            n_trees = nt,
            interaction_depth = depth,
            shrinkage = shrink,
            MSE_validasi = mse_val
          )
          
          indeks_tuning <- indeks_tuning + 1
        }
      }
    }
    
    tabel_tuning <- do.call(
      rbind,
      hasil_tuning
    )
    
    parameter_optimal <- tabel_tuning[
      which.min(tabel_tuning$MSE_validasi),
      ,
      drop = FALSE
    ]
    
    # ----------------------------------------
    # Fit ulang dengan seluruh data training
    # ----------------------------------------
    
    fit_final <- gbm(
      formula = Target ~ .,
      data = data_train,
      distribution = "gaussian",
      n.trees = parameter_optimal$n_trees,
      interaction.depth = parameter_optimal$interaction_depth,
      shrinkage = parameter_optimal$shrinkage,
      n.minobsinnode = n_minobsinnode,
      bag.fraction = 0.8,
      train.fraction = 1,
      verbose = FALSE
    )
    
    # Prediksi fitted training
    pred_train <- predict(
      fit_final,
      newdata = data_train[, setdiff(names(data_train), "Target"), drop = FALSE],
      n.trees = parameter_optimal$n_trees
    )
    
    error_train <- data_train$Target - pred_train
    
    MSE_train <- mean(error_train^2)
    RMSE_train <- sqrt(MSE_train)
    MAE_train <- mean(abs(error_train))
    
    MAPE_train <- if (any(data_train$Target == 0)) {
      NA_real_
    } else {
      mean(abs(error_train / data_train$Target)) * 100
    }
    
    # ----------------------------------------
    # Recursive forecasting 12 periode
    # ----------------------------------------
    
    riwayat <- Y_train
    pred_future <- numeric(horizon)
    
    for (h in 1:horizon) {
      
      x_future <- as.data.frame(
        as.list(
          setNames(
            sapply(lag_input, function(L) {
              riwayat[length(riwayat) - L + 1]
            }),
            paste0("Lag_", lag_input)
          )
        )
      )
      
      pred_future[h] <- predict(
        fit_final,
        newdata = x_future,
        n.trees = parameter_optimal$n_trees
      )
      
      # Tambahkan prediksi ke riwayat untuk langkah berikutnya
      riwayat <- c(
        riwayat,
        pred_future[h]
      )
    }
    
    # ----------------------------------------
    # Evaluasi testing
    # ----------------------------------------
    
    indeks_test <- (origin + 1):(origin + horizon)
    Y_test <- Y[indeks_test]
    
    error_test <- Y_test - pred_future
    
    MSE_test <- mean(error_test^2)
    RMSE_test <- sqrt(MSE_test)
    MAE_test <- mean(abs(error_test))
    
    MAPE_test <- if (any(Y_test == 0)) {
      NA_real_
    } else {
      mean(abs(error_test / Y_test)) * 100
    }
    
    # ----------------------------------------
    # Simpan hasil prediksi
    # ----------------------------------------
    
    hasil_prediksi[[iterasi]] <- data.frame(
      Model = nama_model,
      Iterasi = iterasi,
      Origin = origin,
      Periode = indeks_test,
      Aktual = Y_test,
      Prediksi = pred_future
    )
    
    # ----------------------------------------
    # Simpan evaluasi setiap iterasi
    # ----------------------------------------
    
    hasil_iterasi[[iterasi]] <- data.frame(
      Model = nama_model,
      Iterasi = iterasi,
      
      Training_Awal = min(indeks_train),
      Training_Akhir = max(indeks_train),
      
      Testing_Awal = min(indeks_test),
      Testing_Akhir = max(indeks_test),
      
      n_trees = parameter_optimal$n_trees,
      interaction_depth = parameter_optimal$interaction_depth,
      shrinkage = parameter_optimal$shrinkage,
      
      MSE_validasi = parameter_optimal$MSE_validasi,
      
      MSE_train = MSE_train,
      RMSE_train = RMSE_train,
      MAE_train = MAE_train,
      MAPE_train = MAPE_train,
      
      MSE_test = MSE_test,
      RMSE_test = RMSE_test,
      MAE_test = MAE_test,
      MAPE_test = MAPE_test
    )
    
    iterasi <- iterasi + 1
  }
  
  # ------------------------------------------
  # Gabungkan hasil seluruh iterasi
  # ------------------------------------------
  
  hasil_prediksi <- do.call(
    rbind,
    hasil_prediksi
  )
  
  hasil_evaluasi_iterasi <- do.call(
    rbind,
    hasil_iterasi
  )
  
  # Evaluasi keseluruhan testing
  error <- hasil_prediksi$Aktual -
    hasil_prediksi$Prediksi
  
  evaluasi <- data.frame(
    MSE = mean(error^2),
    RMSE = sqrt(mean(error^2)),
    MAE = mean(abs(error)),
    
    MAPE = if (any(hasil_prediksi$Aktual == 0)) {
      NA_real_
    } else {
      mean(
        abs(error / hasil_prediksi$Aktual)
      ) * 100
    }
  )
  
  # ------------------------------------------
  # Plot aktual vs prediksi
  # ------------------------------------------
  
  p <- ggplot(
    hasil_prediksi,
    aes(x = Periode)
  ) +
    geom_line(
      aes(y = Aktual, color = "Aktual"),
      linewidth = 0.8
    ) +
    geom_line(
      aes(y = Prediksi, color = "Prediksi GBM"),
      linewidth = 0.8,
      linetype = "dashed"
    ) +
    scale_color_manual(
      values = c(
        "Aktual" = "black",
        "Prediksi GBM" = "red"
      )
    ) +
    labs(
      title = paste(
        nama_model,
        "- Rolling Multi-Step Forecast"
      ),
      x = "Periode",
      y = "Nilai",
      color = NULL
    ) +
    theme_minimal()
  
  print(p)
  
  cat("\nEvaluasi keseluruhan testing:\n")
  print(evaluasi)
  
  cat("\nEvaluasi setiap iterasi:\n")
  print(hasil_evaluasi_iterasi)
  
  return(
    list(
      model = nama_model,
      lag_input = lag_input,
      hasil_prediksi = hasil_prediksi,
      hasil_evaluasi_iterasi = hasil_evaluasi_iterasi,
      evaluasi = evaluasi,
      plot = p
    )
  )
}

# ==========================================
# MENJALANKAN GBM UNTUK 7 CLUSTER
# ==========================================

hasil_gbm <- list()

for (i in 1:7) {
  
  nama_cluster <- paste0("Cluster_", i)
  
  hasil_gbm[[nama_cluster]] <- list()
  
  for (m in 1:4) {
    
    nama_model <- paste0("GBM-", m)
    
    cat("\n================================\n")
    cat(nama_cluster, "-", nama_model, "\n")
    cat("================================\n")
    
    hasil_gbm[[nama_cluster]][[nama_model]] <-
      Rolling_MultiStep_GBM(
        data = prototype[nama_cluster, ],
        window_size = 264,
        horizon = 12,
        step = 12,
        model_input = m
      )
  }
}


# ==========================================
# REKAPITULASI HASIL GBM
# ==========================================

rekap_gbm <- do.call(
  rbind,
  lapply(names(hasil_gbm), function(nama_cluster) {
    
    do.call(
      rbind,
      lapply(names(hasil_gbm[[nama_cluster]]), function(nama_model) {
        
        hasil <- hasil_gbm[[nama_cluster]][[nama_model]]
        
        data.frame(
          Cluster = nama_cluster,
          Model = nama_model,
          hasil$evaluasi
        )
        
      })
    )
    
  })
)

rownames(rekap_gbm) <- NULL

print(rekap_gbm)

##############################################################################
#Random Forest

#RF	Lag-1
#RF	Lag-1, Lag-2
#RF	Lag-1, Lag-2, Lag-3
#RF	Lag-1, Lag-2, Lag-3, Lag-6, Lag-12

library(randomForest)

Rolling_MultiStep_RF <- function(
    data,
    window_size = 264,
    horizon = 12,
    step = 12,
    ntree_grid = c(300, 500, 800),
    mtry_grid = NULL,
    model_input = 1,
    seed = 123
) {
  
  Y <- as.numeric(data)
  n <- length(Y)
  
  if (any(!is.finite(Y))) {
    stop("Data mengandung NA, NaN, atau Inf.")
  }
  
  if (n < window_size + horizon) {
    stop("Panjang data tidak cukup untuk window dan horizon.")
  }
  
  if (!requireNamespace("randomForest", quietly = TRUE)) {
    stop("Install package randomForest terlebih dahulu.")
  }
  
  daftar_lag <- list(
    "RF-1" = c(1),
    "RF-2" = c(1, 2),
    "RF-3" = c(1, 2, 3),
    "RF-4" = c(1, 2, 3, 6, 12)
  )
  
  if (!model_input %in% 1:4) {
    stop("model_input harus bernilai 1, 2, 3, atau 4.")
  }
  
  nama_model <- names(daftar_lag)[model_input]
  lag_input <- daftar_lag[[model_input]]
  
  buat_data_lag <- function(y, lag_input) {
    
    max_lag <- max(lag_input)
    
    t <- seq.int(max_lag + 1, length(y))
    
    X <- as.data.frame(
      lapply(lag_input, function(L) y[t - L])
    )
    
    names(X) <- paste0("Lag_", lag_input)
    X$Target <- y[t]
    
    X
  }
  
  hitung_metrik <- function(aktual, prediksi) {
    
    mse <- mean((aktual - prediksi)^2)
    
    mape <- if (all(aktual != 0)) {
      mean(abs((aktual - prediksi) / aktual)) * 100
    } else {
      NA_real_
    }
    
    data.frame(
      MSE = mse,
      RMSE = sqrt(mse),
      MAE = mean(abs(aktual - prediksi)),
      MAPE = mape
    )
  }
  
  hasil_prediksi <- data.frame()
  hasil_evaluasi_iterasi <- data.frame()
  daftar_tuning <- list()
  daftar_model <- list()
  
  origins <- seq(
    from = window_size,
    to = n - horizon,
    by = step
  )
  
  for (iterasi in seq_along(origins)) {
    
    origin <- origins[iterasi]
    
    indeks_train <- seq.int(
      origin - window_size + 1,
      origin
    )
    
    indeks_test <- seq.int(
      origin + 1,
      origin + horizon
    )
    
    Y_train <- Y[indeks_train]
    Y_test <- Y[indeks_test]
    
    data_train <- buat_data_lag(Y_train, lag_input)
    
    n_supervised <- nrow(data_train)
    
    # Validasi temporal untuk pemilihan parameter
    n_val <- max(12, floor(0.20 * n_supervised))
    
    if (n_supervised - n_val < 10) {
      stop("Data training untuk tuning terlalu sedikit.")
    }
    
    id_fit <- seq_len(n_supervised - n_val)
    
    id_val <- seq.int(
      n_supervised - n_val + 1,
      n_supervised
    )
    
    X_fit <- data_train[id_fit, , drop = FALSE]
    X_val <- data_train[id_val, , drop = FALSE]
    
    p <- length(lag_input)
    
    if (is.null(mtry_grid)) {
      mtry_candidates <- seq_len(p)
    } else {
      mtry_candidates <- sort(unique(
        mtry_grid[mtry_grid >= 1 & mtry_grid <= p]
      ))
    }
    
    if (length(mtry_candidates) == 0) {
      stop("Tidak ada kandidat mtry yang valid.")
    }
    
    tuning <- expand.grid(
      ntree = ntree_grid,
      mtry = mtry_candidates
    )
    
    tuning$MSE_validasi <- NA_real_
    
    for (j in seq_len(nrow(tuning))) {
      
      set.seed(seed + iterasi * 1000 + j)
      
      model_val <- randomForest::randomForest(
        Target ~ .,
        data = X_fit,
        ntree = tuning$ntree[j],
        mtry = tuning$mtry[j],
        importance = FALSE
      )
      
      pred_val <- predict(
        model_val,
        newdata = X_val[, names(X_val) != "Target",
                        drop = FALSE]
      )
      
      tuning$MSE_validasi[j] <- mean(
        (X_val$Target - pred_val)^2
      )
    }
    
    tuning <- tuning[
      order(tuning$MSE_validasi),
      ,
      drop = FALSE
    ]
    
    best_ntree <- tuning$ntree[1]
    best_mtry <- tuning$mtry[1]
    
    daftar_tuning[[iterasi]] <- data.frame(
      Model = nama_model,
      Iterasi = iterasi,
      Origin = origin,
      tuning
    )
    
    # Model final menggunakan seluruh data training
    set.seed(seed + iterasi)
    
    model_final <- randomForest::randomForest(
      Target ~ .,
      data = data_train,
      ntree = best_ntree,
      mtry = best_mtry,
      importance = TRUE
    )
    
    daftar_model[[iterasi]] <- model_final
    
    # =========================================
    # EVALUASI TRAINING
    # =========================================
    
    pred_train <- predict(
      model_final,
      newdata = data_train[, names(data_train) != "Target",
                           drop = FALSE]
    )
    
    metrik_train <- hitung_metrik(
      aktual = data_train$Target,
      prediksi = as.numeric(pred_train)
    )
    
    # =========================================
    # FORECASTING TESTING SECARA REKURSIF
    # =========================================
    
    riwayat <- Y_train
    pred_future <- numeric(horizon)
    
    for (h in seq_len(horizon)) {
      
      x_future <- as.data.frame(
        as.list(
          setNames(
            sapply(
              lag_input,
              function(L) {
                riwayat[length(riwayat) - L + 1]
              }
            ),
            paste0("Lag_", lag_input)
          )
        )
      )
      
      pred_future[h] <- as.numeric(
        predict(model_final, newdata = x_future)
      )
      
      riwayat <- c(riwayat, pred_future[h])
    }
    
    # =========================================
    # EVALUASI TESTING
    # =========================================
    
    metrik_test <- hitung_metrik(
      aktual = Y_test,
      prediksi = pred_future
    )
    
    # Simpan hasil prediksi testing
    hasil_prediksi <- rbind(
      hasil_prediksi,
      data.frame(
        Model = nama_model,
        Iterasi = iterasi,
        Origin = origin,
        Waktu = indeks_test,
        Aktual = Y_test,
        Prediksi = pred_future
      )
    )
    
    # Simpan evaluasi training dan testing
    hasil_evaluasi_iterasi <- rbind(
      hasil_evaluasi_iterasi,
      data.frame(
        Model = nama_model,
        Iterasi = iterasi,
        Training_Awal = min(indeks_train),
        Training_Akhir = max(indeks_train),
        Testing_Awal = min(indeks_test),
        Testing_Akhir = max(indeks_test),
        ntree_optimal = best_ntree,
        mtry_optimal = best_mtry,
        
        MSE_train = metrik_train$MSE,
        RMSE_train = metrik_train$RMSE,
        MAE_train = metrik_train$MAE,
        MAPE_train = metrik_train$MAPE,
        
        MSE_test = metrik_test$MSE,
        RMSE_test = metrik_test$RMSE,
        MAE_test = metrik_test$MAE,
        MAPE_test = metrik_test$MAPE
      )
    )
  }
  
  # =========================================
  # EVALUASI KESELURUHAN DATA TESTING
  # =========================================
  
  metrik_test_total <- hitung_metrik(
    aktual = hasil_prediksi$Aktual,
    prediksi = hasil_prediksi$Prediksi
  )
  
  evaluasi <- data.frame(
    Model = nama_model,
    MSE = metrik_test_total$MSE,
    RMSE = metrik_test_total$RMSE,
    MAE = metrik_test_total$MAE,
    MAPE = metrik_test_total$MAPE
  )
  
  # =========================================
  # PLOT AKTUAL VS PREDIKSI
  # =========================================
  
  plot_rf <- ggplot2::ggplot(
    hasil_prediksi,
    ggplot2::aes(x = Waktu)
  ) +
    ggplot2::geom_line(
      ggplot2::aes(y = Aktual, linetype = "Aktual")
    ) +
    ggplot2::geom_line(
      ggplot2::aes(y = Prediksi, linetype = "Prediksi")
    ) +
    ggplot2::labs(
      title = paste("Rolling Forecasting", nama_model),
      x = "Indeks waktu",
      y = "Nilai",
      linetype = "Keterangan"
    ) +
    ggplot2::theme_minimal()
  
  return(
    list(
      model = nama_model,
      lag_input = lag_input,
      hasil_prediksi = hasil_prediksi,
      hasil_evaluasi_iterasi = hasil_evaluasi_iterasi,
      evaluasi = evaluasi,
      parameter_tuning = daftar_tuning,
      model_final = daftar_model,
      plot = plot_rf
    )
  )
}

hasil_rf <- list()

for (i in 1:7) {
  
  nama_cluster <- paste0("Cluster_", i)
  
  cat("\n================================\n")
  cat("RANDOM FOREST:", nama_cluster, "\n")
  cat("================================\n")
  
  hasil_rf[[nama_cluster]] <- list()
  
  for (m in 1:4) {
    
    nama_model <- paste0("RF-", m)
    
    cat("Model:", nama_model, "\n")
    
    hasil_rf[[nama_cluster]][[nama_model]] <-
      Rolling_MultiStep_RF(
        data = prototype[nama_cluster, ],
        window_size = 264,
        horizon = 12,
        step = 12,
        model_input = m
      )
  }
}

rekap_detail_rf <- do.call(
  rbind,
  lapply(names(hasil_rf), function(nama_cluster) {
    
    do.call(
      rbind,
      lapply(names(hasil_rf[[nama_cluster]]), function(nama_model) {
        
        df <- hasil_rf[[nama_cluster]][[nama_model]]$hasil_evaluasi_iterasi
        
        data.frame(
          Cluster = nama_cluster,
          Model = nama_model,
          Jumlah_Iterasi = nrow(df),
          
          MSE_train = mean(df$MSE_train),
          RMSE_train = mean(df$RMSE_train),
          MAE_train = mean(df$MAE_train),
          MAPE_train = mean(df$MAPE_train, na.rm = TRUE),
          
          MSE_test = mean(df$MSE_test),
          RMSE_test = mean(df$RMSE_test),
          MAE_test = mean(df$MAE_test),
          MAPE_test = mean(df$MAPE_test, na.rm = TRUE)
        )
      })
    )
  })
)

rownames(rekap_detail_rf) <- NULL

print(rekap_detail_rf)

detail_iterasi_rf <- do.call(
  rbind,
  lapply(names(hasil_rf), function(nama_cluster) {
    
    do.call(
      rbind,
      lapply(names(hasil_rf[[nama_cluster]]), function(nama_model) {
        
        df <- hasil_rf[[nama_cluster]][[nama_model]]$hasil_evaluasi_iterasi
        
        data.frame(
          Cluster = nama_cluster,
          df
        )
      })
    )
  })
)

rownames(detail_iterasi_rf) <- NULL

print(detail_iterasi_rf)

hasil_rf[["Cluster_2"]][["RF-1"]]$hasil_evaluasi_iterasi[
  ,
  c(
    "Iterasi",
    "Training_Awal",
    "Training_Akhir",
    "Testing_Awal",
    "Testing_Akhir",
    "ntree_optimal",
    "mtry_optimal"
  )
]

################################################################################
library(catboost)

packageVersion("catboost")

##############################################################################
# CATBOOST REGRESSION
##############################################################################

# CB-1  Lag-1
# CB-2  Lag-1, Lag-2
# CB-3  Lag-1, Lag-2, Lag-3
# CB-4  Lag-1, Lag-2, Lag-3, Lag-6, Lag-12


# ==========================================
# CATBOOST ROLLING MULTI-STEP
# ==========================================

library(catboost)
library(ggplot2)


Rolling_MultiStep_CatBoost <- function(
    data,
    window_size = 264,
    horizon = 12,
    step = 12,
    iterations_grid = c(300, 500),
    depth_grid = c(4, 6),
    learning_rate_grid = c(0.03, 0.05),
    model_input = 1,
    seed = 123,
    thread_count = 2
) {
  
  Y <- as.numeric(data)
  n <- length(Y)
  
  if (any(!is.finite(Y))) {
    stop("Data mengandung NA, NaN, atau Inf.")
  }
  
  if (window_size >= n) {
    stop("window_size harus lebih kecil daripada panjang data.")
  }
  
  if (horizon < 1 || step < 1) {
    stop("horizon dan step harus positif.")
  }
  
  
  # ------------------------------------------
  # Menentukan konfigurasi input
  # ------------------------------------------
  
  daftar_lag <- list(
    "CB-1" = c(1),
    "CB-2" = c(1, 2),
    "CB-3" = c(1, 2, 3),
    "CB-4" = c(1, 2, 3, 6, 12)
  )
  
  if (model_input < 1 || model_input > 4) {
    stop("model_input harus bernilai 1, 2, 3, atau 4.")
  }
  
  lag_input <- daftar_lag[[model_input]]
  nama_model <- names(daftar_lag)[model_input]
  
  if (window_size <= max(lag_input) + 10) {
    stop("Ukuran window terlalu kecil untuk lag yang dipilih.")
  }
  
  
  # ------------------------------------------
  # Membentuk data supervised
  # ------------------------------------------
  
  buat_data_lag <- function(y, lag_input) {
    
    t <- (max(lag_input) + 1):length(y)
    
    X <- data.frame(
      lapply(lag_input, function(L) y[t - L])
    )
    
    names(X) <- paste0("Lag_", lag_input)
    
    X$Target <- y[t]
    
    X
  }
  
  
  # ------------------------------------------
  # Penyimpanan hasil
  # ------------------------------------------
  
  hasil_prediksi <- list()
  hasil_iterasi <- list()
  
  iterasi <- 1
  
  origin_awal <- window_size
  origin_akhir <- n - horizon
  
  if (origin_awal > origin_akhir) {
    stop("Data tidak cukup untuk window dan horizon.")
  }
  
  
  # ------------------------------------------
  # Rolling window
  # ------------------------------------------
  
  for (origin in seq(
    from = origin_awal,
    to = origin_akhir,
    by = step
  )) {
    
    cat(
      "\nModel:", nama_model,
      "| Iterasi:", iterasi,
      "| Origin:", origin,
      "\n"
    )
    
    
    # Data training
    indeks_train <- (origin - window_size + 1):origin
    Y_train <- Y[indeks_train]
    
    data_train <- buat_data_lag(
      Y_train,
      lag_input
    )
    
    
    # ----------------------------------------
    # Validasi temporal untuk tuning
    # ----------------------------------------
    
    n_supervised <- nrow(data_train)
    
    n_val <- max(
      12,
      floor(0.2 * n_supervised)
    )
    
    if (n_supervised - n_val < 20) {
      stop("Data training tidak cukup untuk validasi temporal.")
    }
    
    id_fit <- 1:(n_supervised - n_val)
    id_val <- (n_supervised - n_val + 1):n_supervised
    
    X_fit <- data_train[id_fit, , drop = FALSE]
    X_val <- data_train[id_val, , drop = FALSE]
    
    fitur <- setdiff(names(data_train), "Target")
    
    pool_fit <- catboost.load_pool(
      data = X_fit[, fitur, drop = FALSE],
      label = X_fit$Target
    )
    
    pool_val <- catboost.load_pool(
      data = X_val[, fitur, drop = FALSE],
      label = X_val$Target
    )
    
    
    # ----------------------------------------
    # Grid search parameter CatBoost
    # ----------------------------------------
    
    hasil_tuning <- list()
    indeks_tuning <- 1
    
    for (nt in iterations_grid) {
      for (depth in depth_grid) {
        for (lr in learning_rate_grid) {
          
          params <- list(
            loss_function = "RMSE",
            iterations = nt,
            depth = depth,
            learning_rate = lr,
            random_seed = seed,
            thread_count = thread_count,
            logging_level = "Silent",
            allow_writing_files = FALSE
          )
          
          fit_tuning <- catboost.train(
            learn_pool = pool_fit,
            test_pool = pool_val,
            params = params
          )
          
          pred_val <- catboost.predict(
            fit_tuning,
            pool_val
          )
          
          mse_val <- mean(
            (X_val$Target - as.numeric(pred_val))^2
          )
          
          hasil_tuning[[indeks_tuning]] <- data.frame(
            iterations = nt,
            depth = depth,
            learning_rate = lr,
            MSE_validasi = mse_val
          )
          
          indeks_tuning <- indeks_tuning + 1
        }
      }
    }
    
    tabel_tuning <- do.call(
      rbind,
      hasil_tuning
    )
    
    parameter_optimal <- tabel_tuning[
      which.min(tabel_tuning$MSE_validasi),
      ,
      drop = FALSE
    ]
    
    
    # ----------------------------------------
    # Fit ulang dengan seluruh data training
    # ----------------------------------------
    
    pool_train <- catboost.load_pool(
      data = data_train[, fitur, drop = FALSE],
      label = data_train$Target
    )
    
    params_final <- list(
      loss_function = "RMSE",
      iterations = parameter_optimal$iterations,
      depth = parameter_optimal$depth,
      learning_rate = parameter_optimal$learning_rate,
      random_seed = seed,
      thread_count = thread_count,
      logging_level = "Silent",
      allow_writing_files = FALSE
    )
    
    fit_final <- catboost.train(
      learn_pool = pool_train,
      params = params_final
    )
    
    
    # ----------------------------------------
    # Prediksi fitted training
    # ----------------------------------------
    
    pred_train <- as.numeric(
      catboost.predict(
        fit_final,
        pool_train
      )
    )
    
    error_train <- data_train$Target - pred_train
    
    MSE_train <- mean(error_train^2)
    RMSE_train <- sqrt(MSE_train)
    MAE_train <- mean(abs(error_train))
    
    MAPE_train <- if (any(data_train$Target == 0)) {
      NA_real_
    } else {
      mean(abs(error_train / data_train$Target)) * 100
    }
    
    
    # ----------------------------------------
    # Recursive forecasting
    # ----------------------------------------
    
    riwayat <- Y_train
    pred_future <- numeric(horizon)
    
    for (h in 1:horizon) {
      
      x_future <- as.data.frame(
        as.list(
          setNames(
            sapply(lag_input, function(L) {
              riwayat[length(riwayat) - L + 1]
            }),
            paste0("Lag_", lag_input)
          )
        )
      )
      
      pool_future <- catboost.load_pool(
        data = x_future[, fitur, drop = FALSE]
      )
      
      pred_future[h] <- as.numeric(
        catboost.predict(
          fit_final,
          pool_future
        )
      )
      
      # Tambahkan prediksi ke riwayat
      riwayat <- c(
        riwayat,
        pred_future[h]
      )
    }
    
    
    # ----------------------------------------
    # Evaluasi testing
    # ----------------------------------------
    
    indeks_test <- (origin + 1):(origin + horizon)
    Y_test <- Y[indeks_test]
    
    error_test <- Y_test - pred_future
    
    MSE_test <- mean(error_test^2)
    RMSE_test <- sqrt(MSE_test)
    MAE_test <- mean(abs(error_test))
    
    MAPE_test <- if (any(Y_test == 0)) {
      NA_real_
    } else {
      mean(abs(error_test / Y_test)) * 100
    }
    
    
    # ----------------------------------------
    # Simpan hasil prediksi
    # ----------------------------------------
    
    hasil_prediksi[[iterasi]] <- data.frame(
      Model = nama_model,
      Iterasi = iterasi,
      Origin = origin,
      Periode = indeks_test,
      Aktual = Y_test,
      Prediksi = pred_future
    )
    
    
    # ----------------------------------------
    # Simpan evaluasi setiap iterasi
    # ----------------------------------------
    
    hasil_iterasi[[iterasi]] <- data.frame(
      Model = nama_model,
      Iterasi = iterasi,
      
      Training_Awal = min(indeks_train),
      Training_Akhir = max(indeks_train),
      
      Testing_Awal = min(indeks_test),
      Testing_Akhir = max(indeks_test),
      
      iterations = parameter_optimal$iterations,
      depth = parameter_optimal$depth,
      learning_rate = parameter_optimal$learning_rate,
      
      MSE_validasi = parameter_optimal$MSE_validasi,
      
      MSE_train = MSE_train,
      RMSE_train = RMSE_train,
      MAE_train = MAE_train,
      MAPE_train = MAPE_train,
      
      MSE_test = MSE_test,
      RMSE_test = RMSE_test,
      MAE_test = MAE_test,
      MAPE_test = MAPE_test
    )
    
    iterasi <- iterasi + 1
  }
  
  
  # ------------------------------------------
  # Gabungkan hasil seluruh iterasi
  # ------------------------------------------
  
  hasil_prediksi <- do.call(
    rbind,
    hasil_prediksi
  )
  
  hasil_evaluasi_iterasi <- do.call(
    rbind,
    hasil_iterasi
  )
  
  
  # ------------------------------------------
  # Evaluasi keseluruhan testing
  # ------------------------------------------
  
  error <- hasil_prediksi$Aktual -
    hasil_prediksi$Prediksi
  
  evaluasi <- data.frame(
    MSE = mean(error^2),
    RMSE = sqrt(mean(error^2)),
    MAE = mean(abs(error)),
    
    MAPE = if (any(hasil_prediksi$Aktual == 0)) {
      NA_real_
    } else {
      mean(
        abs(error / hasil_prediksi$Aktual)
      ) * 100
    }
  )
  
  
  # ------------------------------------------
  # Plot aktual vs prediksi
  # ------------------------------------------
  
  p <- ggplot(
    hasil_prediksi,
    aes(x = Periode)
  ) +
    geom_line(
      aes(y = Aktual, color = "Aktual"),
      linewidth = 0.8
    ) +
    geom_line(
      aes(y = Prediksi, color = "Prediksi CatBoost"),
      linewidth = 0.8,
      linetype = "dashed"
    ) +
    scale_color_manual(
      values = c(
        "Aktual" = "black",
        "Prediksi CatBoost" = "blue"
      )
    ) +
    labs(
      title = paste(
        nama_model,
        "- Rolling Multi-Step Forecast"
      ),
      x = "Periode",
      y = "Nilai",
      color = NULL
    ) +
    theme_minimal()
  
  print(p)
  
  
  # ------------------------------------------
  # Tampilkan hasil evaluasi
  # ------------------------------------------
  
  cat("\nEvaluasi keseluruhan testing:\n")
  print(evaluasi)
  
  cat("\nEvaluasi setiap iterasi:\n")
  print(hasil_evaluasi_iterasi)
  
  
  # ------------------------------------------
  # Return hasil
  # ------------------------------------------
  
  return(
    list(
      model = nama_model,
      lag_input = lag_input,
      hasil_prediksi = hasil_prediksi,
      hasil_evaluasi_iterasi = hasil_evaluasi_iterasi,
      evaluasi = evaluasi,
      plot = p
    )
  )
}

# ==========================================
# MENJALANKAN CATBOOST UNTUK 7 CLUSTER
# ==========================================

hasil_catboost <- list()

for (i in 1:7) {
  
  nama_cluster <- paste0("Cluster_", i)
  
  hasil_catboost[[nama_cluster]] <- list()
  
  for (m in 1:4) {
    
    nama_model <- paste0("CB-", m)
    
    cat("\n================================\n")
    cat(nama_cluster, "-", nama_model, "\n")
    cat("================================\n")
    
    hasil_catboost[[nama_cluster]][[nama_model]] <-
      Rolling_MultiStep_CatBoost(
        data = prototype[nama_cluster, ],
        window_size = 264,
        horizon = 12,
        step = 12,
        model_input = m
      )
  }
}

# ==========================================
# REKAPITULASI HASIL CATBOOST
# ==========================================

rekap_catboost <- do.call(
  rbind,
  lapply(names(hasil_catboost), function(nama_cluster) {
    
    do.call(
      rbind,
      lapply(names(hasil_catboost[[nama_cluster]]), function(nama_model) {
        
        hasil <- hasil_catboost[[nama_cluster]][[nama_model]]
        
        data.frame(
          Cluster = nama_cluster,
          Model = nama_model,
          hasil$evaluasi
        )
      })
    )
  })
)

rownames(rekap_catboost) <- NULL

print(rekap_catboost)

# Model CatBoost terbaik berdasarkan MAPE setiap cluster

model_terbaik_catboost <- do.call(
  rbind,
  lapply(
    split(rekap_catboost, rekap_catboost$Cluster),
    function(x) {
      x[which.min(x$MAPE), ]
    }
  )
)

rownames(model_terbaik_catboost) <- NULL

print(model_terbaik_catboost)


##############################################################################
# FINAL FORECASTING CATBOOST BERBASIS FULL DATA
# COMMON MODEL: CB-4
##############################################################################


# 1. Data asli telah melalui time-series clustering.
# 2. Setiap cluster direpresentasikan oleh cluster prototype.
# 3. Informasi temporal dari rolling window digunakan untuk
#    menentukan hyperparameter terbaik CB-4 pada masing-masing
#    cluster.
# 4. CB-4 digunakan sebagai COMMON MODEL untuk seluruh cluster.
# 5. Hyperparameter tetap cluster-specific.
# 6. Tidak ada tuning ulang pada tahap final.
# 7. Tidak ada rolling window ulang pada tahap final.
# 8. Seluruh data prototype digunakan untuk fitting model final.
# 9. Forecast dilakukan secara recursive.
# 10. Forecast horizon: 6, 12, dan 24 bulan.
#
# CB-4:
# Lag-1, Lag-2, Lag-3, Lag-6, Lag-12
#
# ============================================================


# ============================================================
# 0. PACKAGE
# ============================================================

library(catboost)
library(ggplot2)
library(dplyr)


# ============================================================
# 1. KONFIGURASI LAG CATBOOST
# ============================================================

daftar_lag_catboost <- list(
  
  "CB-1" = c(1),
  
  "CB-2" = c(1, 2),
  
  "CB-3" = c(1, 2, 3),
  
  "CB-4" = c(1, 2, 3, 6, 12)
  
)


# ============================================================
# 2. COMMON MODEL
# ============================================================
#
# Seluruh cluster menggunakan CB-4.
#
# Struktur temporal:
# Lag-1  = short-term dependence
# Lag-2  = short-term dependence
# Lag-3  = short-term dependence
# Lag-6  = medium-term dependence
# Lag-12 = annual/seasonal dependence
#
# Hyperparameter:
# iterations
# depth
# learning_rate
#
# tetap dipilih secara cluster-specific berdasarkan hasil
# rolling window CB-4.
# ============================================================

model_final_common <- "CB-4"

lag_final_common <- daftar_lag_catboost[[model_final_common]]

cat(
  "\n====================================================\n"
)

cat(
  "COMMON CATBOOST MODEL :", model_final_common, "\n"
)

cat(
  "LAG STRUCTURE         :",
  paste(
    paste0("Lag-", lag_final_common),
    collapse = ", "
  ),
  "\n"
)

cat(
  "====================================================\n"
)


# ============================================================
# 3. DAFTAR CLUSTER
# ============================================================
#
# prototype diasumsikan berbentuk matrix/data.frame dengan
# nama cluster pada rownames.
#
# Contoh:
# Cluster_1
# Cluster_2
# ...
# Cluster_7
# ============================================================

daftar_cluster <- rownames(prototype)

if (is.null(daftar_cluster)) {
  
  stop(
    "Nama cluster tidak ditemukan pada rownames(prototype)."
  )
  
}


cat(
  "\nJumlah cluster:",
  length(daftar_cluster),
  "\n"
)

print(daftar_cluster)


# ============================================================
# 4. MEMILIH HYPERPARAMETER CB-4
#    DARI HASIL ROLLING WINDOW
# ============================================================
#
# Tidak dilakukan tuning ulang.
#
# Untuk setiap cluster:
#
# - ambil hasil rolling window CB-4
# - hitung rata-rata MSE validasi untuk setiap kombinasi
#   hyperparameter
# - pilih kombinasi dengan Mean MSE terkecil
#
# Dengan demikian:
#
# Model       = CB-4 untuk semua cluster
#
# Hyperparameter:
# Cluster 1 -> hasil rolling window Cluster 1
# Cluster 2 -> hasil rolling window Cluster 2
# ...
# Cluster 7 -> hasil rolling window Cluster 7
#
# ============================================================

hyperparameter_final <- do.call(
  rbind,
  
  lapply(
    daftar_cluster,
    
    function(nama_cluster) {
      
      nama_model <- "CB-4"
      
      
      # ------------------------------------------------------
      # Ambil hasil evaluasi rolling window CB-4
      # ------------------------------------------------------
      
      df_iterasi <-hasil_catboost[[nama_cluster]][[nama_model]]$hasil_evaluasi_iterasi
      
      
      if (is.null(df_iterasi)) {
        
        stop(
          paste(
            "Hasil rolling window CB-4 tidak ditemukan untuk",
            nama_cluster
          )
        )
        
      }
      
      
      # ------------------------------------------------------
      # Rekap performa setiap kombinasi hyperparameter
      # ------------------------------------------------------
      
      rekap_hp <- aggregate(
        MSE_validasi ~
          iterations +
          depth +
          learning_rate,
        
        data = df_iterasi,
        
        FUN = mean,
        
        na.rm = TRUE
      )
      
      
      # ------------------------------------------------------
      # Urutkan berdasarkan Mean MSE terkecil
      # ------------------------------------------------------
      
      rekap_hp <- rekap_hp[
        order(
          rekap_hp$MSE_validasi,
          rekap_hp$iterations,
          rekap_hp$depth,
          rekap_hp$learning_rate
        ),
        ,
        drop = FALSE
      ]
      
      
      # ------------------------------------------------------
      # Hyperparameter terbaik untuk cluster
      # ------------------------------------------------------
      
      hp <- rekap_hp[1, ]
      
      
      # ------------------------------------------------------
      # Simpan
      # ------------------------------------------------------
      
      data.frame(
        
        Cluster = nama_cluster,
        
        Model = nama_model,
        
        iterations =
          hp$iterations,
        
        depth =
          hp$depth,
        
        learning_rate =
          hp$learning_rate,
        
        Mean_MSE_validasi =
          hp$MSE_validasi,
        
        stringsAsFactors = FALSE
        
      )
      
    }
    
  )
  
)


rownames(hyperparameter_final) <- NULL


# ============================================================
# 5. TABEL HYPERPARAMETER FINAL
# ============================================================

cat(
  "\n====================================================\n"
)

cat(
  "HYPERPARAMETER FINAL - COMMON MODEL CB-4\n"
)

cat(
  "====================================================\n"
)

print(
  hyperparameter_final
)


# ============================================================
# 6. FUNGSI MEMBENTUK DATA SUPERVISED
# ============================================================

buat_data_lag_final <- function(
    y,
    lag_input
) {
  
  # ----------------------------------------------------------
  # Index observasi yang dapat digunakan
  # ----------------------------------------------------------
  
  t <- (
    max(lag_input) + 1
  ):length(y)
  
  
  # ----------------------------------------------------------
  # Membentuk predictor
  # ----------------------------------------------------------
  
  X <- data.frame(
    
    lapply(
      lag_input,
      
      function(L) {
        
        y[
          t - L
        ]
        
      }
      
    )
    
  )
  
  
  # ----------------------------------------------------------
  # Nama predictor
  # ----------------------------------------------------------
  
  names(X) <-
    paste0(
      "Lag_",
      lag_input
    )
  
  
  # ----------------------------------------------------------
  # Target
  # ----------------------------------------------------------
  
  X$Target <-
    y[t]
  
  
  return(X)
  
}


# ============================================================
# 7. FUNGSI FINAL CATBOOST FORECAST
# ============================================================
#
# Tahap ini TIDAK melakukan:
#
# - validation split
# - grid search
# - hyperparameter tuning
# - rolling window
#
# Hyperparameter sudah ditentukan dari hasil rolling window.
#
# Seluruh prototype digunakan untuk fitting model final.
#
# Forecast:
#
# - 6 bulan
# - 12 bulan
# - 24 bulan
#
# dilakukan secara recursive.
# ============================================================

Final_CatBoost_Forecast <- function(
    
  data,
  
  model_name,
  
  iterations,
  
  depth,
  
  learning_rate,
  
  horizons = c(
    6,
    12,
    24
  ),
  
  seed = 123,
  
  thread_count = 2
  
) {
  
  
  # ========================================================
  # 7.1 DATA
  # ========================================================
  
  Y <- as.numeric(data)
  
  
  if (
    any(
      !is.finite(Y)
    )
  ) {
    
    stop(
      "Data mengandung NA, NaN, atau Inf."
    )
    
  }
  
  
  n <- length(Y)
  
  
  # ========================================================
  # 7.2 STRUKTUR LAG
  # ========================================================
  
  lag_input <- daftar_lag_catboost[[model_name]]
  
  
  if (
    is.null(lag_input)
  ) {
    
    stop(
      "Model CatBoost tidak dikenali."
    )
    
  }
  
  
  # ========================================================
  # 7.3 SUPERVISED DATA
  # ========================================================
  
  data_full <-
    buat_data_lag_final(
      y = Y,
      lag_input = lag_input
    )
  
  
  fitur <-
    setdiff(
      names(data_full),
      "Target"
    )
  
  
  # ========================================================
  # 7.4 CATBOOST POOL
  # ========================================================
  
  pool_full <-
    catboost.load_pool(
      
      data =
        data_full[
          ,
          fitur,
          drop = FALSE
        ],
      
      label =
        data_full$Target
      
    )
  
  
  # ========================================================
  # 7.5 PARAMETER MODEL FINAL
  # ========================================================
  
  params_final <- list(
    
    loss_function =
      "RMSE",
    
    iterations =
      as.integer(
        iterations
      ),
    
    depth =
      as.integer(
        depth
      ),
    
    learning_rate =
      learning_rate,
    
    random_seed =
      seed,
    
    thread_count =
      thread_count,
    
    logging_level =
      "Silent",
    
    allow_writing_files =
      FALSE
    
  )
  
  
  # ========================================================
  # 7.6 FIT MODEL FINAL
  # ========================================================
  
  model_final <-
    catboost.train(
      
      learn_pool =
        pool_full,
      
      params =
        params_final
      
    )
  
  
  # ========================================================
  # 7.7 FITTED VALUES
  # ========================================================
  
  pred_full <-
    as.numeric(
      
      catboost.predict(
        
        model_final,
        
        pool_full
        
      )
      
    )
  
  
  # ========================================================
  # 7.8 RECURSIVE FORECASTING
  # ========================================================
  
  hasil_forecast <-
    list()
  
  
  for (
    H in horizons
  ) {
    
    
    cat(
      "\n============================================\n"
    )
    
    cat(
      "Cluster forecast horizon:",
      H,
      "bulan\n"
    )
    
    cat(
      "Model:",
      model_name,
      "\n"
    )
    
    cat(
      "Lag:",
      paste(
        paste0(
          "Lag-",
          lag_input
        ),
        collapse = ", "
      ),
      "\n"
    )
    
    cat(
      "============================================\n"
    )
    
    
    # ------------------------------------------------------
    # Riwayat dimulai dari seluruh data aktual
    # ------------------------------------------------------
    
    riwayat <- Y
    
    
    pred_future <-
      numeric(H)
    
    
    # ------------------------------------------------------
    # Recursive prediction
    # ------------------------------------------------------
    
    for (
      h in seq_len(H)
    ) {
      
      
      # ----------------------------------------------------
      # Membentuk predictor future
      # ----------------------------------------------------
      
      x_future <-
        as.data.frame(
          
          as.list(
            
            setNames(
              
              sapply(
                
                lag_input,
                
                function(L) {
                  
                  riwayat[
                    length(riwayat) -
                      L +
                      1
                  ]
                  
                }
                
              ),
              
              paste0(
                "Lag_",
                lag_input
              )
              
            )
            
          )
          
        )
      
      
      # ----------------------------------------------------
      # Pool future
      # ----------------------------------------------------
      
      pool_future <-
        catboost.load_pool(
          
          data =
            x_future[
              ,
              fitur,
              drop = FALSE
            ]
          
        )
      
      
      # ----------------------------------------------------
      # Prediction
      # ----------------------------------------------------
      
      pred_future[h] <-
        as.numeric(
          
          catboost.predict(
            
            model_final,
            
            pool_future
            
          )
          
        )
      
      
      # ----------------------------------------------------
      # Recursive update
      # ----------------------------------------------------
      
      riwayat <-
        c(
          riwayat,
          pred_future[h]
        )
      
    }
    
    
    # ------------------------------------------------------
    # Simpan hasil horizon
    # ------------------------------------------------------
    
    hasil_forecast[[paste0("H", H)]] <-
      
      data.frame(
        
        Horizon =
          H,
        
        Step =
          seq_len(H),
        
        Periode =
          n +
          seq_len(H),
        
        Forecast =
          pred_future
        
      )
    
  }
  
  
  # ========================================================
  # 7.9 GABUNGKAN SEMUA HORIZON
  # ========================================================
  
  forecast_all <-
    do.call(
      rbind,
      hasil_forecast
    )
  
  
  rownames(
    forecast_all
  ) <- NULL
  
  
  # ========================================================
  # 7.10 RETURN
  # ========================================================
  
  return(
    
    list(
      
      model =
        model_name,
      
      lag_input =
        lag_input,
      
      iterations =
        iterations,
      
      depth =
        depth,
      
      learning_rate =
        learning_rate,
      
      model_final =
        model_final,
      
      fitted =
        
        data.frame(
          
          Periode =
            seq(
              max(lag_input) + 1,
              n
            ),
          
          Aktual =
            data_full$Target,
          
          Fitted =
            pred_full
          
        ),
      
      forecast =
        forecast_all
      
    )
    
  )
  
}


# ============================================================
# 8. FINAL FORECAST UNTUK SELURUH CLUSTER
# ============================================================
#
# COMMON MODEL:
# CB-4
#
# Hyperparameter:
# cluster-specific
#
# Data:
# seluruh cluster prototype
#
# Forecast:
# 6, 12, 24 bulan
# ============================================================

hasil_forecast_catboost <-
  list()


for (
  i in seq_len(
    nrow(
      hyperparameter_final
    )
  )
) {
  
  
  nama_cluster <-
    hyperparameter_final$Cluster[i]
  
  
  # ----------------------------------------------------------
  # FORCE COMMON MODEL CB-4
  # ----------------------------------------------------------
  
  nama_model <-
    "CB-4"
  
  
  cat(
    "\n\n##################################################\n"
  )
  
  cat(
    "FINAL FORECAST:",
    nama_cluster,
    "\n"
  )
  
  cat(
    "COMMON MODEL:",
    nama_model,
    "\n"
  )
  
  cat(
    "LAG STRUCTURE: Lag-1, Lag-2, Lag-3, Lag-6, Lag-12\n"
  )
  
  cat(
    "##################################################\n"
  )
  
  
  # ----------------------------------------------------------
  # FINAL MODEL
  # ----------------------------------------------------------
  
  hasil_forecast_catboost[[nama_cluster]] <-
    
    Final_CatBoost_Forecast(
      
      data =
        prototype[
          nama_cluster,
        ],
      
      model_name =
        nama_model,
      
      iterations =
        hyperparameter_final$iterations[i],
      
      depth =
        hyperparameter_final$depth[i],
      
      learning_rate =
        hyperparameter_final$learning_rate[i],
      
      horizons =
        c(
          6,
          12,
          24
        ),
      
      seed =
        123,
      
      thread_count =
        2
      
    )
  
}


# ============================================================
# 9. REKAP PARAMETER FINAL
# ============================================================

rekap_final_catboost <-
  hyperparameter_final


print(
  rekap_final_catboost
)


# ============================================================
# 10. REKAP FORECAST SELURUH CLUSTER
# ============================================================

rekap_forecast_catboost <-
  
  do.call(
    
    rbind,
    
    lapply(
      
      names(
        hasil_forecast_catboost
      ),
      
      function(
    nama_cluster
      ) {
        
        
        df <-hasil_forecast_catboost[[nama_cluster]]$forecast
        
        
        df$Cluster <-
          nama_cluster
        
        
        df
        
      }
    
    )
    
  )


rownames(
  rekap_forecast_catboost
) <- NULL


# ============================================================
# 11. ATUR URUTAN KOLOM
# ============================================================

rekap_forecast_catboost <-
  
  rekap_forecast_catboost[
    ,
    c(
      "Cluster",
      "Horizon",
      "Step",
      "Periode",
      "Forecast"
    )
  ]


print(
  rekap_forecast_catboost
)


# ============================================================
# 12. FORECAST 6 BULAN
# ============================================================

forecast_6_bulan <-
  
  subset(
    
    rekap_forecast_catboost,
    
    Horizon == 6
    
  )


print(
  forecast_6_bulan
)


# ============================================================
# 13. FORECAST 12 BULAN
# ============================================================

forecast_12_bulan <-
  
  subset(
    
    rekap_forecast_catboost,
    
    Horizon == 12
    
  )


print(
  forecast_12_bulan
)


# ============================================================
# 14. FORECAST 24 BULAN
# ============================================================

forecast_24_bulan <-
  
  subset(
    
    rekap_forecast_catboost,
    
    Horizon == 24
    
  )


print(
  forecast_24_bulan
)


# ============================================================
# 15. TRAINING / FITTING PLOT
# ACTUAL VS PREDICTED
# ============================================================
#
# Plot ini memperlihatkan:
#
# BLUE = Actual cluster prototype
# RED  = Fitted / Predicted value
#
# Model yang digunakan selalu CB-4.
# ============================================================

plot_training_catboost <-
  list()


for (
  nama_cluster in
  names(
    hasil_forecast_catboost
  )
) {
  
  
  df_plot <-hasil_forecast_catboost[[nama_cluster]]$fitted
  
  
  nama_model <-hasil_forecast_catboost[[nama_cluster]]$model
  
  
  p <-
    
    ggplot(
      
      df_plot,
      
      aes(
        x = Periode
      )
      
    ) +
    
    
    # --------------------------------------------------------
  # ACTUAL
  # --------------------------------------------------------
  
  geom_line(
    
    aes(
      y = Aktual,
      color = "Actual"
    ),
    
    linewidth =
      0.9
    
  ) +
    
    
    # --------------------------------------------------------
  # PREDICTED / FITTED
  # --------------------------------------------------------
  
  geom_line(
    
    aes(
      y = Fitted,
      color = "Predicted"
    ),
    
    linewidth =
      0.9
    
  ) +
    
    
    scale_color_manual(
      
      values = c(
        
        "Actual" =
          "blue",
        
        "Predicted" =
          "red"
        
      )
      
    ) +
    
    
    labs(
      
      title =
        paste0(
          nama_cluster,
          " - Actual vs Predicted"
        ),
      
      subtitle =
        paste0(
          "Cluster Prototype | Final CatBoost (",
          nama_model,
          ")"
        ),
      
      x =
        "Period",
      
      y =
        "Value",
      
      color =
        NULL
      
    ) +
    
    
    theme_minimal(
      
      base_size =
        12
      
    ) +
    
    
    theme(
      
      plot.title =
        element_text(
          face = "bold"
        ),
      
      plot.subtitle =
        element_text(
          size = 10
        ),
      
      legend.position =
        "bottom"
      
    )
  
  
  plot_training_catboost[[nama_cluster]] <- p
  
  
  print(p)
  
}


# ============================================================
# FORECAST PLOT DENGAN ZONE BERDASARKAN HORIZON
# ============================================================

for (nama_cluster in names(hasil_forecast_catboost)) {
  
  hasil <- hasil_forecast_catboost[[nama_cluster]]
  
  df_forecast <- hasil$forecast
  
  # ----------------------------------------------------------
  # Tambahkan zona berdasarkan horizon
  # ----------------------------------------------------------
  
  df_forecast$Zone <- cut(
    df_forecast$Step,
    breaks = c(0, 6, 12, 24),
    labels = c(
      "H6",
      "H12",
      "H24"
    ),
    include.lowest = TRUE
  )
  
  # ----------------------------------------------------------
  # Warna zona
  # ----------------------------------------------------------
  
  warna_zone <- c(
    "H6"  = "#A8D5BA",
    "H12" = "#F6D186",
    "H24" = "#B8C6E8"
  )
  
  # ----------------------------------------------------------
  # Data untuk zona
  # ----------------------------------------------------------
  
  df_zone <- data.frame(
    xmin = c(1, 6, 12),
    xmax = c(6, 12, 24),
    ymin = -Inf,
    ymax = Inf,
    Zone = factor(
      c("H6", "H12", "H24"),
      levels = c("H6", "H12", "H24")
    )
  )
  
  # ----------------------------------------------------------
  # Plot
  # ----------------------------------------------------------
  
  p <- ggplot(
    df_forecast,
    aes(
      x = Step,
      y = Forecast
    )
  ) +
    
    # --------------------------------------------------------
  # ZONE H6
  # --------------------------------------------------------
  
  geom_rect(
    data = df_zone,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = Zone
    ),
    inherit.aes = FALSE,
    alpha = 0.35
  ) +
    
    # --------------------------------------------------------
  # GARIS FORECAST
  # --------------------------------------------------------
  
  geom_line(
    linewidth = 1.1
  ) +
    
    # --------------------------------------------------------
  # TITIK FORECAST
  # --------------------------------------------------------
  
  geom_point(
    size = 2
  ) +
    
    # --------------------------------------------------------
  # WARNA ZONE
  # --------------------------------------------------------
  
  scale_fill_manual(
    values = warna_zone,
    name = "Forecast Horizon"
  ) +
    
    # --------------------------------------------------------
  # SUMBU X
  # --------------------------------------------------------
  
  scale_x_continuous(
    breaks = c(1, 6, 12, 18, 24)
  ) +
    
    # --------------------------------------------------------
  # BATAS PLOT
  # --------------------------------------------------------
  
  coord_cartesian(
    xlim = c(1, 24)
  ) +
    
    # --------------------------------------------------------
  # LABEL
  # --------------------------------------------------------
  
  labs(
    title = paste0(
      nama_cluster,
      " - Future Forecasting of Clustered Area"
    ),
    subtitle = "Time-Series Cluster Prototype | Final CatBoost (CB-4)",
    x = "Forecast Horizon (Months Ahead)",
    y = "Forecast"
  ) +
    
    # --------------------------------------------------------
  # THEME
  # --------------------------------------------------------
  
  theme_minimal(
    base_size = 12
  ) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      ),
      legend.position = "top"
    )
  
  print(p)
}


#############################################################################
# ============================================================
# SHAP ANALYSIS - FINAL CATBOOST CB-4
# ============================================================

library(catboost)
library(ggplot2)
library(dplyr)


# ============================================================
# 1. KONFIGURASI LAG CB-4
# ============================================================

lag_shap <- c(
  1,
  2,
  3,
  6,
  12
)


# ============================================================
# 2. FUNGSI MEMBENTUK DATA SHAP
# ============================================================

buat_data_shap <- function(y, lag_input) {
  
  t <- (max(lag_input) + 1):length(y)
  
  X <- data.frame(
    lapply(
      lag_input,
      function(L) {
        y[t - L]
      }
    )
  )
  
  names(X) <- paste0(
    "Lag_",
    lag_input
  )
  
  return(X)
}


# ============================================================
# 3. SHAP UNTUK SETIAP CLUSTER
# ============================================================

hasil_shap_catboost <- list()


for (nama_cluster in names(hasil_forecast_catboost)) {
  
  cat(
    "\n============================================\n"
  )
  
  cat(
    "SHAP ANALYSIS:",
    nama_cluster,
    "\n"
  )
  
  cat(
    "============================================\n"
  )
  
  
  # ----------------------------------------------------------
  # Ambil model final
  # ----------------------------------------------------------
  
  model_final <-
    hasil_forecast_catboost[[nama_cluster]]$model_final
  
  
  # ----------------------------------------------------------
  # Ambil prototype cluster
  # ----------------------------------------------------------
  
  Y <- as.numeric(
    prototype[nama_cluster, ]
  )
  
  
  # ----------------------------------------------------------
  # Bentuk data input CB-4
  # ----------------------------------------------------------
  
  X_shap <- buat_data_shap(
    y = Y,
    lag_input = lag_shap
  )
  
  
  # ----------------------------------------------------------
  # Buat CatBoost Pool
  # ----------------------------------------------------------
  
  pool_shap <- catboost.load_pool(
    data = X_shap
  )
  
  
  # ----------------------------------------------------------
  # Hitung SHAP values
  # ----------------------------------------------------------
  
  shap_values <- catboost.get_feature_importance(
    model = model_final,
    pool = pool_shap,
    type = "ShapValues"
  )
  
  
  # ----------------------------------------------------------
  # Ambil SHAP feature values
  # Kolom terakhir = expected value
  # ----------------------------------------------------------
  
  shap_matrix <- shap_values[
    ,
    seq_len(ncol(shap_values) - 1),
    drop = FALSE
  ]
  
  
  colnames(shap_matrix) <- names(X_shap)
  
  
  # ----------------------------------------------------------
  # Simpan
  # ----------------------------------------------------------
  
  hasil_shap_catboost[[nama_cluster]] <- list(
    shap_values = shap_matrix,
    X = X_shap
  )
  
  
  cat(
    "Jumlah observasi:",
    nrow(shap_matrix),
    "\n"
  )
  
  cat(
    "Jumlah fitur:",
    ncol(shap_matrix),
    "\n"
  )
}

# ============================================================
# 4. GLOBAL SHAP IMPORTANCE
# ============================================================

rekap_shap <- do.call(
  rbind,
  lapply(
    names(hasil_shap_catboost),
    function(nama_cluster) {
      
      shap_matrix <-
        hasil_shap_catboost[[nama_cluster]]$shap_values
      
      data.frame(
        Cluster = nama_cluster,
        Feature = colnames(shap_matrix),
        Mean_Abs_SHAP =
          colMeans(
            abs(shap_matrix),
            na.rm = TRUE
          ),
        stringsAsFactors = FALSE
      )
    }
  )
)

rownames(rekap_shap) <- NULL


# ------------------------------------------------------------
# Urutkan berdasarkan importance
# ------------------------------------------------------------

rekap_shap <- rekap_shap %>%
  arrange(
    Cluster,
    desc(Mean_Abs_SHAP)
  )


print(rekap_shap)

# ============================================================
# 5. SHAP IMPORTANCE PLOT
# ============================================================

for (nama_cluster in unique(rekap_shap$Cluster)) {
  
  df_plot <- rekap_shap %>%
    filter(
      Cluster == nama_cluster
    ) %>%
    arrange(
      Mean_Abs_SHAP
    )
  
  
  p_shap <- ggplot(
    df_plot,
    aes(
      x = Mean_Abs_SHAP,
      y = reorder(
        Feature,
        Mean_Abs_SHAP
      )
    )
  ) +
    
    geom_col(
      fill = "#4C78A8"
    ) +
    
    labs(
      title = paste0(
        nama_cluster,
        " - SHAP Feature Importance"
      ),
      subtitle = "Final CatBoost (CB-4)",
      x = "Mean Absolute SHAP Value",
      y = "Lag Feature"
    ) +
    
    theme_minimal(
      base_size = 12
    ) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      )
    )
  
  
  print(p_shap)
}

# ============================================================
# SHAP BEESWARM - ALL CLUSTERS (1-7)
# SINGLE FIGURE USING GGPLOT2
# ============================================================

library(ggplot2)
library(dplyr)

# ============================================================
# 1. GABUNGKAN SHAP SELURUH CLUSTER
# ============================================================

df_shap_all <- do.call(
  rbind,
  lapply(
    names(hasil_shap_catboost),
    function(nama_cluster) {
      
      shap_matrix <-
        hasil_shap_catboost[[nama_cluster]]$shap_values
      
      X_shap <-
        hasil_shap_catboost[[nama_cluster]]$X
      
      do.call(
        rbind,
        lapply(
          names(X_shap),
          function(feature) {
            
            data.frame(
              Cluster = nama_cluster,
              Feature = feature,
              Value = X_shap[[feature]],
              SHAP = shap_matrix[, feature],
              stringsAsFactors = FALSE
            )
            
          }
        )
      )
    }
  )
)

rownames(df_shap_all) <- NULL


# ============================================================
# 2. URUTAN CLUSTER
# ============================================================

df_shap_all$Cluster <- factor(
  df_shap_all$Cluster,
  levels = paste0("Cluster_", 1:7)
)


# ============================================================
# 3. URUTAN FEATURE BERDASARKAN MEAN ABSOLUTE SHAP
#    PADA MASING-MASING CLUSTER
# ============================================================

df_shap_all <- df_shap_all %>%
  group_by(Cluster) %>%
  mutate(
    Importance = mean(
      abs(SHAP),
      na.rm = TRUE
    )
  ) %>%
  arrange(
    Cluster,
    Importance
  ) %>%
  mutate(
    Feature = factor(
      Feature,
      levels = c(
        "Lag_1",
        "Lag_2",
        "Lag_3",
        "Lag_6",
        "Lag_12"
      )
    )
  ) %>%
  ungroup()


# ============================================================
# 4. SHAP BEESWARM - 7 CLUSTERS
# ============================================================

p_shap_all <- ggplot(
  df_shap_all,
  aes(
    x = SHAP,
    y = Feature,
    color = Value
  )
) +
  
  geom_point(
    alpha = 0.65,
    size = 1.3,
    position = position_jitter(
      height = 0.15,
      width = 0
    )
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.5
  ) +
  
  facet_wrap(
    ~ Cluster,
    ncol = 2,
    scales = "free_y"
  ) +
  
  scale_color_gradient(
    low = "#2166AC",
    high = "#B2182B",
    name = "Feature Value"
  ) +
  
  labs(
    title = "SHAP Summary Plot Across Seven Clusters",
    subtitle = "Final CatBoost Model (CB-4)",
    x = "SHAP Value",
    y = "Lag Features"
  ) +
  
  theme_minimal(
    base_size = 12
  ) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 14
    ),
    
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 11
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    
    strip.background = element_rect(
      fill = "grey90",
      color = NA
    ),
    
    panel.spacing = unit(
      1.2,
      "lines"
    ),
    
    legend.position = "right",
    
    axis.text = element_text(
      size = 9
    )
  )


# ============================================================
# 5. TAMPILKAN GRAFIK
# ============================================================

print(p_shap_all)



# ============================================================
# RANKING SHAP IMPORTANCE PER CLUSTER
# ============================================================

ranking_shap <- df_shap_all %>%
  group_by(Cluster, Feature) %>%
  summarise(
    Mean_Abs_SHAP = mean(
      abs(SHAP),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  group_by(Cluster) %>%
  mutate(
    Ranking = rank(
      -Mean_Abs_SHAP,
      ties.method = "min"
    )
  ) %>%
  arrange(
    Cluster,
    Ranking
  )

print(ranking_shap)

ggplot(
  ranking_shap,
  aes(
    x = Feature,
    y = Cluster,
    fill = Mean_Abs_SHAP
  )
) +
  geom_tile(
    color = "white"
  ) +
  geom_text(
    aes(label = Ranking),
    size = 4
  ) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#2166AC",
    name = "Mean |SHAP|"
  ) +
  labs(
    title = "SHAP Feature Importance Across Seven Clusters",
    subtitle = "Final CatBoost Model (CB-4)",
    x = "Lag Features",
    y = "Time-Series Cluster"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    )
  )
