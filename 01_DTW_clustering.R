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

################################
library(ggplot2)
library(dplyr)

# Membentuk data long
data_long <- data.frame(
  Kabupaten_Kota = rep(nama, each = ncol(X)),
  Waktu = rep(seq_len(ncol(X)), times = nrow(X)),
  Nilai = as.vector(t(X))
)

# Mengurutkan berdasarkan kabupaten/kota dan waktu
data_long$Kabupaten_Kota <- factor(
  data_long$Kabupaten_Kota,
  levels = nama
)


library(ggplot2)
library(dplyr)


# Nama kabupaten/kota
nama <- trimws(data[[1]])

# Mengambil data runtun waktu
X <- as.matrix(data[, -1])
storage.mode(X) <- "numeric"

# Membentuk data long
data_long <- data.frame(
  Kabupaten_Kota = rep(nama, each = ncol(X)),
  Waktu = rep(seq_len(ncol(X)), times = nrow(X)),
  Nilai = as.vector(t(X))
)

# Mengurutkan legenda sesuai urutan data
data_long$Kabupaten_Kota <- factor(
  data_long$Kabupaten_Kota,
  levels = nama
)

# Grafik runtun waktu seluruh kabupaten/kota
p <- ggplot(
  data_long,
  aes(
    x = Waktu,
    y = Nilai,
    color = Kabupaten_Kota,
    group = Kabupaten_Kota
  )
) +
  geom_line(linewidth = 0.5, na.rm = TRUE) +
  labs(
    title = "Grafik Runtun Waktu Seluruh Kabupaten/Kota",
    x = "Periode Pengamatan",
    y = "Nilai Pengamatan",
    color = "Kabupaten/Kota"
  ) +
  
  scale_y_continuous(
    limits = c(20, 35),
    breaks = seq(20, 35, by = 5)
  ) +
  
  theme_bw() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    legend.position = "right",
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 9),
    axis.title = element_text(size = 11)
  ) +
  guides(
    color = guide_legend(
      ncol = 2,
      byrow = TRUE,
      override.aes = list(linewidth = 1)
    )
  )

# Menampilkan grafik
print(p)

##################################### Heatmap ########################################
library(ggplot2)
library(dplyr)

# Nama kabupaten/kota
nama <- trimws(data[[1]])

# Mengambil data runtun waktu
X <- as.matrix(data[, -1])
storage.mode(X) <- "numeric"

# Membentuk data long
data_long <- data.frame(
  Kabupaten_Kota = rep(nama, each = ncol(X)),
  Waktu = rep(seq_len(ncol(X)), times = nrow(X)),
  Nilai = as.vector(t(X))
)

# Mengurutkan kabupaten/kota sesuai urutan data
data_long$Kabupaten_Kota <- factor(
  data_long$Kabupaten_Kota,
  levels = rev(nama)
)

# Membuat heatmap
p_heatmap <- ggplot(
  data_long,
  aes(
    x = Waktu,
    y = Kabupaten_Kota,
    fill = Nilai
  )
) +
  geom_tile() +
  scale_fill_gradientn(
    colours = c("blue", "yellow", "red"),
    na.value = "grey90",
    name = "Nilai"
  ) +
  labs(
    title = "Heatmap Runtun Waktu Seluruh Kabupaten/Kota",
    x = "Periode Pengamatan",
    y = "Kabupaten/Kota"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8),
    legend.title = element_text(size = 10),
    legend.position = "right"
  )

# Menampilkan grafik
print(p_heatmap)


########################################################
#Normalisasi
scaled.dat<-scale(X) #normalisasi z-score

#Dynamic Time Warping
library(dtw)
library(dtwclust)
library(proxy)

# Pastikan data berupa matriks numerik
scaled.dat <- as.matrix(scaled.dat)
storage.mode(scaled.dat) <- "numeric"

# Setiap baris adalah satu kabupaten/kota
data_ts <- lapply(seq_len(nrow(scaled.dat)), function(i) {
  as.numeric(scaled.dat[i, ])
})

# Hitung matriks jarak DTW
jarak_dtw <- proxy::dist(
  data_ts,
  method = "dtw_basic",
  norm = "L1"
)

# Ubah menjadi matriks 56 x 56
jarak_dtw <- as.matrix(jarak_dtw)
dim(jarak_dtw)

# Konversi matriks menjadi objek jarak
dist_dtw <- as.dist(jarak_dtw)

library(cluster)

# ============================================================
# 1. MENENTUKAN METODE HIERARCHICAL CLUSTERING
# ============================================================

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

# Kandidat jumlah cluster
k_range <- 2:20

# Menyimpan hasil evaluasi
hasil_detail <- data.frame()
hasil_optimal <- data.frame()

# ============================================================
# 2. MENJALANKAN 8 METODE DAN MENGEVALUASI SILHOUETTE
# ============================================================

for (m in methods) {
  
  cat("Menjalankan metode:", m, "\n")
  
  # Hierarchical clustering
  hc <- hclust(dist_dtw, method = m)
  
  # Menyimpan hasil evaluasi setiap k
  sc_values <- sapply(k_range, function(k) {
    
    # Keanggotaan cluster
    cluster_k <- cutree(hc, k = k)
    
    # Menghitung silhouette
    sil <- silhouette(cluster_k, dist_dtw)
    
    # Average Silhouette Coefficient
    mean(sil[, "sil_width"])
  })
  
  # Tabel detail SC untuk setiap k
  detail <- data.frame(
    Metode = m,
    Jumlah_Cluster = k_range,
    SC = as.numeric(sc_values)
  )
  
  hasil_detail <- rbind(hasil_detail, detail)
  
  # Menentukan SC tertinggi untuk metode tersebut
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

# ============================================================
# 3. TABEL OPTIMAL SETIAP METODE
# ============================================================

hasil_optimal <- hasil_optimal[
  order(-hasil_optimal$SC_Maksimum),
]

rownames(hasil_optimal) <- NULL

cat("\n============================================\n")
cat("HASIL OPTIMAL SETIAP METODE\n")
cat("============================================\n")

print(hasil_optimal, digits = 5)

# ============================================================
# 4. MENENTUKAN METODE DAN JUMLAH CLUSTER TERBAIK
# ============================================================

idx_global <- which.max(hasil_optimal$SC_Maksimum)

metode_terbaik <- hasil_optimal$Metode[idx_global]
k_terbaik <- hasil_optimal$K_Optimal[idx_global]
SC_terbaik <- hasil_optimal$SC_Maksimum[idx_global]

cat("\n============================================\n")
cat("METODE DAN JUMLAH CLUSTER TERBAIK\n")
cat("============================================\n")

cat("Metode terbaik :", metode_terbaik, "\n")
cat("Jumlah cluster :", k_terbaik, "\n")
cat("SC maksimum    :", round(SC_terbaik, 4), "\n")

# ============================================================
# 5. TABEL LENGKAP NILAI SC UNTUK SETIAP METODE DAN K
# ============================================================

cat("\n============================================\n")
cat("TABEL LENGKAP NILAI SC\n")
cat("============================================\n")

print(hasil_detail, row.names = FALSE, digits = 5)

# ============================================================
# 6. VISUALISASI PERBANDINGAN SC
# ============================================================

# Menyusun matriks SC: baris = jumlah cluster, kolom = metode
SC_matrix <- sapply(methods, function(m) {
  hasil_detail$SC[
    hasil_detail$Metode == m
  ][match(
    k_range,
    hasil_detail$Jumlah_Cluster[hasil_detail$Metode == m]
  )]
})

# Memastikan dimensi matriks
print(dim(SC_matrix))
# Seharusnya: 19 8

# Membuat grafik
matplot(
  x = k_range,
  y = SC_matrix,
  type = "b",
  pch = 1:8,
  lty = 1:8,
  xaxt = "n",
  xlab = "Jumlah Cluster",
  ylab = "Average Silhouette Coefficient",
  main = "Comparison of Hierarchical Clustering Methods",
  col = 1:8
)

axis(1, at = k_range)

legend(
  "bottomright",
  legend = methods,
  col = 1:8,
  pch = 1:8,
  lty = 1:8,
  cex = 0.8,
  ncol = 2
)


# ============================================================
# 7. VISUALISASI METODE TERBAIK
# ============================================================

hc_terbaik <- hclust(
  dist_dtw,
  method = metode_terbaik
)

plot(
  hc_terbaik,
  main = paste(
    "Best Hierarchical Clustering:",
    metode_terbaik,
    "| k =", k_terbaik
  ),
  xlab = "Objects",
  sub = "",
  ylab = "Height"
)

rect.hclust(
  hc_terbaik,
  k = k_terbaik,
  border = 2:(k_terbaik + 1)
)




