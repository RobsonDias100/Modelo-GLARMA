# comparar_series_imputadas.R
# Script para comparar visualmente as séries temporais originais (imputadas) de PM2.5
# geradas por KNN-tendência, MICE-tendência e SARIMAX (Semanas e 150 primeiras horas)

cat("=== Iniciando geração de gráficos comparativos das séries imputadas PM2.5 ===\n")

carregar_serie <- function(file_name) {
  if (!file.exists(file_name)) {
    stop(sprintf("Erro: Arquivo %s não encontrado.", file_name))
  }
  lines <- readLines(file_name, warn = FALSE)
  cleaned <- gsub('"', "", lines)
  cleaned <- gsub(",", ".", cleaned)
  vals <- as.numeric(cleaned)
  y <- vals[3:length(vals)]
  return(y[!is.na(y)])
}

cat("Carregando séries horárias...\n")
y_knn     <- carregar_serie("EAMA11-tendênciaKNN - Página1.csv")
y_mice    <- carregar_serie("EAMA11-tendênciaMICE - Página1.csv")
y_sarimax <- carregar_serie("EAMA11-tendênciaSARIMAX - Página1.csv")

# ---------------------------------------------------------
# 1. Gráficos Horários (Primeiras 150 Horas)
# ---------------------------------------------------------
cat("Gerando gráficos comparativos horários (Primeiras 150 Horas)...\n")
hours <- 1:150
y_h150_knn     <- y_knn[hours]
y_h150_mice    <- y_mice[hours]
y_h150_sarimax <- y_sarimax[hours]

ylim_h <- range(c(y_h150_knn, y_h150_mice, y_h150_sarimax), na.rm = TRUE)
ylim_h[2] <- ylim_h[2] * 1.12

# 1.1 Sobreposto (150 Horas)
png("comparacao_series_horarias_150h_sobreposto_pm25.png", width = 1800, height = 950, res = 150)
par(mar = c(5, 5, 4, 2) + 0.1, bg = "white")

plot(hours, y_h150_knn, type = "l", col = "#2B6CB0", lwd = 2.2, lty = 1,
     xlab = "Tempo (Horas)", ylab = "Concentração Horária de PM2,5 (µg/m³)",
     main = "Comparação das Séries Horárias (Primeiras 150 Horas) - PM2,5 (EAMA11)",
     xlim = c(1, 150), ylim = ylim_h, cex.main = 1.25, cex.lab = 1.1, xaxt = "n")
axis(1, at = seq(0, 150, by = 25))
grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)

lines(hours, y_h150_mice, col = "#DD6B20", lwd = 2.2, lty = 2)
lines(hours, y_h150_sarimax, col = "#38A169", lwd = 2.2, lty = 4)

legend("topright", 
       legend = c("KNN-tendência", "MICE-tendência", "SARIMAX-tendência"),
       col = c("#2B6CB0", "#DD6B20", "#38A169"), 
       lwd = c(2.2, 2.2, 2.2), lty = c(1, 2, 4), 
       bg = "#F7FAFC", box.col = "#CBD5E0", cex = 1.0, inset = 0.015)
dev.off()
cat("Gráfico salvo: comparacao_series_horarias_150h_sobreposto_pm25.png\n")

# 1.2 Multi-painel (150 Horas)
png("comparacao_series_horarias_150h_paineis_pm25.png", width = 1800, height = 1250, res = 150)
par(mfrow = c(3, 1), mar = c(4, 5, 3, 2), bg = "white")

plot(hours, y_h150_knn, type = "l", col = "#2B6CB0", lwd = 2,
     main = "Imputação via KNN-tendência (PM2,5 - Primeiras 150 Horas)",
     xlab = "", ylab = "PM2,5 (µg/m³)", xlim = c(1, 150), ylim = ylim_h, xaxt = "n", cex.main = 1.15, cex.lab = 1.05)
axis(1, at = seq(0, 150, by = 25))
grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)

plot(hours, y_h150_mice, type = "l", col = "#DD6B20", lwd = 2,
     main = "Imputação via MICE-tendência (PM2,5 - Primeiras 150 Horas)",
     xlab = "", ylab = "PM2,5 (µg/m³)", xlim = c(1, 150), ylim = ylim_h, xaxt = "n", cex.main = 1.15, cex.lab = 1.05)
axis(1, at = seq(0, 150, by = 25))
grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)

plot(hours, y_h150_sarimax, type = "l", col = "#38A169", lwd = 2,
     main = "Imputação via SARIMAX-tendência (PM2,5 - Primeiras 150 Horas)",
     xlab = "Tempo (Horas)", ylab = "PM2,5 (µg/m³)", xlim = c(1, 150), ylim = ylim_h, xaxt = "n", cex.main = 1.15, cex.lab = 1.05)
axis(1, at = seq(0, 150, by = 25))
grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)

dev.off()
cat("Gráfico salvo: comparacao_series_horarias_150h_paineis_pm25.png\n")

# ---------------------------------------------------------
# 2. Gráficos Semanais (Exatamente 200 Semanas)
# ---------------------------------------------------------
calcular_media_semanal_200 <- function(y_hourly) {
  y_trunc <- y_hourly[1:(200 * 168)]
  y_mat <- matrix(y_trunc, ncol = 168, byrow = TRUE)
  return(rowMeans(y_mat, na.rm = TRUE))
}

cat("Calculando a média semanal para as primeiras 200 semanas...\n")
y_weekly_knn     <- calcular_media_semanal_200(y_knn)
y_weekly_mice    <- calcular_media_semanal_200(y_mice)
y_weekly_sarimax <- calcular_media_semanal_200(y_sarimax)

n_weeks <- 200
ylim_w <- range(c(y_weekly_knn, y_weekly_mice, y_weekly_sarimax), na.rm = TRUE)

png("comparacao_series_semanal_sobreposto.png", width = 1600, height = 900, res = 150)
par(mar = c(5, 5, 4, 2) + 0.1)
plot(1:n_weeks, y_weekly_knn, type = "l", col = "#2B6CB0", lwd = 2.2, lty = 1,
     xlab = "Tempo (Semanas)", ylab = "Concentração Média Semanal de PM2,5 (µg/m³)",
     main = "Comparação das Séries Temporais PM2,5 (200 Primeiras Semanas): KNN vs MICE vs SARIMAX",
     xlim = c(1, 200), ylim = ylim_w, cex.main = 1.3, cex.lab = 1.1)
lines(1:n_weeks, y_weekly_mice, col = "#DD6B20", lwd = 2.2, lty = 2)
lines(1:n_weeks, y_weekly_sarimax, col = "#38A169", lwd = 2.2, lty = 3)
legend("topright", 
       legend = c("KNN-tendência", "MICE-tendência", "SARIMAX-tendência"),
       col = c("#2B6CB0", "#DD6B20", "#38A169"), 
       lwd = c(2.2, 2.2, 2.2), lty = c(1, 2, 3), 
       bty = "n", cex = 1.05, inset = 0.02)
dev.off()
cat("Gráfico salvo: comparacao_series_semanal_sobreposto.png\n")

png("comparacao_series_semanal_paineis.png", width = 1600, height = 1200, res = 150)
par(mfrow = c(3, 1), mar = c(4, 5, 3, 2))
plot(1:n_weeks, y_weekly_knn, type = "l", col = "#2B6CB0", lwd = 2,
     main = "Série PM2,5 Imputada via KNN-tendência (200 Primeiras Semanas)",
     xlab = "", ylab = "PM2,5 (µg/m³)", xlim = c(1, 200), ylim = ylim_w)
grid(nx = NA, ny = NULL, col = "gray85", lty = "dotted")

plot(1:n_weeks, y_weekly_mice, type = "l", col = "#DD6B20", lwd = 2,
     main = "Série PM2,5 Imputada via MICE-tendência (200 Primeiras Semanas)",
     xlab = "", ylab = "PM2,5 (µg/m³)", xlim = c(1, 200), ylim = ylim_w)
grid(nx = NA, ny = NULL, col = "gray85", lty = "dotted")

plot(1:n_weeks, y_weekly_sarimax, type = "l", col = "#38A169", lwd = 2,
     main = "Série PM2,5 Imputada via SARIMAX (200 Primeiras Semanas)",
     xlab = "Tempo (Semanas)", ylab = "PM2,5 (µg/m³)", xlim = c(1, 200), ylim = ylim_w)
grid(nx = NA, ny = NULL, col = "gray85", lty = "dotted")
dev.off()
cat("Gráfico salvo: comparacao_series_semanal_paineis.png\n")

cat("=== Comparações PM2.5 geradas com sucesso! ===\n")
