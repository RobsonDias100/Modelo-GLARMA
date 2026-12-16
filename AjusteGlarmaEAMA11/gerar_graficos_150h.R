# gerar_graficos_150h.R
# Script para gerar gráficos comparativos das primeiras 150 horas das séries imputadas
# (KNN-tendência, MICE-tendência e SARIMAX-tendência) para PM2.5 e PM10

cat("=== Gerando Gráficos Comparativos das Primeiras 150 Horas ===\n\n")

carregar_serie_horaria <- function(filepath, n_hours = 150) {
  if (!file.exists(filepath)) {
    stop(sprintf("Erro: Arquivo %s não encontrado.", filepath))
  }
  lines <- readLines(filepath, warn = FALSE)
  cleaned <- gsub('"', "", lines)
  cleaned <- gsub(",", ".", cleaned)
  vals <- as.numeric(cleaned[3:length(cleaned)])
  vals <- vals[!is.na(vals)]
  return(vals[1:n_hours])
}

gerar_comparacao_150h <- function(dir_poluente, nome_poluente, rotulo_unidade) {
  cat(sprintf("\n--- Processando %s --- \n", nome_poluente))
  
  file_knn     <- file.path(dir_poluente, "EAMA11-tendênciaKNN - Página1.csv")
  file_mice    <- file.path(dir_poluente, "EAMA11-tendênciaMICE - Página1.csv")
  file_sarimax <- file.path(dir_poluente, "EAMA11-tendênciaSARIMAX - Página1.csv")
  
  y_knn     <- carregar_serie_horaria(file_knn, 150)
  y_mice    <- carregar_serie_horaria(file_mice, 150)
  y_sarimax <- carregar_serie_horaria(file_sarimax, 150)
  
  hours <- 1:150
  ylim_common <- range(c(y_knn, y_mice, y_sarimax), na.rm = TRUE)
  # Adiciona uma folga nos limites do eixo Y para caber a legenda sem cobrir dados
  ylim_common[2] <- ylim_common[2] * 1.12
  
  col_knn     <- "#2B6CB0"
  col_mice    <- "#DD6B20"
  col_sarimax <- "#38A169"
  
  # -------------------------------------------------------------------
  # 1. Gráfico Sobreposto (150 Horas)
  # -------------------------------------------------------------------
  out_sobreposto <- file.path(dir_poluente, sprintf("comparacao_series_horarias_150h_sobreposto_%s.png", tolower(gsub("[^a-zA-Z0-9]", "", nome_poluente))))
  out_sobreposto_root <- sprintf("comparacao_series_horarias_150h_sobreposto_%s.png", tolower(gsub("[^a-zA-Z0-9]", "", nome_poluente)))
  
  png(out_sobreposto, width = 1800, height = 950, res = 150)
  par(mar = c(5, 5, 4, 2) + 0.1, bg = "white")
  
  plot(hours, y_knn, type = "l", col = col_knn, lwd = 2.2, lty = 1,
       xlab = "Tempo (Horas)", ylab = sprintf("Concentração Horária de %s (%s)", nome_poluente, rotulo_unidade),
       main = sprintf("Comparação das Séries Horárias (Primeiras 150 Horas) - %s (EAMA11)", nome_poluente),
       xlim = c(1, 150), ylim = ylim_common, cex.main = 1.25, cex.lab = 1.1, xaxt = "n")
  
  axis(1, at = seq(0, 150, by = 25))
  grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)
  
  lines(hours, y_mice, col = col_mice, lwd = 2.2, lty = 2)
  lines(hours, y_sarimax, col = col_sarimax, lwd = 2.2, lty = 4)
  
  legend("topright",
         legend = c("KNN-tendência", "MICE-tendência", "SARIMAX-tendência"),
         col = c(col_knn, col_mice, col_sarimax),
         lwd = c(2.2, 2.2, 2.2), lty = c(1, 2, 4),
         bg = "#F7FAFC", box.col = "#CBD5E0", cex = 1.0, inset = 0.015)
  dev.off()
  cat(sprintf("Salvo: %s\n", out_sobreposto))
  
  # Copiar para raiz também
  file.copy(out_sobreposto, out_sobreposto_root, overwrite = TRUE)
  
  # -------------------------------------------------------------------
  # 2. Gráfico Multi-painel (3 Painéis Verticais - 150 Horas)
  # -------------------------------------------------------------------
  out_paineis <- file.path(dir_poluente, sprintf("comparacao_series_horarias_150h_paineis_%s.png", tolower(gsub("[^a-zA-Z0-9]", "", nome_poluente))))
  out_paineis_root <- sprintf("comparacao_series_horarias_150h_paineis_%s.png", tolower(gsub("[^a-zA-Z0-9]", "", nome_poluente)))
  
  png(out_paineis, width = 1800, height = 1250, res = 150)
  par(mfrow = c(3, 1), mar = c(4, 5, 3, 2), bg = "white")
  
  # Painel 1: KNN
  plot(hours, y_knn, type = "l", col = col_knn, lwd = 2,
       main = sprintf("Imputação via KNN-tendência (%s - Primeiras 150 Horas)", nome_poluente),
       xlab = "", ylab = sprintf("%s (%s)", nome_poluente, rotulo_unidade),
       xlim = c(1, 150), ylim = ylim_common, xaxt = "n", cex.main = 1.15, cex.lab = 1.05)
  axis(1, at = seq(0, 150, by = 25))
  grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)
  
  # Painel 2: MICE
  plot(hours, y_mice, type = "l", col = col_mice, lwd = 2,
       main = sprintf("Imputação via MICE-tendência (%s - Primeiras 150 Horas)", nome_poluente),
       xlab = "", ylab = sprintf("%s (%s)", nome_poluente, rotulo_unidade),
       xlim = c(1, 150), ylim = ylim_common, xaxt = "n", cex.main = 1.15, cex.lab = 1.05)
  axis(1, at = seq(0, 150, by = 25))
  grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)
  
  # Painel 3: SARIMAX
  plot(hours, y_sarimax, type = "l", col = col_sarimax, lwd = 2,
       main = sprintf("Imputação via SARIMAX-tendência (%s - Primeiras 150 Horas)", nome_poluente),
       xlab = "Tempo (Horas)", ylab = sprintf("%s (%s)", nome_poluente, rotulo_unidade),
       xlim = c(1, 150), ylim = ylim_common, xaxt = "n", cex.main = 1.15, cex.lab = 1.05)
  axis(1, at = seq(0, 150, by = 25))
  grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)
  
  dev.off()
  cat(sprintf("Salvo: %s\n", out_paineis))
  
  file.copy(out_paineis, out_paineis_root, overwrite = TRUE)
}

# Executar para PM2.5 e PM10
gerar_comparacao_150h("PM25", "PM2,5", "µg/m³")
gerar_comparacao_150h("PM10", "PM10", "µg/m³")

cat("\n=== Processamento finalizado com sucesso! ===\n")
