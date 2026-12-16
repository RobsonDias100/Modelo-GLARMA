# gerar_graficos_trecho_divergente.R
# Script para gerar gráficos comparativos em um trecho de 150 horas onde HÁ dados faltantes
# e onde a divergência entre os métodos de imputação (KNN, MICE, SARIMAX) é claramente visível.

cat("=== Gerando Gráficos Comparativos no Trecho de Imputação Divergente (150 Horas) ===\n\n")

carregar_serie_trecho <- function(filepath, start_h, end_h) {
  if (!file.exists(filepath)) {
    stop(sprintf("Erro: Arquivo %s não encontrado.", filepath))
  }
  lines <- readLines(filepath, warn = FALSE)
  cleaned <- gsub('"', "", lines)
  cleaned <- gsub(",", ".", cleaned)
  vals <- as.numeric(cleaned[3:length(cleaned)])
  vals <- vals[!is.na(vals)]
  return(vals[start_h:end_h])
}

gerar_grafico_divergencia <- function(dir_poluente, nome_poluente, rotulo_unidade, start_hour) {
  end_hour <- start_hour + 149
  cat(sprintf("\n--- Processando %s (Horas %d a %d) --- \n", nome_poluente, start_hour, end_hour))
  
  file_knn     <- file.path(dir_poluente, "EAMA11-tendênciaKNN - Página1.csv")
  file_mice    <- file.path(dir_poluente, "EAMA11-tendênciaMICE - Página1.csv")
  file_sarimax <- file.path(dir_poluente, "EAMA11-tendênciaSARIMAX - Página1.csv")
  
  y_knn     <- carregar_serie_trecho(file_knn, start_hour, end_hour)
  y_mice    <- carregar_serie_trecho(file_mice, start_hour, end_hour)
  y_sarimax <- carregar_serie_trecho(file_sarimax, start_hour, end_hour)
  
  hours_relative <- 1:150
  hours_absolute <- start_hour:end_hour
  
  ylim_common <- range(c(y_knn, y_mice, y_sarimax), na.rm = TRUE)
  ylim_common[2] <- ylim_common[2] * 1.15
  
  col_knn     <- "#2B6CB0"
  col_mice    <- "#DD6B20"
  col_sarimax <- "#38A169"
  
  # Identificar pontos onde os métodos diferem (lacunas imputadas)
  diff_mask <- (abs(y_knn - y_mice) > 0.05) | (abs(y_knn - y_sarimax) > 0.05) | (abs(y_mice - y_sarimax) > 0.05)
  
  # -------------------------------------------------------------------
  # 1. Gráfico Sobreposto (Trecho de 150 Horas com Imputação Visível)
  # -------------------------------------------------------------------
  sufixo_poluente <- tolower(gsub("[^a-zA-Z0-9]", "", nome_poluente))
  out_sobreposto <- file.path(dir_poluente, sprintf("comparacao_series_horarias_trecho_divergente_sobreposto_%s.png", sufixo_poluente))
  out_sobreposto_root <- sprintf("comparacao_series_horarias_trecho_divergente_sobreposto_%s.png", sufixo_poluente)
  
  png(out_sobreposto, width = 1800, height = 950, res = 150)
  par(mar = c(5, 5, 4, 2) + 0.1, bg = "white")
  
  plot(hours_relative, y_knn, type = "l", col = col_knn, lwd = 2.2, lty = 1,
       xlab = sprintf("Tempo (Horas: %d a %d)", start_hour, end_hour),
       ylab = sprintf("Concentração Horária de %s (%s)", nome_poluente, rotulo_unidade),
       main = sprintf("Comparação do Trecho de Imputação (Horas %d a %d) - %s (EAMA11)", start_hour, end_hour, nome_poluente),
       ylim = ylim_common, cex.main = 1.25, cex.lab = 1.1)
  
  grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)
  
  lines(hours_relative, y_mice, col = col_mice, lwd = 2.2, lty = 2)
  lines(hours_relative, y_sarimax, col = col_sarimax, lwd = 2.2, lty = 4)
  
  # Destacar trechos com divergência/imputação
  points(hours_relative[diff_mask], y_knn[diff_mask], col = col_knn, pch = 16, cex = 0.6)
  points(hours_relative[diff_mask], y_mice[diff_mask], col = col_mice, pch = 17, cex = 0.6)
  points(hours_relative[diff_mask], y_sarimax[diff_mask], col = col_sarimax, pch = 18, cex = 0.6)
  
  legend("topright",
         legend = c("KNN-tendência", "MICE-tendência", "SARIMAX-tendência", "Pontos Imputados / Divergentes"),
         col = c(col_knn, col_mice, col_sarimax, "gray40"),
         lwd = c(2.2, 2.2, 2.2, NA), lty = c(1, 2, 4, NA), pch = c(NA, NA, NA, 16),
         bg = "#F7FAFC", box.col = "#CBD5E0", cex = 0.95, inset = 0.015)
  dev.off()
  cat(sprintf("Salvo: %s\n", out_sobreposto))
  file.copy(out_sobreposto, out_sobreposto_root, overwrite = TRUE)
  
  # -------------------------------------------------------------------
  # 2. Gráfico Multi-painel (3 Painéis Verticais - Trecho Divergente)
  # -------------------------------------------------------------------
  out_paineis <- file.path(dir_poluente, sprintf("comparacao_series_horarias_trecho_divergente_paineis_%s.png", sufixo_poluente))
  out_paineis_root <- sprintf("comparacao_series_horarias_trecho_divergente_paineis_%s.png", sufixo_poluente)
  
  png(out_paineis, width = 1800, height = 1250, res = 150)
  par(mfrow = c(3, 1), mar = c(4, 5, 3, 2), bg = "white")
  
  # Painel 1: KNN
  plot(hours_relative, y_knn, type = "l", col = col_knn, lwd = 2,
       main = sprintf("Imputação via KNN-tendência (%s - Horas %d a %d)", nome_poluente, start_hour, end_hour),
       xlab = "", ylab = sprintf("%s (%s)", nome_poluente, rotulo_unidade),
       ylim = ylim_common, cex.main = 1.15, cex.lab = 1.05)
  points(hours_relative[diff_mask], y_knn[diff_mask], col = col_knn, pch = 16, cex = 0.7)
  grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)
  
  # Painel 2: MICE
  plot(hours_relative, y_mice, type = "l", col = col_mice, lwd = 2,
       main = sprintf("Imputação via MICE-tendência (%s - Horas %d a %d)", nome_poluente, start_hour, end_hour),
       xlab = "", ylab = sprintf("%s (%s)", nome_poluente, rotulo_unidade),
       ylim = ylim_common, cex.main = 1.15, cex.lab = 1.05)
  points(hours_relative[diff_mask], y_mice[diff_mask], col = col_mice, pch = 17, cex = 0.7)
  grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)
  
  # Painel 3: SARIMAX
  plot(hours_relative, y_sarimax, type = "l", col = col_sarimax, lwd = 2,
       main = sprintf("Imputação via SARIMAX-tendência (%s - Horas %d a %d)", nome_poluente, start_hour, end_hour),
       xlab = sprintf("Tempo (Horas: %d a %d)", start_hour, end_hour), ylab = sprintf("%s (%s)", nome_poluente, rotulo_unidade),
       ylim = ylim_common, cex.main = 1.15, cex.lab = 1.05)
  points(hours_relative[diff_mask], y_sarimax[diff_mask], col = col_sarimax, pch = 18, cex = 0.7)
  grid(nx = NULL, ny = NULL, col = "#E2E8F0", lty = "dotted", lwd = 1.1)
  
  dev.off()
  cat(sprintf("Salvo: %s\n", out_paineis))
  file.copy(out_paineis, out_paineis_root, overwrite = TRUE)
}

# Trecho das Horas 2958 a 3107 (Trecho com maior número de falhas no treino: 99 de 150 horas imputadas)
gerar_grafico_divergencia("PM25", "PM2,5", "µg/m³", 2958)

# Trecho das Horas 29590 a 29739 para PM10 (123 de 150 horas imputadas)
gerar_grafico_divergencia("PM10", "PM10", "µg/m³", 29590)

cat("\n=== Processamento do trecho divergente finalizado com sucesso! ===\n")
