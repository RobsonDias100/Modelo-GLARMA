# find_best_window.R
carregar_serie <- function(filepath) {
  lines <- readLines(filepath, warn = FALSE)
  cleaned <- gsub('"', "", lines)
  cleaned <- gsub(",", ".", cleaned)
  vals <- as.numeric(cleaned[3:length(cleaned)])
  return(vals[!is.na(vals)])
}

find_top_diff_windows <- function(dir_poluente, nome_poluente) {
  cat(sprintf("\n=== Análise para %s ===\n", nome_poluente))
  y_knn     <- carregar_serie(file.path(dir_poluente, "EAMA11-tendênciaKNN - Página1.csv"))
  y_mice    <- carregar_serie(file.path(dir_poluente, "EAMA11-tendênciaMICE - Página1.csv"))
  y_sarimax <- carregar_serie(file.path(dir_poluente, "EAMA11-tendênciaSARIMAX - Página1.csv"))
  
  n <- min(length(y_knn), length(y_mice), length(y_sarimax))
  diff_km <- abs(y_knn[1:n] - y_mice[1:n])
  diff_ks <- abs(y_knn[1:n] - y_sarimax[1:n])
  diff_ms <- abs(y_mice[1:n] - y_sarimax[1:n])
  total_diff <- diff_km + diff_ks + diff_ms
  
  cat("Total de horas examinadas:", n, "\n")
  cat("Horas em que os métodos divergem (diferença > 0.01):", sum(total_diff > 0.01), "\n")
  
  # Janelas de 150 horas
  w_size <- 150
  n_windows <- n - w_size + 1
  w_sum <- numeric(n_windows)
  for (i in 1:n_windows) {
    w_sum[i] <- sum(total_diff[i:(i + w_size - 1)])
  }
  
  # Ordenar janelas não-sobrepostas top 5
  sorted_idx <- order(w_sum, decreasing = TRUE)
  selected_starts <- c()
  for (idx in sorted_idx) {
    if (length(selected_starts) >= 5) break
    if (all(abs(selected_starts - idx) >= w_size)) {
      selected_starts <- c(selected_starts, idx)
    }
  }
  
  for (s in selected_starts) {
    e <- s + w_size - 1
    cat(sprintf("Janela [Horas %d - %d]: Diferença Total acumulada = %.2f (Horas divergentes: %d/150)\n",
                s, e, w_sum[s], sum(total_diff[s:e] > 0.01)))
  }
  return(selected_starts[1])
}

find_top_diff_windows("PM25", "PM2,5")
find_top_diff_windows("PM10", "PM10")
