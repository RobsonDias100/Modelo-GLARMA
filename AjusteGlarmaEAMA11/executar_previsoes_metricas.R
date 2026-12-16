# executar_previsoes_metricas.R
cat("=== Calculando Previsões e Métricas (MSE, MAPE, MASE) ===\n\n")

source("PM10/like_general.R")

# Função auxiliar para carregar a série completa (233 semanas)
carregar_serie <- function(filepath) {
  lines <- readLines(filepath, warn = FALSE)
  cleaned <- gsub('"', "", lines)
  cleaned <- gsub(",", ".", cleaned)
  vals <- as.numeric(cleaned[3:length(cleaned)])
  vals <- vals[!is.na(vals)]
  n_weeks <- floor(length(vals) / 168)
  y_truncated <- vals[1:(n_weeks * 168)]
  y_matrix <- matrix(y_truncated, ncol = 168, byrow = TRUE)
  y_weekly <- rowMeans(y_matrix)
  return(y_weekly[1:233]) # 233 semanas
}

# Definição dos modelos selecionados
modelos_config <- list(
  list(poluente = "PM25", serie_nome = "KNN-tendência", file = "PM25/EAMA11-tendênciaKNN - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM25", serie_nome = "MICE-tendência", file = "PM25/EAMA11-tendênciaMICE - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM25", serie_nome = "SARIMAX", file = "PM25/EAMA11-tendênciaSARIMAX - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM10", serie_nome = "KNN-tendência", file = "PM10/EAMA11-tendênciaKNN - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM10", serie_nome = "SARIMAX", file = "PM10/EAMA11-tendênciaSARIMAX - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM10", serie_nome = "MICE-tendência", file = "PM10/EAMA11-tendênciaMICE - Página1.csv", lags = c(1, 3))
)

# Função para calcular métricas
calcular_metricas_previsao <- function(y_true, y_pred, y_train) {
  n_test <- length(y_true)
  mse <- mean((y_true - y_pred)^2)
  mape <- mean(abs((y_true - y_pred) / y_true)) * 100
  mae_test <- mean(abs(y_true - y_pred))
  mae_naive_train <- mean(abs(diff(y_train)))
  mase <- mae_test / mae_naive_train
  return(c(MSE = mse, MAPE = mape, MASE = mase))
}

resultados_nstep <- data.frame()
resultados_1step <- data.frame()

for (cfg in modelos_config) {
  cat(sprintf("Processando %s - %s [AR(%s)]...\n", cfg$poluente, cfg$serie_nome, paste(cfg$lags, collapse=",")))
  
  y_full <- carregar_serie(cfg$file)
  init <- 200
  fim <- length(y_full) # 233
  y_train <- y_full[1:init]
  y_test <- y_full[(init + 1):fim]
  
  x_base_train <- matrix(1, nrow = init, ncol = 1)
  lags_ar <- cfg$lags
  np_ar <- length(lags_ar)
  
  # 1. Ajuste do modelo nos primeiros 200 dados
  init_params <- c(log(mean(y_train)), rep(0.3, np_ar), 2.0)
  fit_init <- optim(
    par = init_params,
    fn = Like_general,
    y = y_train, nb = 1, np = np_ar, nq = 0, x = x_base_train, lags = lags_ar, ind = 0,
    method = "L-BFGS-B", lower = c(-Inf, rep(-0.999, np_ar), 0.001), upper = c(Inf, rep(0.999, np_ar), Inf)
  )
  
  res_init <- Like_general(fit_init$par, y = y_train, nb = 1, np = np_ar, nq = 0, x = x_base_train, lags = lags_ar, ind = 1)
  zest <- res_init[, 2]
  erroest <- res_init[, 1]
  
  beta0est <- fit_init$par[1]
  phi1est <- fit_init$par[2]
  phi2est <- fit_init$par[3]
  
  # --- Forecast Multi-Passos (n passos à frente) ---
  z_new <- matrix(0, fim, 1)
  erro_new <- matrix(0, fim, 1)
  mi_new <- matrix(0, fim, 1)
  
  z_new[1:init, 1] <- zest
  erro_new[1:init, 1] <- erroest
  
  for (s in init:(fim - 1)) {
    # Suporte flexível para AR(1,2) ou AR(1,3)
    lag1 <- lags_ar[1]
    lag2 <- lags_ar[2]
    
    z_new[s + 1] <- phi1est * (z_new[s + 1 - lag1] + erro_new[s + 1 - lag1]) +
                    phi2est * (z_new[s + 1 - lag2] + erro_new[s + 1 - lag2])
    mi_new[s + 1] <- exp(beta0est + z_new[s + 1])
  }
  
  pred_nstep <- mi_new[(init + 1):fim, 1]
  m_nstep <- calcular_metricas_previsao(y_test, pred_nstep, y_train)
  
  resultados_nstep <- rbind(resultados_nstep, data.frame(
    Poluente = cfg$poluente,
    Modelo = cfg$serie_nome,
    Ordem = sprintf("AR(%s)", paste(cfg$lags, collapse=",")),
    MSE = m_nstep["MSE"],
    MAPE_percent = m_nstep["MAPE"],
    MASE = m_nstep["MASE"]
  ))
  
  # --- Forecast 1 Passo à Frente (Rolling) ---
  mi_1step <- numeric(fim - init)
  
  for (s in init:(fim - 1)) {
    y_s <- y_full[1:s]
    x_s <- matrix(1, nrow = s, ncol = 1)
    
    fit_s <- optim(
      par = init_params,
      fn = Like_general,
      y = y_s, nb = 1, np = np_ar, nq = 0, x = x_s, lags = lags_ar, ind = 0,
      method = "L-BFGS-B", lower = c(-Inf, rep(-0.999, np_ar), 0.001), upper = c(Inf, rep(0.999, np_ar), Inf)
    )
    
    res_s <- Like_general(fit_s$par, y = y_s, nb = 1, np = np_ar, nq = 0, x = x_s, lags = lags_ar, ind = 1)
    z_s <- res_s[, 2]
    erro_s <- res_s[, 1]
    
    beta0_s <- fit_s$par[1]
    phi1_s <- fit_s$par[2]
    phi2_s <- fit_s$par[3]
    
    lag1 <- lags_ar[1]
    lag2 <- lags_ar[2]
    
    z_next <- phi1_s * (z_s[s + 1 - lag1] + erro_s[s + 1 - lag1]) +
               phi2_s * (z_s[s + 1 - lag2] + erro_s[s + 1 - lag2])
    
    mi_1step[s - init + 1] <- exp(beta0_s + z_next)
  }
  
  m_1step <- calcular_metricas_previsao(y_test, mi_1step, y_train)
  
  resultados_1step <- rbind(resultados_1step, data.frame(
    Poluente = cfg$poluente,
    Modelo = cfg$serie_nome,
    Ordem = sprintf("AR(%s)", paste(cfg$lags, collapse=",")),
    MSE = m_1step["MSE"],
    MAPE_percent = m_1step["MAPE"],
    MASE = m_1step["MASE"]
  ))
}

cat("\n================ RESULTADOS: PREVISÃO MULTI-PASSOS (N PASSOS À FRENTE) ================\n")
print(resultados_nstep, row.names = FALSE)

cat("\n================ RESULTADOS: PREVISÃO 1 PASSO À FRENTE (ROLLING) ================\n")
print(resultados_1step, row.names = FALSE)
