# test_image_formulas.R
source("PM10/like_general.R")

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
  return(y_weekly[1:233])
}

modelos_config <- list(
  list(poluente = "PM25", serie_nome = "KNN-tendência", file = "PM25/EAMA11-tendênciaKNN - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM25", serie_nome = "MICE-tendência", file = "PM25/EAMA11-tendênciaMICE - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM25", serie_nome = "SARIMAX", file = "PM25/EAMA11-tendênciaSARIMAX - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM10", serie_nome = "KNN-tendência", file = "PM10/EAMA11-tendênciaKNN - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM10", serie_nome = "SARIMAX", file = "PM10/EAMA11-tendênciaSARIMAX - Página1.csv", lags = c(1, 2)),
  list(poluente = "PM10", serie_nome = "MICE-tendência", file = "PM10/EAMA11-tendênciaMICE - Página1.csv", lags = c(1, 3))
)

# Cálculo de acordo EXATO com a imagem do usuário:
# MSE = (1/h0) * sum((yh - mi_h)^2)
# MAPE = (1/h0) * sum(|yh - mi_h| / |yh|)
# MASE = (1/h0) * sum(|yh - mi_h|) / [ (1/(h0-1)) * sum_{h=2}^{h0} |yh - yh-1| ]

res_nstep_image <- data.frame()
res_1step_image <- data.frame()

for (cfg in modelos_config) {
  y_full <- carregar_serie(cfg$file)
  init <- 200
  fim <- length(y_full) # 233
  y_train <- y_full[1:init]
  y_test <- y_full[(init + 1):fim]
  h0 <- length(y_test) # 33
  
  x_base_train <- matrix(1, nrow = init, ncol = 1)
  lags_ar <- cfg$lags
  np_ar <- length(lags_ar)
  
  init_params <- c(log(mean(y_train)), rep(0.3, np_ar), 2.0)
  fit_init <- optim(
    par = init_params, fn = Like_general, y = y_train, nb = 1, np = np_ar, nq = 0, x = x_base_train, lags = lags_ar, ind = 0,
    method = "L-BFGS-B", lower = c(-Inf, rep(-0.999, np_ar), 0.001), upper = c(Inf, rep(0.999, np_ar), Inf)
  )
  
  res_init <- Like_general(fit_init$par, y = y_train, nb = 1, np = np_ar, nq = 0, x = x_base_train, lags = lags_ar, ind = 1)
  zest <- res_init[, 2]
  erroest <- res_init[, 1]
  beta0est <- fit_init$par[1]
  phi1est <- fit_init$par[2]
  phi2est <- fit_init$par[3]
  
  # --- Forecast Multi-Passos ---
  z_new <- matrix(0, fim, 1)
  erro_new <- matrix(0, fim, 1)
  mi_new <- matrix(0, fim, 1)
  z_new[1:init, 1] <- zest
  erro_new[1:init, 1] <- erroest
  
  for (s in init:(fim - 1)) {
    lag1 <- lags_ar[1]
    lag2 <- lags_ar[2]
    z_new[s + 1] <- phi1est * (z_new[s + 1 - lag1] + erro_new[s + 1 - lag1]) +
                    phi2est * (z_new[s + 1 - lag2] + erro_new[s + 1 - lag2])
    mi_new[s + 1] <- exp(beta0est + z_new[s + 1])
  }
  
  pred_nstep <- mi_new[(init + 1):fim, 1]
  
  # Denominador da imagem: (1/(h0-1)) * sum_{h=2}^{h0} |yh - yh-1|
  denom_image <- (1 / (h0 - 1)) * sum(abs(diff(y_test)))
  
  mse_nstep <- (1 / h0) * sum((y_test - pred_nstep)^2)
  mape_nstep_dec <- (1 / h0) * sum(abs(y_test - pred_nstep) / abs(y_test))
  mase_nstep_image <- ((1 / h0) * sum(abs(y_test - pred_nstep))) / denom_image
  
  res_nstep_image <- rbind(res_nstep_image, data.frame(
    Poluente = cfg$poluente, Modelo = cfg$serie_nome, Ordem = sprintf("AR(%s)", paste(cfg$lags, collapse=",")),
    MSE = mse_nstep, MAPE_decimal = mape_nstep_dec, MAPE_percent = mape_nstep_dec * 100, MASE_imagem = mase_nstep_image
  ))
  
  # --- Forecast 1-Passo ---
  mi_1step <- numeric(h0)
  for (s in init:(fim - 1)) {
    y_s <- y_full[1:s]
    x_s <- matrix(1, nrow = s, ncol = 1)
    fit_s <- optim(
      par = init_params, fn = Like_general, y = y_s, nb = 1, np = np_ar, nq = 0, x = x_s, lags = lags_ar, ind = 0,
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
  
  mse_1step <- (1 / h0) * sum((y_test - mi_1step)^2)
  mape_1step_dec <- (1 / h0) * sum(abs(y_test - mi_1step) / abs(y_test))
  mase_1step_image <- ((1 / h0) * sum(abs(y_test - mi_1step))) / denom_image
  
  res_1step_image <- rbind(res_1step_image, data.frame(
    Poluente = cfg$poluente, Modelo = cfg$serie_nome, Ordem = sprintf("AR(%s)", paste(cfg$lags, collapse=",")),
    MSE = mse_1step, MAPE_decimal = mape_1step_dec, MAPE_percent = mape_1step_dec * 100, MASE_imagem = mase_1step_image
  ))
}

cat("\n=== FORMULAS DA IMAGEM: 1-PASSO A FRENTE (ROLLING) ===\n")
print(res_1step_image, row.names = FALSE)

cat("\n=== FORMULAS DA IMAGEM: MULTI-PASSOS (N-PASSOS) ===\n")
print(res_nstep_image, row.names = FALSE)
